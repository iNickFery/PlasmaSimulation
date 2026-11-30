//! Chemistry of plasma-activated water (PAW) made with a gliding arc in air.
//!
//! Units: umol/L (uM) and seconds.
//!
//! State  y = [N, P, O, A, R, G, S]
//!   N  total nitrite (NO2- + HNO2)          P  H2O2
//!   O  total peroxynitrite (ONOOH + ONOO-)  A  strong-acid anions (nitrate)
//!   R  nitrogen that left as the radical channel of ONOOH decay (.NO2 + .OH)
//!   G  nitrogen lost to the gas phase (NO, NO2 from HNO2)
//!   S  live fraction of E. coli
//! The pH is not a state: [H+] follows from electroneutrality (an algebraic closure).

use std::error::Error;
use std::f64::consts::SQRT_2;

pub type Res<T> = Result<T, Box<dyn Error>>;

pub const KA_N: f64 = 446.7; // HNO2, pKa 3.35 (uM)
pub const KA_O: f64 = 0.158; // ONOOH, pKa 6.8 (uM)
pub const K_DIS: f64 = 1.34e-5; // 2 HNO2 -> NO + NO2 + H2O, 13.4 M^-1 s^-1 (uM^-1 s^-1)
pub const K_P: f64 = 1e-3; // slow H2O2 loss (1/s)
pub const H0: f64 = 2.5; // distilled water in air: pH 5.6
pub const CK: f64 = H0 * H0; // [H+][HCO3-] at fixed pCO2 (uM^2)
/// Literature flux ratios (uM/s per unit of the delivery factor kappa).
pub const QA0: f64 = 0.19; // strong acid (HNO3), from the pH drop in Kim et al. 2013
pub const QN0: f64 = 0.41; // nitrite
pub const QP0: f64 = 0.61; // H2O2

pub const T_END: f64 = 120.0;
pub const OUT_DT: f64 = 0.05;
pub const NS: usize = 7;
pub type V = [f64; NS];

// ------------------------------------------------------------------ parameters
#[derive(Clone, Debug)]
pub struct Params {
    /// Plasma delivery factor: all fluxes are kappa times the literature fluxes.
    pub kappa: f64,
    pub k1: f64,    // NO2- + H2O2 + H+ -> ONOOH (uM^-2 s^-1)
    pub k_iso: f64, // ONOOH -> NO3- + H+ (1/s)
    pub k_str: f64, // HNO2 stripping by the gas flow (1/s), 0 = off
    /// Arc-water coupling window [t_on, t_off] and its shape eta ~ u^a (1-u)^b.
    pub t_on: f64,
    pub t_off: f64,
    pub env_a: f64,
    pub env_b: f64,
    /// Extra factor (t/t_peak)^-env_m: the coupling efficiency falls while reagents accumulate (solved by the calibration).
    pub env_m: f64,
    /// Desired time of the ONOOH maximum and end of the kill window (used when `calibrate` is on).
    pub t_peak: f64,
    pub t_stop: f64,
    /// Kill hazard: lambda = k_kill O^n / (O^n + kc^n).
    pub kc: f64,
    pub n_hill: f64,
    pub k_kill: f64,
    /// Calibration switches: 1 = solve env_b, kc, k_kill from the targets below.
    pub calibrate: f64,
    pub kc_frac: f64,
    pub target_logred: f64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            kappa: 15.0,
            k1: 1.1e-9,
            k_iso: 1.1,
            k_str: 0.0,
            t_on: 30.0,
            t_off: 86.6,
            env_a: 0.5,
            env_b: 0.5,
            env_m: 2.257,
            t_peak: 60.0,
            t_stop: 90.0,
            kc: 3.84e-2,
            n_hill: 1.0,
            k_kill: 0.478,
            calibrate: 1.0,
            kc_frac: 1.0,
            target_logred: 5.0,
        }
    }
}

impl Params {
    pub fn parse(txt: &str) -> Res<Self> {
        let mut p = Params::default();
        for (no, raw) in txt.lines().enumerate() {
            let line = raw.split('#').next().unwrap_or("").trim();
            if line.is_empty() {
                continue;
            }
            let Some((k, v)) = line.split_once('=') else {
                return Err(format!("params line {}: expected key = value", no + 1).into());
            };
            let (k, v) = (k.trim(), v.trim());
            let x: f64 = v.parse().map_err(|_| format!("params line {}: bad number '{}'", no + 1, v))?;
            match k {
                "kappa" => p.kappa = x,
                "k1" => p.k1 = x,
                "k_iso" => p.k_iso = x,
                "k_str" => p.k_str = x,
                "t_on" => p.t_on = x,
                "t_off" => p.t_off = x,
                "env_a" => p.env_a = x,
                "env_b" => p.env_b = x,
                "env_m" => p.env_m = x,
                "t_stop" => p.t_stop = x,
                "t_peak" => p.t_peak = x,
                "kc" => p.kc = x,
                "n_hill" => p.n_hill = x,
                "k_kill" => p.k_kill = x,
                "calibrate" => p.calibrate = x,
                "kc_frac" => p.kc_frac = x,
                "target_logred" => p.target_logred = x,
                other => return Err(format!("params line {}: unknown key '{}'", no + 1, other).into()),
            }
        }
        Ok(p)
    }

    pub fn to_text(&self) -> String {
        format!(
            "kappa = {:.10e}\nk1 = {:.10e}\nk_iso = {:.10e}\nk_str = {:.10e}\nt_on = {}\nt_off = {}\nenv_a = {:.10e}\nenv_b = {:.10e}\nenv_m = {:.10e}\nt_peak = {}\nt_stop = {}\nkc = {:.10e}\nn_hill = {}\nk_kill = {:.10e}\ncalibrate = 0\nkc_frac = {}\ntarget_logred = {}\n",
            self.kappa, self.k1, self.k_iso, self.k_str, self.t_on, self.t_off, self.env_a, self.env_b, self.env_m, self.t_peak, self.t_stop,
            self.kc, self.n_hill, self.k_kill, self.kc_frac, self.target_logred
        )
    }
}

// ------------------------------------------------------------------ closures and rates
/// Arc-water coupling envelope: a Beta-shaped bump u^a (1-u)^b on [t_on, t_off] (a = b = 0.5: vertical edges, rounded top)
/// times (t/t_peak)^-m. Zero outside [t_on, t_off].
/// With env_a = env_b = 0 the coupling is constant (used to show that a constant source cannot collapse).
pub fn eta(t: f64, p: &Params) -> f64 {
    if p.env_a == 0.0 && p.env_b == 0.0 {
        return 1.0;
    }
    if t <= p.t_on || t >= p.t_off {
        return 0.0;
    }
    let u = (t - p.t_on) / (p.t_off - p.t_on);
    let um = p.env_a / (p.env_a + p.env_b);
    (u.powf(p.env_a) * (1.0 - u).powf(p.env_b)) / (um.powf(p.env_a) * (1.0 - um).powf(p.env_b)) * (t / p.t_peak).powf(-p.env_m)
}

/// [H+] (uM) from electroneutrality  h = A + N Ka/(Ka+h) + CK/h,
/// i.e. the single positive root of  h^3 + (Ka-A) h^2 - (A Ka + N Ka + CK) h - CK Ka = 0.
/// Safeguarded Newton iteration inside the bracket (0, A + N + H0].
pub fn h_of(a: f64, n: f64) -> f64 {
    let (a, n) = (a.max(0.0), n.max(0.0));
    let a2 = KA_N - a;
    let a1 = -(a * KA_N + n * KA_N + CK);
    let a0 = -CK * KA_N;
    let f = |h: f64| ((h + a2) * h + a1) * h + a0;
    let (mut lo, mut hi) = (0.0f64, a + n + H0 + 1e-6);
    let mut h = hi;
    for _ in 0..200 {
        let fv = f(h);
        if fv > 0.0 {
            hi = h;
        } else {
            lo = h;
        }
        let d = (3.0 * h + 2.0 * a2) * h + a1;
        let mut hn = h - fv / d;
        if !(hn > lo && hn < hi) {
            hn = 0.5 * (lo + hi);
        }
        if (hn - h).abs() <= 1e-15 * hn.abs() {
            return hn;
        }
        h = hn;
    }
    h
}

pub fn ph_of(h: f64) -> f64 {
    6.0 - h.max(1e-12).log10()
}

pub fn hill(o: f64, p: &Params) -> f64 {
    let o = o.max(0.0);
    let a = o.powf(p.n_hill);
    a / (a + p.kc.powf(p.n_hill))
}

pub fn rhs(t: f64, y: &V, p: &Params) -> V {
    let (n, pp, o, a) = (y[0].max(0.0), y[1].max(0.0), y[2].max(0.0), y[3]);
    let h = h_of(a, n);
    let f_n = h / (h + KA_N);
    let f_o = h / (h + KA_O);
    let r1 = p.k1 * h * n * (1.0 - f_n) * pp * eta(t, p);
    let riso = p.k_iso * f_o * o;
    let rdis = K_DIS * (f_n * n) * (f_n * n);
    let rstr = p.k_str * f_n * n;
    let k = p.kappa;
    [
        k * QN0 - r1 - 2.0 * rdis - rstr,
        k * QP0 - r1 - K_P * pp,
        r1 - riso,
        k * QA0 + 0.7 * riso + 2.0 / 3.0 * rdis,
        0.3 * riso,
        rstr + 4.0 / 3.0 * rdis,
        -p.k_kill * hill(o, p) * y[6],
    ]
}

// ------------------------------------------------------------------ Rosenbrock23
fn solve(mut a: [[f64; NS]; NS], mut b: V) -> V {
    for c in 0..NS {
        let mut piv = c;
        for r in c + 1..NS {
            if a[r][c].abs() > a[piv][c].abs() {
                piv = r;
            }
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..NS {
            let m = a[r][c] / a[c][c];
            for k in c..NS {
                a[r][k] -= m * a[c][k];
            }
            b[r] -= m * b[c];
        }
    }
    let mut x = [0.0; NS];
    for i in (0..NS).rev() {
        let mut s = b[i];
        for k in i + 1..NS {
            s -= a[i][k] * x[k];
        }
        x[i] = s / a[i][i];
    }
    x
}

/// One Rosenbrock23 step (Shampine & Reichelt; L-stable, order 3 with an order-2 error estimate).
pub fn ros23_step(t: f64, y: &V, h: f64, p: &Params) -> (V, V) {
    let d = 1.0 / (2.0 + SQRT_2);
    let e32 = 6.0 + SQRT_2;
    let f0 = rhs(t, y, p);
    let mut jac = [[0.0; NS]; NS];
    for j in 0..NS {
        let dj = 1e-7 * y[j].abs().max(1e-6);
        let mut yp = *y;
        yp[j] += dj;
        let fp = rhs(t, &yp, p);
        for i in 0..NS {
            jac[i][j] = (fp[i] - f0[i]) / dj;
        }
    }
    let dt = 1e-6;
    let ft = rhs(t + dt, y, p);
    let tt: V = std::array::from_fn(|i| (ft[i] - f0[i]) / dt);
    let mut w = [[0.0; NS]; NS];
    for i in 0..NS {
        for j in 0..NS {
            w[i][j] = (if i == j { 1.0 } else { 0.0 }) - h * d * jac[i][j];
        }
    }
    let k1 = solve(w, std::array::from_fn(|i| f0[i] + h * d * tt[i]));
    let y1: V = std::array::from_fn(|i| y[i] + 0.5 * h * k1[i]);
    let f1 = rhs(t + 0.5 * h, &y1, p);
    let r2 = solve(w, std::array::from_fn(|i| f1[i] - k1[i]));
    let k2: V = std::array::from_fn(|i| r2[i] + k1[i]);
    let ynew: V = std::array::from_fn(|i| y[i] + h * k2[i]);
    let f2 = rhs(t + h, &ynew, p);
    let k3 = solve(
        w,
        std::array::from_fn(|i| f2[i] - e32 * (k2[i] - f1[i]) - 2.0 * (k1[i] - f0[i]) + h * d * tt[i]),
    );
    let err: V = std::array::from_fn(|i| h / 6.0 * (k1[i] - 2.0 * k2[i] + k3[i]));
    (ynew, err)
}

// ------------------------------------------------------------------ solution
#[derive(Clone, Copy, Debug)]
pub struct Row {
    pub t: f64,
    pub ph: f64,
    pub h: f64,
    pub n: f64,
    pub p: f64,
    pub o: f64,
    pub a: f64,
    pub r: f64,
    pub g: f64,
    pub s: f64,
    pub lam: f64,
    pub eta: f64,
}

pub struct Sol {
    pub rows: Vec<Row>,
    pub steps: usize,
    pub rejected: usize,
}

pub fn make_row(t: f64, y: &V, p: &Params) -> Row {
    let h = h_of(y[3], y[0]);
    Row {
        t,
        ph: ph_of(h),
        h,
        n: y[0],
        p: y[1],
        o: y[2].max(0.0),
        a: y[3],
        r: y[4],
        g: y[5],
        s: y[6],
        lam: p.k_kill * hill(y[2], p),
        eta: eta(t, p),
    }
}

impl Sol {
    pub fn at(&self, t: f64) -> Row {
        let x = (t / OUT_DT).clamp(0.0, (self.rows.len() - 1) as f64);
        let i = (x.floor() as usize).min(self.rows.len() - 2);
        let f = x - i as f64;
        let (a, b) = (self.rows[i], self.rows[i + 1]);
        let l = |u: f64, v: f64| u + f * (v - u);
        Row {
            t,
            ph: l(a.ph, b.ph),
            h: l(a.h, b.h),
            n: l(a.n, b.n),
            p: l(a.p, b.p),
            o: l(a.o, b.o),
            a: l(a.a, b.a),
            r: l(a.r, b.r),
            g: l(a.g, b.g),
            s: l(a.s, b.s),
            lam: l(a.lam, b.lam),
            eta: l(a.eta, b.eta),
        }
    }
}

/// Integrates 0..T_END with adaptive steps; output every OUT_DT. The step is cut at the edges of the
/// coupling window, where the envelope is not smooth.
pub fn simulate(p: &Params, rtol: f64, atol: f64) -> Sol {
    let mut y: V = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0];
    let mut t: f64 = 0.0;
    let mut h: f64 = 1e-4;
    let (mut steps, mut rejected) = (0usize, 0usize);
    let nsteps = (T_END / OUT_DT).round() as usize;
    let breaks = [p.t_on, p.t_off];
    let mut rows = vec![make_row(0.0, &y, p)];
    for k in 1..=nsteps {
        let t_target = k as f64 * OUT_DT;
        while t < t_target - 1e-12 {
            let mut hh = h.min(t_target - t).min(OUT_DT).max(1e-10);
            for b in breaks {
                if b > t + 1e-12 && b < t + hh {
                    hh = b - t;
                }
            }
            let (yn, err) = ros23_step(t, &y, hh, p);
            let mut en: f64 = 0.0;
            for i in 0..NS {
                let sc = atol + rtol * y[i].abs().max(yn[i].abs());
                en = en.max(err[i].abs() / sc);
            }
            let fac = (0.9 * en.max(1e-10).powf(-1.0 / 3.0)).clamp(0.2, 5.0);
            if en <= 1.0 || hh <= 1e-9 {
                t += hh;
                y = yn;
                y[2] = y[2].max(0.0);
                h = hh * fac;
                steps += 1;
            } else {
                h = hh * fac;
                rejected += 1;
            }
        }
        rows.push(make_row(t_target, &y, p));
    }
    Sol { rows, steps, rejected }
}

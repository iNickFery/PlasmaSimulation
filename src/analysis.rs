//! Calibration, critical times, closed-form formula, convergence study and uncertainty analysis.

use crate::model::*;
use crate::rng::Rng;
use std::fmt::Write as _;

pub const RTOL: f64 = 1e-10;
pub const ATOL: f64 = 1e-16;

// ------------------------------------------------------------------ helpers
/// Position of the maximum of ys(ts), refined with a parabola through three points.
pub fn refined_peak(ts: &[f64], ys: &[f64]) -> f64 {
    let mut i = 0;
    for k in 0..ys.len() {
        if ys[k] > ys[i] {
            i = k;
        }
    }
    if i == 0 || i + 1 >= ys.len() {
        return ts[i];
    }
    let d = ys[i - 1] - 2.0 * ys[i] + ys[i + 1];
    if d == 0.0 {
        return ts[i];
    }
    ts[i] + 0.5 * (ts[1] - ts[0]) * (ys[i - 1] - ys[i + 1]) / d
}

fn ts_of(sol: &Sol) -> Vec<f64> {
    sol.rows.iter().map(|r| r.t).collect()
}

/// Peak time of ONOOH (uses a copy of the parameters with the kill switched off; chemistry does not depend on S).
fn onooh_peak(p: &Params) -> (f64, f64) {
    let sol = simulate(p, 1e-9, 1e-15);
    let o: Vec<f64> = sol.rows.iter().map(|r| r.o).collect();
    let t = refined_peak(&ts_of(&sol), &o);
    (t, o.iter().cloned().fold(0.0, f64::max))
}

/// Solves two envelope numbers so that the simulated behaviour matches the observation:
///   env_m : the ONOOH maximum falls at t_peak (60 s);
///   t_off : the kill hazard has dropped to 1 % of its maximum at t_stop (90 s); the ONOOH lifetime (~1 s)
///           makes the hazard last about 3 s after the envelope ends, so t_off lies a little before t_stop.
/// Then kc = kc_frac * O_max and k_kill give the target total reduction (log10) at T_END.
pub fn calibrate(p0: &Params) -> Res<Params> {
    let mut p = p0.clone();
    let mut converged = false;
    for _ in 0..8 {
        let (mut lo, mut hi) = (0.0f64, 8.0f64);
        p.env_m = lo;
        let (t_lo, _) = onooh_peak(&p);
        p.env_m = hi;
        let (t_hi, _) = onooh_peak(&p);
        if !(t_lo > p0.t_peak && t_hi < p0.t_peak) {
            return Err(format!(
                "cannot place the ONOOH maximum at {} s with env_m in [0, 8] (peak at {:.1} s and {:.1} s): change env_a, env_b, kappa or the window",
                p0.t_peak, t_lo, t_hi
            )
            .into());
        }
        for _ in 0..50 {
            let mid = 0.5 * (lo + hi);
            p.env_m = mid;
            let (tm, _) = onooh_peak(&p);
            if tm > p0.t_peak {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < 1e-9 {
                break;
            }
        }
        p.env_m = 0.5 * (lo + hi);
        let (_, omax) = onooh_peak(&p);
        p.kc = p0.kc_frac * omax;
        let sol = simulate(&p, 1e-9, 1e-15);
        let hm = sol.rows.iter().map(|r| hill(r.o, &p)).fold(0.0, f64::max);
        let end1 = sol.rows.iter().rev().find(|r| hill(r.o, &p) > 0.01 * hm).map(|r| r.t).unwrap_or(f64::NAN);
        let err = end1 - p0.t_stop;
        if err.abs() < 0.01 {
            converged = true;
            break;
        }
        p.t_off -= err;
        if !(p.t_off > p.t_peak + 5.0) {
            return Err("the end of the coupling window would fall before the peak: check t_stop and t_peak".into());
        }
    }
    if !converged {
        return Err("calibration of t_off did not converge".into());
    }
    p.k_kill = 1.0;
    let sol = simulate(&p, 1e-9, 1e-15);
    let mut integral = 0.0;
    for w in sol.rows.windows(2) {
        integral += 0.5 * (hill(w[0].o, &p) + hill(w[1].o, &p)) * OUT_DT;
    }
    if !(integral > 0.0) {
        return Err("kill hazard integral is zero: kc is too large".into());
    }
    p.k_kill = p0.target_logred * std::f64::consts::LN_10 / integral;
    p.calibrate = 0.0;
    Ok(p)
}

// ------------------------------------------------------------------ critical points
#[derive(Clone, Copy, Debug)]
pub struct Critical {
    pub peak_o: f64,
    pub peak_lam: f64,
    pub onset50: f64,
    pub end50: f64,
    pub onset5: f64,
    pub end5: f64,
    pub onset1: f64,
    pub end1: f64,
    pub omax: f64,
    pub lmax: f64,
    pub logred: f64,
}

pub fn critical(sol: &Sol) -> Critical {
    let ts = ts_of(sol);
    let o: Vec<f64> = sol.rows.iter().map(|r| r.o).collect();
    let l: Vec<f64> = sol.rows.iter().map(|r| r.lam).collect();
    let lmax = l.iter().cloned().fold(0.0, f64::max);
    let omax = o.iter().cloned().fold(0.0, f64::max);
    let first = |th: f64| sol.rows.iter().find(|r| r.lam > th * lmax).map(|r| r.t).unwrap_or(f64::NAN);
    let last = |th: f64| sol.rows.iter().rev().find(|r| r.lam > th * lmax).map(|r| r.t).unwrap_or(f64::NAN);
    let s_end = sol.rows.last().map(|r| r.s).unwrap_or(1.0);
    Critical {
        peak_o: refined_peak(&ts, &o),
        peak_lam: refined_peak(&ts, &l),
        onset50: first(0.5),
        end50: last(0.5),
        onset5: first(0.05),
        end5: last(0.05),
        onset1: first(0.01),
        end1: last(0.01),
        omax,
        lmax,
        logred: -(s_end.max(1e-300)).log10(),
    }
}

/// Relative residual of the nitrogen ledger N + O + A + R + G = kappa (q_n + q_a) t at the end of the run.
pub fn ledger_residual(sol: &Sol, p: &Params) -> f64 {
    let r = sol.rows.last().expect("rows");
    let total = r.n + r.o + r.a + r.r + r.g;
    let expect = p.kappa * (QN0 + QA0) * r.t;
    (total - expect) / expect
}

// ------------------------------------------------------------------ closed-form formula
/// Free-running reagent amounts (no consumption): N = kappa q_n t, P = kappa q_p t, A = kappa q_a t.
/// Returns (formation rate of ONOOH r1, [H+]).
pub fn r_formula(p: &Params, t: f64) -> (f64, f64) {
    let a = p.kappa * QA0 * t;
    let nn = p.kappa * QN0 * t;
    let pp = p.kappa * QP0 * t;
    let h = (0.5 * ((a - KA_N) + ((a - KA_N) * (a - KA_N) + 4.0 * KA_N * (a + nn)).sqrt())).max(H0);
    let f_n = h / (h + KA_N);
    (p.k1 * h * nn * (1.0 - f_n) * pp * eta(t, p), h)
}

/// Level 0 (quasi-steady state): O = r1 / (k_iso f_O).
pub fn o_qss(p: &Params, t: f64) -> f64 {
    let (r, h) = r_formula(p, t);
    r / (p.k_iso * h / (h + KA_O))
}

/// Level 2 (convolution): exact solution of dO/dt = r1 - k_iso f_O O for the free-running reagents,
///   O(t) = integral_0^t r1(s) exp(-integral_s^t k_iso f_O dt') ds,
/// evaluated with an exponential integrator on a fine grid. Returns O on the output grid (every OUT_DT).
pub fn o_rows(p: &Params) -> Vec<f64> {
    let dtf = 0.005;
    let n = (T_END / dtf).round() as usize;
    let node = |i: usize| {
        let t = i as f64 * dtf;
        let (r, h) = r_formula(p, t);
        (r, p.k_iso * h / (h + KA_O))
    };
    let mut o = vec![0.0f64; n + 1];
    let mut prev = node(0);
    for i in 0..n {
        let cur = node(i + 1);
        let l = 0.5 * (prev.1 + cur.1);
        let e = (-l * dtf).exp();
        o[i + 1] = o[i] * e + (1.0 - e) / l * 0.5 * (prev.0 + cur.0);
        prev = cur;
    }
    let step = (OUT_DT / dtf).round() as usize;
    let nrows = (T_END / OUT_DT).round() as usize + 1;
    (0..nrows).map(|k| o[(k * step).min(n)]).collect()
}

pub struct FormulaCheck {
    pub text: String,
    pub csv: String,
    pub o_rows: Vec<f64>,
    pub err_at_peak: f64,
    pub err_mean: f64,
    pub err_max: f64,
    pub logred_formula: f64,
}

pub fn formula_check(sol: &Sol, p: &Params, c: &Critical) -> FormulaCheck {
    let o2 = o_rows(p);
    let mut csv = String::from("t_s,ONOOH_ode_uM,ONOOH_qss_uM,ONOOH_convolution_uM,err_over_Omax,kill_rate_formula,survival_formula\n");
    let mut s_f = 1.0f64;
    let mut prev_lam = 0.0;
    let (mut sum, mut mx) = (0.0, 0.0f64);
    let mut lam_f = Vec::with_capacity(sol.rows.len());
    for (i, r) in sol.rows.iter().enumerate() {
        let lam = p.k_kill * hill(o2[i], p);
        lam_f.push(lam);
        if i > 0 {
            s_f *= (-0.5 * (lam + prev_lam) * OUT_DT).exp();
        }
        prev_lam = lam;
        let rel = (o2[i] - r.o).abs() / c.omax.max(1e-300);
        sum += rel;
        mx = mx.max(rel);
        let _ = writeln!(csv, "{:.3},{:.6e},{:.6e},{:.6e},{:.4e},{:.6e},{:.6e}", r.t, r.o, o_qss(p, r.t), o2[i], rel, lam, s_f);
    }
    let ip = ((c.peak_o / OUT_DT).round() as usize).min(o2.len() - 1);
    let err_at_peak = (o2[ip] - sol.rows[ip].o).abs() / sol.rows[ip].o.max(1e-300);
    let mean = sum / sol.rows.len() as f64;
    let logred_formula = -(s_f.max(1e-300)).log10();
    let lmax_f = lam_f.iter().cloned().fold(0.0, f64::max);
    let t_on_f = sol.rows.iter().zip(lam_f.iter()).find(|(_, l)| **l > 0.01 * lmax_f).map(|(r, _)| r.t).unwrap_or(f64::NAN);
    let t_off_f = sol.rows.iter().zip(lam_f.iter()).rev().find(|(_, l)| **l > 0.01 * lmax_f).map(|(r, _)| r.t).unwrap_or(f64::NAN);
    let mut text = String::new();
    let _ = writeln!(text, "CLOSED-FORM DESCRIPTION OF THE SIMULATION");
    let _ = writeln!(text, "=========================================");
    let _ = writeln!(text, "Free-running reagents (uM):  N(t) = kappa q_n t,  P(t) = kappa q_p t,  A(t) = kappa q_a t");
    let _ = writeln!(text, "   kappa = {:.4},  q_n = {QN0} uM/s,  q_p = {QP0} uM/s,  q_a = {QA0} uM/s", p.kappa);
    let _ = writeln!(text, "Electroneutrality:  h(t) = 1/2 [ (A-Ka) + sqrt((A-Ka)^2 + 4 Ka (A+N)) ],  pH = 6 - log10 h   (Ka = {} uM)", KA_N);
    let _ = writeln!(text, "Coupling envelope:  eta(t) = u^a (1-u)^b / [um^a (1-um)^b] * (t/{})^-m,  u = (t-{})/({}),  um = a/(a+b)", p.t_peak, p.t_on, p.t_off - p.t_on);
    let _ = writeln!(text, "   a = {:.3},  b = {:.3},  m = {:.5},  window end t_off = {:.4} s   (m and t_off solved by the calibration)", p.env_a, p.env_b, p.env_m, p.t_off);
    let _ = writeln!(text, "ONOOH formation rate:  r1(t) = k1 h N Ka/(Ka+h) P eta(t),   k1 = {:.3e} uM^-2 s^-1", p.k1);
    let _ = writeln!(text, "Level 0 (quasi-steady, lifetime tau << 30 s):  O(t) = r1(t) / (k_iso f_O),   f_O = h/(h+Ka_O),  k_iso = {} 1/s", p.k_iso);
    let _ = writeln!(text, "Level 2 (exact for free-running reagents):  O(t) = integral_0^t r1(s) exp(-integral_s^t k_iso f_O dt') ds");
    let _ = writeln!(text, "   inside the window  O ~ (k1 q_a q_n q_p / k_iso) kappa^3 t^3 eta(t) (1 - f_N);  after t_off  O decays as exp(-(t-t_off) k_iso f_O)");
    let _ = writeln!(text, "Kill hazard:  lambda(t) = k_kill O^n/(O^n + kc^n),  n = {},  kc = {:.4e} uM,  k_kill = {:.4e} 1/s", p.n_hill, p.kc, p.k_kill);
    let _ = writeln!(text, "Survival:  S(t) = exp( - integral_0^t lambda dt' ),   log10 reduction = {:.3} (formula) vs {:.3} (ODE)", logred_formula, c.logred);
    let _ = writeln!(text, "Kill window (hazard above 1 % of its maximum):  {:.2} s .. {:.2} s (formula)  vs  {:.2} s .. {:.2} s (ODE)", t_on_f, t_off_f, c.onset1, c.end1);
    let _ = writeln!(text, "Accuracy of level 2 against the ODE:  at the ONOOH peak {:.1} %,  mean {:.1} % and max {:.1} % of O_max over the whole run", 100.0 * err_at_peak, 100.0 * mean, 100.0 * mx);
    let _ = writeln!(text, "(the remaining error is the consumption of N and P by the reaction and by HNO2 decay, which the free-running reagents ignore)");
    FormulaCheck { text, csv, o_rows: o2, err_at_peak, err_mean: mean, err_max: mx, logred_formula }
}

// ------------------------------------------------------------------ convergence study
pub fn convergence(p: &Params) -> String {
    let reference = simulate(p, 1e-12, 1e-20);
    let cr = critical(&reference);
    let mut out = String::from("rtol,steps,rejected,max_rel_err_ONOOH,abs_err_pH,abs_err_logred,peak_time_err_s\n");
    for k in 3..=10 {
        let rtol = 10f64.powi(-k);
        let sol = simulate(p, rtol, rtol * 1e-6);
        let mut eo = 0.0f64;
        let mut eph = 0.0f64;
        for (a, b) in sol.rows.iter().zip(reference.rows.iter()) {
            eo = eo.max((a.o - b.o).abs() / cr.omax.max(1e-300));
            eph = eph.max((a.ph - b.ph).abs());
        }
        let c = critical(&sol);
        let _ = writeln!(
            out,
            "{:.0e},{},{},{:.4e},{:.4e},{:.4e},{:.4e}",
            rtol,
            sol.steps,
            sol.rejected,
            eo,
            eph,
            (c.logred - cr.logred).abs(),
            (c.peak_o - cr.peak_o).abs()
        );
    }
    out
}

// ------------------------------------------------------------------ uncertainty and sensitivity
pub const PARAM_NAMES: [&str; 5] = ["kappa", "k1", "k_iso", "kc", "k_kill"];
const PARAM_SIGMA: [f64; 5] = [0.20, 0.30, 0.15, 0.50, 0.25]; // relative (log-normal) standard deviations
pub const OUT_NAMES: [&str; 5] = ["O_max", "t_peak", "t_onset", "t_end", "logred"];

pub struct Uq {
    pub n: usize,
    pub grid: Vec<f64>,
    /// 5 %, 50 %, 95 % bands of ONOOH, pH and log10 reduction on `grid`.
    pub o: [Vec<f64>; 3],
    pub ph: [Vec<f64>; 3],
    pub lr: [Vec<f64>; 3],
    pub summary: String,
    pub sens: [[f64; 5]; 5],
}

fn pct(v: &mut Vec<f64>, q: f64) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let x = q * (v.len() - 1) as f64;
    let i = x.floor() as usize;
    let j = (i + 1).min(v.len() - 1);
    v[i] + (x - i as f64) * (v[j] - v[i])
}

fn corr(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for i in 0..x.len() {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    if sxx <= 0.0 || syy <= 0.0 {
        0.0
    } else {
        sxy / (sxx * syy).sqrt()
    }
}

struct Sample {
    z: [f64; 5],
    out: [f64; 5],
    curves: [Vec<f64>; 3], // ONOOH, pH, log10 reduction on the coarse grid
}

pub fn uncertainty(p: &Params, n: usize, seed: u64) -> Uq {
    let stride = 10usize; // 0.5 s grid
    let mut samples: Vec<Option<Sample>> = (0..n).map(|_| None).collect();
    // The random numbers are drawn first, in order, so that the result does not depend on the thread count.
    let mut rng = Rng::new(seed);
    let draws: Vec<[f64; 5]> = (0..n).map(|_| std::array::from_fn(|_| rng.normal())).collect();
    let nt = std::thread::available_parallelism().map(|x| x.get()).unwrap_or(1).min(8);
    let chunk = (n + nt - 1) / nt.max(1);
    std::thread::scope(|scope| {
        for (ci, part) in samples.chunks_mut(chunk.max(1)).enumerate() {
            let draws = &draws;
            scope.spawn(move || {
                for (j, slot) in part.iter_mut().enumerate() {
                    let z = draws[ci * chunk + j];
                    let mut q = p.clone();
                    let m: Vec<f64> = (0..5).map(|k| (PARAM_SIGMA[k] * z[k]).exp()).collect();
                    q.kappa *= m[0];
                    q.k1 *= m[1];
                    q.k_iso *= m[2];
                    q.kc *= m[3];
                    q.k_kill *= m[4];
                    let sol = simulate(&q, 1e-8, 1e-14);
                    let c = critical(&sol);
                    let mut o = Vec::new();
                    let mut ph = Vec::new();
                    let mut lr = Vec::new();
                    for r in sol.rows.iter().step_by(stride) {
                        o.push(r.o);
                        ph.push(r.ph);
                        lr.push(-(r.s.max(1e-300)).log10());
                    }
                    *slot = Some(Sample {
                        z,
                        out: [c.omax, c.peak_o, c.onset1, c.end1, c.logred],
                        curves: [o, ph, lr],
                    });
                }
            });
        }
    });
    let samples: Vec<Sample> = samples.into_iter().flatten().collect();
    let grid: Vec<f64> = (0..samples[0].curves[0].len()).map(|i| (i * stride) as f64 * OUT_DT).collect();
    let band = |which: usize| -> [Vec<f64>; 3] {
        let mut b = [Vec::new(), Vec::new(), Vec::new()];
        for i in 0..grid.len() {
            let mut col: Vec<f64> = samples.iter().map(|s| s.curves[which][i]).collect();
            b[0].push(pct(&mut col, 0.05));
            b[1].push(pct(&mut col, 0.50));
            b[2].push(pct(&mut col, 0.95));
        }
        b
    };
    let o = band(0);
    let ph = band(1);
    let lr = band(2);
    let mut summary = String::new();
    let _ = writeln!(summary, "UNCERTAINTY ({} Monte Carlo runs, log-normal inputs)", samples.len());
    for k in 0..5 {
        let _ = writeln!(summary, "  {:8}  relative sigma = {:.0} %", PARAM_NAMES[k], 100.0 * PARAM_SIGMA[k]);
    }
    let mut sens = [[0.0; 5]; 5];
    for (oi, name) in OUT_NAMES.iter().enumerate() {
        let mut col: Vec<f64> = samples.iter().map(|s| s.out[oi]).collect();
        let (a, b, c) = (pct(&mut col, 0.05), pct(&mut col, 0.5), pct(&mut col, 0.95));
        let _ = writeln!(summary, "  {:8}  5 % = {:.4e}   median = {:.4e}   95 % = {:.4e}", name, a, b, c);
        let y: Vec<f64> = samples.iter().map(|s| if oi == 0 { s.out[0].max(1e-300).ln() } else { s.out[oi] }).collect();
        for k in 0..5 {
            let x: Vec<f64> = samples.iter().map(|s| s.z[k]).collect();
            sens[oi][k] = corr(&x, &y);
        }
    }
    let _ = writeln!(summary, "  Sensitivity = Pearson correlation of each input (log scale) with each output:");
    let _ = write!(summary, "  {:8}", "");
    for name in PARAM_NAMES {
        let _ = write!(summary, " {:>8}", name);
    }
    let _ = writeln!(summary);
    for (oi, name) in OUT_NAMES.iter().enumerate() {
        let _ = write!(summary, "  {:8}", name);
        for k in 0..5 {
            let _ = write!(summary, " {:8.3}", sens[oi][k]);
        }
        let _ = writeln!(summary);
    }
    Uq { n: samples.len(), grid, o, ph, lr, summary, sens }
}

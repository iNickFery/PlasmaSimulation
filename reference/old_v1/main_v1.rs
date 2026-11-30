//! Plasma-activated water (gliding arc, air) -> pH, ONOOH and E. coli inactivation.
//! Stiff ODE system solved with an adaptive Rosenbrock23 method (L-stable, like MATLAB ode23s).

use ab_glyph::FontArc;
use gif::{Encoder, Frame, Repeat};
use plotters::coord::Shift;
use plotters::prelude::*;
use plotters::style::{register_font, FontStyle};
use std::error::Error;
use std::f64::consts::{PI, SQRT_2};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

type Res<T> = Result<T, Box<dyn Error>>;
type Area<'a> = DrawingArea<BitMapBackend<'a>, Shift>;

const FONT: &[u8] = include_bytes!("../assets/DejaVuSans.ttf");

// ------------------------------------------------------------------ parameters
// Units: uM (umol/L) and s.
#[derive(Clone, Debug)]
struct Params {
    ka_hno2: f64,
    ka_o: f64,
    k1: f64,
    k_iso: f64,
    k_dis: f64,
    k_p: f64,
    q_h: f64,
    q_n: f64,
    q_p: f64,
    t_on: f64,
    t_off: f64,
    t_pk: f64,
    w: f64,
    amp: f64,
    tau: f64,
    kc: f64,
    n_hill: i32,
    k_kill: f64,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            ka_hno2: 446.7,
            ka_o: 0.158,
            k1: 1.1e-9,
            k_iso: 1.1,
            k_dis: 1.34e-5,
            k_p: 1e-3,
            q_h: 0.19,
            q_n: 0.41,
            q_p: 0.61,
            t_on: 30.0,
            t_off: 90.0,
            t_pk: 60.0,
            w: 0.4,
            amp: 0.0,
            tau: 14.0,
            kc: 2e-6,
            n_hill: 2,
            k_kill: 0.25,
        }
    }
}

impl Params {
    fn parse(txt: &str) -> Res<Self> {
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
            let x: f64 = v
                .parse()
                .map_err(|_| format!("params line {}: bad number '{}'", no + 1, v))?;
            match k {
                "ka_hno2" => p.ka_hno2 = x,
                "ka_o" => p.ka_o = x,
                "k1" => p.k1 = x,
                "k_iso" => p.k_iso = x,
                "k_dis" => p.k_dis = x,
                "k_p" => p.k_p = x,
                "q_h" => p.q_h = x,
                "q_n" => p.q_n = x,
                "q_p" => p.q_p = x,
                "t_on" => p.t_on = x,
                "t_off" => p.t_off = x,
                "t_pk" => p.t_pk = x,
                "w" => p.w = x,
                "amp" => p.amp = x,
                "tau" => p.tau = x,
                "kc" => p.kc = x,
                "n_hill" => p.n_hill = x as i32,
                "k_kill" => p.k_kill = x,
                other => return Err(format!("params line {}: unknown key '{}'", no + 1, other).into()),
            }
        }
        Ok(p)
    }
}

const T_END: f64 = 120.0;
const OUT_DT: f64 = 0.05;
type V = [f64; 5]; // [h = [H+], N = nitrite total, P = H2O2, O = ONOOH total, S = live fraction]

fn sig(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}

fn gate(t: f64, p: &Params) -> f64 {
    sig((t - p.t_on) / p.w) * sig((p.t_off - t) / p.w)
}

fn hill(o: f64, p: &Params) -> f64 {
    let o = o.max(0.0);
    let a = o.powi(p.n_hill);
    a / (a + p.kc.powi(p.n_hill))
}

// ------------------------------------------------------------------ model
//   pH = 6 - log10(h[uM])
//   r1   = k1 h N P gate(t)           NO2- + H2O2 + H+ -> ONOOH
//   riso = k_iso fO O                 ONOOH -> NO3- + H+
//   rdis = k_dis (fN N)^2             2 HNO2 -> NO + NO2 + H2O
//   dh/dt = q_h - r1 + riso ; dN/dt = q_n - r1 - 2 rdis ; dP/dt = S_P - r1 - k_p P
//   dO/dt = r1 - riso ;       dS/dt = -k_kill Hill(O) S
fn rhs(t: f64, y: &V, p: &Params) -> V {
    let h = y[0].max(1e-9);
    let (n, pp, o) = (y[1].max(0.0), y[2].max(0.0), y[3].max(0.0));
    let s = y[4];
    let f_n = h / (h + p.ka_hno2);
    let f_o = h / (h + p.ka_o);
    let g = gate(t, p);
    let r1 = p.k1 * h * n * pp * g;
    let riso = p.k_iso * f_o * o;
    let rdis = p.k_dis * (f_n * n).powi(2);
    let src_p = p.q_p * (1.0 + p.amp * (-((t - p.t_pk) / p.tau).powi(2)).exp());
    [
        p.q_h - r1 + riso,
        p.q_n - r1 - 2.0 * rdis,
        src_p - r1 - p.k_p * pp,
        r1 - riso,
        -p.k_kill * hill(o, p) * s,
    ]
}

// ------------------------------------------------------------------ solver
fn solve(mut a: [[f64; 5]; 5], mut b: V) -> V {
    for c in 0..5 {
        let mut piv = c;
        for r in c + 1..5 {
            if a[r][c].abs() > a[piv][c].abs() {
                piv = r;
            }
        }
        a.swap(c, piv);
        b.swap(c, piv);
        for r in c + 1..5 {
            let m = a[r][c] / a[c][c];
            for k in c..5 {
                a[r][k] -= m * a[c][k];
            }
            b[r] -= m * b[c];
        }
    }
    let mut x = [0.0; 5];
    for i in (0..5).rev() {
        let mut s = b[i];
        for k in i + 1..5 {
            s -= a[i][k] * x[k];
        }
        x[i] = s / a[i][i];
    }
    x
}

/// One Rosenbrock23 step (Shampine & Reichelt). Returns (new state, error estimate).
fn ros23_step(t: f64, y: &V, h: f64, p: &Params) -> (V, V) {
    let d = 1.0 / (2.0 + SQRT_2);
    let e32 = 6.0 + SQRT_2;
    let f0 = rhs(t, y, p);
    let mut jac = [[0.0; 5]; 5];
    for j in 0..5 {
        let dj = 1e-7 * y[j].abs().max(1e-6);
        let mut yp = *y;
        yp[j] += dj;
        let fp = rhs(t, &yp, p);
        for i in 0..5 {
            jac[i][j] = (fp[i] - f0[i]) / dj;
        }
    }
    let dt = 1e-5;
    let ft = rhs(t + dt, y, p);
    let tt: V = std::array::from_fn(|i| (ft[i] - f0[i]) / dt);
    let mut w = [[0.0; 5]; 5];
    for i in 0..5 {
        for j in 0..5 {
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

#[derive(Clone, Copy)]
struct Row {
    t: f64,
    ph: f64,
    n: f64,
    p: f64,
    o: f64,
    s: f64,
    kill: f64,
    h: f64,
}

struct Sol {
    rows: Vec<Row>,
    steps: usize,
    rejected: usize,
}

impl Sol {
    fn at(&self, t: f64) -> Row {
        let x = (t / OUT_DT).clamp(0.0, (self.rows.len() - 1) as f64);
        let i = (x.floor() as usize).min(self.rows.len() - 2);
        let f = x - i as f64;
        let (a, b) = (self.rows[i], self.rows[i + 1]);
        let l = |u: f64, v: f64| u + f * (v - u);
        Row {
            t,
            ph: l(a.ph, b.ph),
            n: l(a.n, b.n),
            p: l(a.p, b.p),
            o: l(a.o, b.o),
            s: l(a.s, b.s),
            kill: l(a.kill, b.kill),
            h: l(a.h, b.h),
        }
    }
}

fn make_row(t: f64, y: &V, p: &Params) -> Row {
    Row {
        t,
        ph: 6.0 - y[0].max(1e-9).log10(),
        h: y[0],
        n: y[1],
        p: y[2],
        o: y[3],
        s: y[4],
        kill: p.k_kill * hill(y[3], p),
    }
}

fn simulate(p: &Params) -> Sol {
    let (rtol, atol) = (1e-8, 1e-14);
    let mut y: V = [2.5, 0.0, 0.0, 0.0, 1.0]; // distilled water, pH about 5.6
    let mut t: f64 = 0.0;
    let mut h: f64 = 1e-3;
    let (mut steps, mut rejected) = (0usize, 0usize);
    let nsteps = (T_END / OUT_DT).round() as usize;
    let mut rows = vec![make_row(0.0, &y, p)];
    for k in 1..=nsteps {
        let t_target = k as f64 * OUT_DT;
        while t < t_target - 1e-12 {
            let hh = h.min(t_target - t).min(0.05).max(1e-9);
            let (yn, err) = ros23_step(t, &y, hh, p);
            let mut en: f64 = 0.0;
            for i in 0..5 {
                let sc = atol + rtol * y[i].abs().max(yn[i].abs());
                en = en.max(err[i].abs() / sc);
            }
            let fac = (0.9 * en.max(1e-10).powf(-1.0 / 3.0)).clamp(0.2, 5.0);
            if en <= 1.0 || hh <= 1e-9 {
                t += hh;
                y = yn;
                h = hh * fac;
                steps += 1;
            } else {
                h = hh * fac;
                rejected += 1;
            }
        }
        y[3] = y[3].max(0.0);
        rows.push(make_row(t_target, &y, p));
    }
    Sol { rows, steps, rejected }
}

// ------------------------------------------------------------------ summary of critical points
struct Critical {
    onset: f64,
    peak: f64,
    end: f64,
    kmax: f64,
    omax: f64,
    s_final: f64,
}

fn critical(sol: &Sol) -> Critical {
    let kmax = sol.rows.iter().map(|r| r.kill).fold(0.0, f64::max);
    let omax = sol.rows.iter().map(|r| r.o).fold(1e-30, f64::max);
    let peak = sol
        .rows
        .iter()
        .max_by(|a, b| a.kill.partial_cmp(&b.kill).unwrap())
        .map(|r| r.t)
        .unwrap_or(f64::NAN);
    let onset = sol.rows.iter().find(|r| r.kill > 0.5 * kmax).map(|r| r.t).unwrap_or(f64::NAN);
    let end = sol.rows.iter().rev().find(|r| r.kill > 0.5 * kmax).map(|r| r.t).unwrap_or(f64::NAN);
    Critical { onset, peak, end, kmax, omax, s_final: sol.rows.last().map(|r| r.s).unwrap_or(1.0) }
}

// ------------------------------------------------------------------ drawing
fn rnd(seed: u64) -> f64 {
    let mut z = seed.wrapping_add(0x9E3779B97F4A7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

struct Series {
    ts: Vec<f64>,
    ph: Vec<f64>,
    o: Vec<f64>,
    kill: Vec<f64>,
    live: Vec<f64>,
}

impl Series {
    fn new(sol: &Sol) -> Self {
        Series {
            ts: sol.rows.iter().map(|r| r.t).collect(),
            ph: sol.rows.iter().map(|r| r.ph).collect(),
            o: sol.rows.iter().map(|r| r.o).collect(),
            kill: sol.rows.iter().map(|r| r.kill).collect(),
            live: sol.rows.iter().map(|r| 100.0 * r.s).collect(),
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn plot_series(
    area: &Area<'_>,
    title: &str,
    ylab: &str,
    ts: &[f64],
    ys: &[f64],
    tcur: Option<f64>,
    color: RGBColor,
    scale: f64,
) -> Res<()> {
    let ymax_raw = ys.iter().cloned().fold(f64::MIN, f64::max);
    let ymin_raw = ys.iter().cloned().fold(f64::MAX, f64::min);
    let span = (ymax_raw - ymin_raw).max(1e-300);
    let (ymin, ymax) = (ymin_raw - 0.05 * span, ymax_raw + 0.10 * span);
    let fs = (24.0 * scale) as u32;
    let mut chart = ChartBuilder::on(area)
        .caption(title, ("sans-serif", fs))
        .margin((10.0 * scale) as u32)
        .margin_right((34.0 * scale) as u32)
        .x_label_area_size((36.0 * scale) as u32)
        .y_label_area_size((90.0 * scale) as u32)
        .build_cartesian_2d(0f64..T_END, ymin..ymax)?;
    chart
        .configure_mesh()
        .x_desc("t (s)")
        .y_desc(ylab)
        .x_labels(7)
        .y_labels(6)
        .light_line_style(TRANSPARENT)
        .x_label_formatter(&|v| format!("{:.0}", v))
        .label_style(("sans-serif", (16.0 * scale) as u32))
        .axis_desc_style(("sans-serif", (18.0 * scale) as u32))
        .y_label_formatter(&|v| {
            if v.abs() >= 1e4 || (v.abs() < 1e-2 && *v != 0.0) {
                format!("{:.1e}", v)
            } else {
                format!("{:.3}", v)
            }
        })
        .draw()?;
    let faded = if tcur.is_some() { 0.25 } else { 1.0 };
    chart.draw_series(LineSeries::new(
        ts.iter().cloned().zip(ys.iter().cloned()),
        color.mix(faded).stroke_width((3.0 * scale).max(1.0) as u32),
    ))?;
    for tk in [30.0, 60.0, 90.0] {
        chart.draw_series(LineSeries::new(
            vec![(tk, ymin), (tk, ymax)],
            RED.mix(0.55).stroke_width((2.0 * scale).max(1.0) as u32),
        ))?;
    }
    if let Some(tc) = tcur {
        chart.draw_series(LineSeries::new(
            ts.iter().cloned().zip(ys.iter().cloned()).take_while(|(t, _)| *t <= tc),
            color.stroke_width((4.0 * scale).max(1.0) as u32),
        ))?;
        chart.draw_series(LineSeries::new(
            vec![(tc, ymin), (tc, ymax)],
            BLACK.stroke_width((2.0 * scale).max(1.0) as u32),
        ))?;
    }
    Ok(())
}

fn draw_schematic(a: &Area<'_>, r: &Row, omax: f64, scale: f64) -> Res<()> {
    let (w, h) = a.dim_in_pixel();
    let (w, h) = (w as i32, h as i32);
    let sc = |v: f64| (v * scale) as i32;
    let cx = w / 2;
    let y_noz = sc(85.0);
    let y_surf = y_noz + (h as f64 * 0.17) as i32; // stands for the 2 cm gap
    let y_bot = h - sc(170.0);
    let (x0, x1) = (sc(40.0), w - sc(40.0));
    let tint = if omax > 0.0 { (r.o / omax).clamp(0.0, 1.0) } else { 0.0 };
    let water = RGBColor((90.0 + 110.0 * tint) as u8, (160.0 - 80.0 * tint) as u8, 235);
    a.draw(&Rectangle::new([(x0, y_surf), (x1, y_bot)], water.mix(0.55).filled()))?;
    a.draw(&Rectangle::new([(x0, y_surf - sc(20.0)), (x1, y_bot)], BLACK.stroke_width(3)))?;
    a.draw(&Rectangle::new([(cx - sc(25.0), sc(45.0)), (cx + sc(25.0), y_noz)], RGBColor(90, 90, 90).filled()))?;
    // gliding arc
    let fs = (r.t * 30.0) as u64;
    let pts: Vec<(i32, i32)> = (0..=16u64)
        .map(|k| {
            let f = k as f64 / 16.0;
            let dx = (rnd(fs * 31 + k) - 0.5) * 70.0 * scale * (PI * f).sin();
            (cx + dx as i32, y_noz + ((y_surf - y_noz) as f64 * f) as i32)
        })
        .collect();
    a.draw(&PathElement::new(pts, RGBColor(170, 60, 255).stroke_width(4)))?;
    let fnt = ("sans-serif", sc(22.0)).into_font();
    a.draw(&PathElement::new(vec![(cx + sc(110.0), y_noz), (cx + sc(110.0), y_surf)], BLACK.stroke_width(2)))?;
    a.draw(&Text::new("2 cm", (cx + sc(120.0), (y_noz + y_surf) / 2), fnt.clone()))?;
    // ONOOH (purple dots) and bacteria (green alive / red dead)
    let n_o = (tint * 160.0) as u64;
    for j in 0..n_o {
        let sd = j * 7 + (r.t * 8.0) as u64 * 104729;
        let x = x0 + 5 + (rnd(sd) * (x1 - x0 - 10) as f64) as i32;
        let y = y_surf + 5 + (rnd(sd + 1) * (y_bot - y_surf - 10) as f64) as i32;
        a.draw(&Circle::new((x, y), sc(2.0), RGBColor(120, 0, 160).filled()))?;
    }
    for i in 0..160u64 {
        let x = x0 + 12 + (rnd(i * 2 + 1000) * (x1 - x0 - 24) as f64) as i32;
        let y = y_surf + 15 + (rnd(i * 2 + 1001) * (y_bot - y_surf - 30) as f64) as i32;
        let alive = rnd(i + 5000) < r.s;
        let c = if alive { RGBColor(20, 150, 40) } else { RGBColor(210, 30, 30) };
        a.draw(&Circle::new((x, y), sc(5.0), c.filled()))?;
    }
    let big = ("sans-serif", sc(24.0)).into_font();
    let line = sc(34.0);
    a.draw(&Text::new(format!("t = {:6.1} s", r.t), (x0, y_bot + sc(15.0)), big.clone()))?;
    a.draw(&Text::new(format!("pH = {:.2}", r.ph), (x0, y_bot + sc(15.0) + line), big.clone()))?;
    a.draw(&Text::new(format!("ONOOH = {:.2e} uM", r.o), (x0, y_bot + sc(15.0) + 2 * line), big.clone()))?;
    a.draw(&Text::new(
        format!("live E. coli = {:.1} %", 100.0 * r.s),
        (x0, y_bot + sc(15.0) + 3 * line),
        big,
    ))?;
    a.draw(&Text::new("Gliding arc / 100 mL distilled water", (x0, sc(8.0)), fnt))?;
    Ok(())
}

fn render_frame(buf: &mut [u8], w: u32, h: u32, t: f64, sol: &Sol, se: &Series, omax: f64) -> Res<()> {
    let scale = w as f64 / 960.0;
    let root = BitMapBackend::with_buffer(buf, (w, h)).into_drawing_area();
    root.fill(&WHITE)?;
    let (left, right) = root.split_horizontally((w as f64 * 0.36) as u32);
    let rows = right.split_evenly((3, 1));
    draw_schematic(&left, &sol.at(t), omax, scale)?;
    plot_series(&rows[0], "pH", "pH", &se.ts, &se.ph, Some(t), RGBColor(0, 90, 200), scale)?;
    plot_series(&rows[1], "ONOOH", "uM", &se.ts, &se.o, Some(t), RGBColor(130, 0, 170), scale)?;
    plot_series(&rows[2], "E. coli kill rate", "1/s", &se.ts, &se.kill, Some(t), RGBColor(20, 140, 40), scale)?;
    root.present()?;
    Ok(())
}

fn static_png(path: &Path, title: &str, ylab: &str, ts: &[f64], ys: &[f64], c: RGBColor) -> Res<()> {
    let (w, h) = (1600u32, 900u32);
    let mut buf = vec![0u8; (w * h * 3) as usize];
    {
        let root = BitMapBackend::with_buffer(&mut buf, (w, h)).into_drawing_area();
        root.fill(&WHITE)?;
        plot_series(&root, title, ylab, ts, ys, None, c, 1.6)?;
        root.present()?;
    }
    image::save_buffer(path, &buf, w, h, image::ColorType::Rgb8)?;
    Ok(())
}

// ------------------------------------------------------------------ CLI
struct Cli {
    out: PathBuf,
    params: PathBuf,
    no_video: bool,
    no_mp4: bool,
    no_gif: bool,
    speed: f64,
    gif_speed: f64,
    fps_mp4: f64,
}

fn parse_cli() -> Res<Cli> {
    let mut c = Cli {
        out: PathBuf::from("results"),
        params: PathBuf::from("params.txt"),
        no_video: false,
        no_mp4: false,
        no_gif: false,
        speed: 1.0,
        gif_speed: 4.0,
        fps_mp4: 30.0,
    };
    let args: Vec<String> = std::env::args().skip(1).collect();
    let need = |i: usize, name: &str| -> Res<String> {
        args.get(i).cloned().ok_or_else(|| format!("{} needs a value", name).into())
    };
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                c.out = PathBuf::from(need(i, "--out")?);
            }
            "--params" => {
                i += 1;
                c.params = PathBuf::from(need(i, "--params")?);
            }
            "--speed" => {
                i += 1;
                c.speed = need(i, "--speed")?.parse()?;
            }
            "--gif-speed" => {
                i += 1;
                c.gif_speed = need(i, "--gif-speed")?.parse()?;
            }
            "--fps" => {
                i += 1;
                c.fps_mp4 = need(i, "--fps")?.parse()?;
            }
            "--no-video" => c.no_video = true,
            "--no-mp4" => c.no_mp4 = true,
            "--no-gif" => c.no_gif = true,
            "--help" | "-h" => {
                println!(
                    "plasma_sim [--params params.txt] [--out results] [--speed 1] [--gif-speed 4] [--fps 30]\n\
                     \x20          [--no-video] [--no-gif] [--no-mp4]"
                );
                std::process::exit(0);
            }
            other => return Err(format!("unknown option '{}'", other).into()),
        }
        i += 1;
    }
    if !(c.speed > 0.0) || !(c.gif_speed > 0.0) || !(c.fps_mp4 > 0.0) {
        return Err("--speed, --gif-speed and --fps must be positive".into());
    }
    Ok(c)
}

fn register() -> Res<()> {
    // also validate that the font parses, so that a broken file fails early
    FontArc::try_from_slice(FONT).map_err(|e| format!("font: {e}"))?;
    register_font("sans-serif", FontStyle::Normal, FONT).map_err(|_| "font registration failed")?;
    Ok(())
}

fn write_csv(path: &Path, sol: &Sol) -> Res<()> {
    let mut f = BufWriter::new(File::create(path)?);
    writeln!(
        f,
        "t_s,pH,H_uM,nitrite_uM,H2O2_uM,ONOOH_uM,live_fraction,dead_fraction,kill_rate_per_s,log10_reduction"
    )?;
    for r in &sol.rows {
        writeln!(
            f,
            "{:.3},{:.6},{:.6e},{:.6e},{:.6e},{:.6e},{:.8},{:.8},{:.6e},{:.6}",
            r.t,
            r.ph,
            r.h,
            r.n,
            r.p,
            r.o,
            r.s,
            1.0 - r.s,
            r.kill,
            -(r.s.max(1e-300)).log10()
        )?;
    }
    Ok(())
}

fn make_gif(path: &Path, sol: &Sol, se: &Series, omax: f64, speed: f64) -> Res<()> {
    let (w, h, fps) = (960u32, 540u32, 15.0);
    let mut file = BufWriter::new(File::create(path)?);
    let mut enc = Encoder::new(&mut file, w as u16, h as u16, &[])?;
    enc.set_repeat(Repeat::Infinite)?;
    let mut buf = vec![0u8; (w * h * 3) as usize];
    let n = (T_END / speed * fps) as usize;
    for i in 0..=n {
        render_frame(&mut buf, w, h, (i as f64 / fps * speed).min(T_END), sol, se, omax)?;
        let mut fr = Frame::from_rgb_speed(w as u16, h as u16, &buf, 10);
        fr.delay = (100.0 / fps).round() as u16;
        enc.write_frame(&fr)?;
    }
    Ok(())
}

fn make_mp4(path: &Path, sol: &Sol, se: &Series, omax: f64, speed: f64, fps: f64) -> Res<()> {
    let (w, h) = (1920u32, 1080u32);
    let mut child = Command::new("ffmpeg")
        .args([
            "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", &format!("{w}x{h}"), "-r",
            &fps.to_string(), "-i", "-", "-c:v", "libx264", "-preset", "medium", "-crf", "16", "-pix_fmt",
            "yuv420p", "-movflags", "+faststart",
        ])
        .arg(path)
        .stdin(Stdio::piped())
        .spawn()
        .map_err(|e| format!("cannot start ffmpeg (is it installed?): {e}"))?;
    let mut stdin = child.stdin.take().ok_or("no ffmpeg stdin")?;
    let mut buf = vec![0u8; (w * h * 3) as usize];
    let n = (T_END / speed * fps) as usize;
    for i in 0..=n {
        render_frame(&mut buf, w, h, (i as f64 / fps * speed).min(T_END), sol, se, omax)?;
        stdin.write_all(&buf)?;
    }
    drop(stdin);
    let status = child.wait()?;
    if !status.success() {
        return Err(format!("ffmpeg exited with {status}").into());
    }
    Ok(())
}

fn main() -> Res<()> {
    let cli = parse_cli()?;
    register()?;
    let p = if cli.params.exists() {
        Params::parse(&fs::read_to_string(&cli.params)?)?
    } else {
        eprintln!("warning: {} not found, using built-in defaults", cli.params.display());
        Params::default()
    };
    fs::create_dir_all(&cli.out)?;
    let sol = simulate(&p);
    let c = critical(&sol);
    let se = Series::new(&sol);

    write_csv(&cli.out.join("result.csv"), &sol)?;
    static_png(&cli.out.join("ph.png"), "pH of plasma-activated water", "pH", &se.ts, &se.ph, RGBColor(0, 90, 200))?;
    static_png(&cli.out.join("onooh.png"), "ONOOH concentration", "uM", &se.ts, &se.o, RGBColor(130, 0, 170))?;
    static_png(
        &cli.out.join("kill_rate.png"),
        "E. coli bactericidal rate (30 / 60 / 90 s marked)",
        "1/s",
        &se.ts,
        &se.kill,
        RGBColor(20, 140, 40),
    )?;
    static_png(&cli.out.join("live_fraction.png"), "Live E. coli (%)", "%", &se.ts, &se.live, RGBColor(20, 100, 40))?;

    let summary = format!(
        "solver steps = {} (rejected {})\n\
         kill onset (50% of max) = {:.2} s | maximum = {:.2} s | end (50% of max) = {:.2} s\n\
         max ONOOH = {:.3e} uM | max kill rate = {:.3} 1/s\n\
         pH: start {:.2}, end {:.2} | live E. coli at {} s = {:.3e} ({:.2} log10 reduction)\n",
        sol.steps,
        sol.rejected,
        c.onset,
        c.peak,
        c.end,
        c.omax,
        c.kmax,
        sol.rows[0].ph,
        sol.rows.last().unwrap().ph,
        T_END,
        c.s_final,
        -(c.s_final.max(1e-300)).log10()
    );
    print!("{summary}");
    fs::write(cli.out.join("summary.txt"), &summary)?;

    if !cli.no_video {
        if !cli.no_gif {
            make_gif(&cli.out.join("simulation.gif"), &sol, &se, c.omax, cli.gif_speed)?;
            println!("wrote simulation.gif");
        }
        if !cli.no_mp4 {
            make_mp4(&cli.out.join("simulation.mp4"), &sol, &se, c.omax, cli.speed, cli.fps_mp4)?;
            println!("wrote simulation.mp4");
        }
    }
    println!("done: results in {}", cli.out.display());
    Ok(())
}

// ------------------------------------------------------------------ tests
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rosenbrock_converges_and_matches_decay() {
        // Only ONOOH decays (gate closed at t = 0, no sources). Compare with the analytic first-order
        // decay (H+ changes slightly, hence the loose bound) and check that the error shrinks with h.
        let p = Params { q_h: 0.0, q_n: 0.0, q_p: 0.0, ..Params::default() };
        let run = |h: f64| {
            let (mut y, mut t): (V, f64) = ([2.5, 0.0, 0.0, 1.0, 1.0], 0.0);
            while t < 1.0 - 1e-12 {
                y = ros23_step(t, &y, h, &p).0;
                t += h;
            }
            y[3]
        };
        let fine = run(0.00125);
        let exact = (-p.k_iso * 2.5 / (2.5 + p.ka_o)).exp();
        assert!((fine - exact).abs() < 1e-2, "O = {} vs {}", fine, exact);
        let (e1, e2) = ((run(0.02) - fine).abs(), (run(0.01) - fine).abs());
        assert!(e2 < e1 * 0.5, "no convergence: {} -> {}", e1, e2);
    }

    #[test]
    fn params_parser_rejects_garbage() {
        assert!(Params::parse("foo = 1").is_err());
        assert!(Params::parse("k1 = abc").is_err());
        assert!(Params::parse("# only a comment\nk_iso = 1.2 # ok").is_ok());
    }

    #[test]
    fn default_params_file_parses() {
        let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/params.txt")).unwrap();
        let p = Params::parse(&txt).unwrap();
        assert!((p.k_iso - 1.1).abs() < 1e-12);
    }

    #[test]
    fn critical_times_match_the_observed_behaviour() {
        let txt = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/params.txt")).unwrap();
        let sol = simulate(&Params::parse(&txt).unwrap());
        let c = critical(&sol);
        assert!(sol.rows.iter().all(|r| r.t > 29.0 || r.s > 0.9999), "bacteria die before 30 s");
        assert!(c.onset > 30.0 && c.onset < 35.0, "onset {}", c.onset);
        assert!(c.end > 89.0 && c.end < 94.0, "end {}", c.end);
        assert!(c.peak > 55.0 && c.peak < 95.0, "peak {}", c.peak);
        assert!(sol.at(60.0).kill > 0.9 * c.kmax, "kill rate at 60 s is not near its maximum");
        assert!(sol.rows.last().unwrap().s < 1e-3, "not enough inactivation");
        let kill_after = sol.at(100.0).kill;
        assert!(kill_after < 1e-3 * c.kmax, "kill after 90 s = {}", kill_after);
        assert!(sol.rows.windows(2).all(|w| w[1].s <= w[0].s + 1e-12), "S must not increase");
        assert!(sol.rows.windows(2).all(|w| w[1].ph <= w[0].ph + 1e-9), "pH must not rise");
    }
}

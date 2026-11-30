//! Charts drawn with the 2-D primitives of `raster.rs` (anti-aliased lines, real fonts).
//! Used for the static PNG figures and for the panels of the film.

use crate::analysis::Uq;
use crate::model::*;
use crate::raster::*;
use std::path::Path;

#[derive(Clone, Copy)]
pub struct Theme {
    pub bg: [u8; 3],
    pub card: [u8; 3],
    pub ink: [u8; 3],
    pub muted: [u8; 3],
    pub grid: [u8; 3],
    pub mark: [u8; 3],
}

pub const LIGHT: Theme = Theme {
    bg: [255, 255, 255],
    card: [255, 255, 255],
    ink: [20, 24, 36],
    muted: [95, 104, 124],
    grid: [226, 230, 238],
    mark: [214, 64, 64],
};

pub const DARK: Theme = Theme {
    bg: [17, 24, 43],
    card: [25, 34, 58],
    ink: [236, 241, 252],
    muted: [146, 160, 192],
    grid: [48, 62, 94],
    mark: [255, 110, 110],
};

pub struct Series<'a> {
    pub x: &'a [f64],
    pub y: &'a [f64],
    pub color: [u8; 3],
    pub width: f32,
    pub alpha: f32,
    /// Draw only the part with x <= upto.
    pub upto: Option<f64>,
}

pub struct Band<'a> {
    pub x: &'a [f64],
    pub lo: &'a [f64],
    pub hi: &'a [f64],
    pub color: [u8; 3],
    pub alpha: f32,
}

pub struct Chart<'a> {
    pub title: &'a str,
    pub xlabel: &'a str,
    pub ylabel: &'a str,
    pub xlim: (f64, f64),
    /// None = from the data.
    pub ylim: Option<(f64, f64)>,
    pub marks: &'a [f64],
    pub cursor: Option<f64>,
    pub font: f32,
}

fn nice_ticks(lo: f64, hi: f64, n: usize) -> (Vec<f64>, f64) {
    let span = (hi - lo).max(1e-300);
    let raw = span / n as f64;
    let mag = 10f64.powf(raw.log10().floor());
    let norm = raw / mag;
    let step = if norm < 1.5 {
        1.0
    } else if norm < 3.5 {
        2.0
    } else if norm < 7.5 {
        5.0
    } else {
        10.0
    } * mag;
    let mut v = Vec::new();
    let mut x = (lo / step).ceil() * step;
    while x <= hi + 1e-9 * step {
        v.push(x);
        x += step;
    }
    (v, step)
}

fn fmt_tick(v: f64, step: f64) -> String {
    let a = v.abs();
    if a != 0.0 && (a >= 1e4 || a < 1e-2) {
        return format!("{:.1e}", v);
    }
    let d = (-step.log10().floor()).max(0.0) as usize;
    format!("{:.*}", d.min(6), v)
}

/// Draws one chart inside the rectangle (x, y, w, h) of `img`.
#[allow(clippy::too_many_arguments)]
pub fn draw_chart(
    img: &mut Image,
    fonts: &Fonts,
    th: &Theme,
    rect: (f32, f32, f32, f32),
    ch: &Chart,
    bands: &[Band],
    series: &[Series],
    card: bool,
) {
    let (rx, ry, rw, rh) = rect;
    let fs = ch.font;
    if card {
        img.rect(rx, ry, rw, rh, 10.0 * fs / 18.0, th.card, 1.0);
    }
    // data range
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;
    for s in series {
        for &v in s.y {
            if v.is_finite() {
                ymin = ymin.min(v);
                ymax = ymax.max(v);
            }
        }
    }
    for b in bands {
        for (&l, &h) in b.lo.iter().zip(b.hi.iter()) {
            ymin = ymin.min(l);
            ymax = ymax.max(h);
        }
    }
    let (y0, y1) = match ch.ylim {
        Some(l) => l,
        None => {
            if !ymin.is_finite() || !(ymax > ymin) {
                (0.0, 1.0)
            } else {
                let pad = 0.06 * (ymax - ymin);
                (ymin - pad, ymax + pad)
            }
        }
    };
    let (x0, x1) = ch.xlim;
    let left = rx + 74.0 * fs / 18.0;
    let right = rx + rw - 18.0 * fs / 18.0;
    let top = ry + 34.0 * fs / 18.0;
    let bottom = ry + rh - 40.0 * fs / 18.0;
    let px = |x: f64| left + ((x - x0) / (x1 - x0)) as f32 * (right - left);
    let py = |y: f64| bottom - ((y - y0) / (y1 - y0)) as f32 * (bottom - top);
    img.text(fonts, true, ch.title, rx + 14.0 * fs / 18.0, ry + 24.0 * fs / 18.0, fs * 1.05, th.ink, Align::Left);
    // grid and ticks
    let (xt, xs) = nice_ticks(x0, x1, 6);
    let (yt, ys) = nice_ticks(y0, y1, 4);
    for &v in &yt {
        let yy = py(v);
        img.polyline(&[(left, yy), (right, yy)], 1.0, th.grid, 1.0);
        img.text(fonts, false, &fmt_tick(v, ys), left - 8.0, yy + 0.33 * fs, fs * 0.82, th.muted, Align::Right);
    }
    for &v in &xt {
        let xx = px(v);
        img.polyline(&[(xx, top), (xx, bottom)], 1.0, th.grid, 0.6);
        img.text(fonts, false, &fmt_tick(v, xs), xx, bottom + 18.0 * fs / 18.0, fs * 0.82, th.muted, Align::Center);
    }
    img.polyline(&[(left, bottom), (right, bottom)], 1.4, th.muted, 1.0);
    img.polyline(&[(left, top), (left, bottom)], 1.4, th.muted, 1.0);
    img.text(fonts, false, ch.xlabel, 0.5 * (left + right), bottom + 36.0 * fs / 18.0, fs * 0.86, th.muted, Align::Center);
    img.text(fonts, false, ch.ylabel, rx + rw - 14.0, ry + 24.0 * fs / 18.0, fs * 0.82, th.muted, Align::Right);
    // bands (vertical strips)
    for b in bands {
        for i in 0..b.x.len().saturating_sub(1) {
            let xa = px(b.x[i]);
            let xb = px(b.x[i + 1]);
            let ya = py(b.hi[i].clamp(y0, y1));
            let yb = py(b.lo[i].clamp(y0, y1));
            if yb > ya {
                img.rect(xa, ya, (xb - xa).max(1.0) + 0.5, yb - ya, 0.0, b.color, b.alpha);
            }
        }
    }
    // critical times
    for &m in ch.marks {
        if m >= x0 && m <= x1 {
            let xx = px(m);
            img.polyline(&[(xx, top), (xx, bottom)], 1.6, th.mark, 0.55);
        }
    }
    // curves
    for s in series {
        let mut pts: Vec<(f32, f32)> = Vec::with_capacity(s.x.len());
        for (&xv, &yv) in s.x.iter().zip(s.y.iter()) {
            if let Some(u) = s.upto {
                if xv > u {
                    break;
                }
            }
            if yv.is_finite() {
                pts.push((px(xv), py(yv.clamp(y0, y1))));
            }
        }
        img.polyline(&pts, s.width, s.color, s.alpha);
    }
    if let Some(c) = ch.cursor {
        let xx = px(c.clamp(x0, x1));
        img.polyline(&[(xx, top), (xx, bottom)], 1.8, th.ink, 0.8);
    }
}

fn save(img: &Image, path: &Path) -> Res<()> {
    image::save_buffer(path, &img.data, img.w as u32, img.h as u32, image::ColorType::Rgb8)?;
    Ok(())
}

pub const BLUE: [u8; 3] = [30, 110, 220];
pub const PURPLE: [u8; 3] = [140, 40, 190];
pub const GREEN: [u8; 3] = [24, 150, 70];
pub const ORANGE: [u8; 3] = [230, 120, 20];

/// All static figures of a run.
pub fn figures(dir: &Path, sol: &Sol, p: &Params, uq: Option<&Uq>, formula_csv: &[(f64, f64, f64)], conv: &[(f64, f64)], fonts: &Fonts) -> Res<()> {
    let t: Vec<f64> = sol.rows.iter().map(|r| r.t).collect();
    let ph: Vec<f64> = sol.rows.iter().map(|r| r.ph).collect();
    let o: Vec<f64> = sol.rows.iter().map(|r| r.o).collect();
    let lam: Vec<f64> = sol.rows.iter().map(|r| r.lam).collect();
    let lr: Vec<f64> = sol.rows.iter().map(|r| -(r.s.max(1e-300)).log10()).collect();
    let eta_v: Vec<f64> = sol.rows.iter().map(|r| r.eta).collect();
    let marks = [30.0, 60.0, 90.0];
    let (w, h) = (1500usize, 880usize);
    let mk = |title: &str, ylabel: &str| Chart {
        title: title.to_string().leak(),
        xlabel: "t (s)",
        ylabel: ylabel.to_string().leak(),
        xlim: (0.0, T_END),
        ylim: None,
        marks: &marks,
        cursor: None,
        font: 26.0,
    };
    let one = |name: &str, ch: Chart, bands: &[Band], series: &[Series]| -> Res<()> {
        let mut img = Image::new(w, h);
        img.rect(0.0, 0.0, w as f32, h as f32, 0.0, LIGHT.bg, 1.0);
        draw_chart(&mut img, fonts, &LIGHT, (10.0, 10.0, w as f32 - 20.0, h as f32 - 20.0), &ch, bands, series, false);
        save(&img, &dir.join(name))
    };
    // pH
    let mut bands = Vec::new();
    if let Some(u) = uq {
        bands.push(Band { x: &u.grid, lo: &u.ph[0], hi: &u.ph[2], color: BLUE, alpha: 0.18 });
    }
    one("ph.png", mk("pH of the plasma-activated water", "pH"), &bands, &[Series { x: &t, y: &ph, color: BLUE, width: 3.6, alpha: 1.0, upto: None }])?;
    // ONOOH
    let mut bands = Vec::new();
    if let Some(u) = uq {
        bands.push(Band { x: &u.grid, lo: &u.o[0], hi: &u.o[2], color: PURPLE, alpha: 0.18 });
    }
    one("onooh.png", mk("ONOOH (peroxynitrite) concentration, 90 % band from uncertainty", "uM"), &bands, &[Series { x: &t, y: &o, color: PURPLE, width: 3.6, alpha: 1.0, upto: None }])?;
    // kill rate and envelope
    let eta_scaled: Vec<f64> = eta_v.iter().map(|e| e * lam.iter().cloned().fold(0.0, f64::max)).collect();
    one(
        "kill_rate.png",
        mk("E. coli kill rate (30 / 60 / 90 s marked); grey: arc-water coupling envelope (scaled)", "1/s"),
        &[],
        &[
            Series { x: &t, y: &eta_scaled, color: [150, 156, 170], width: 2.0, alpha: 0.8, upto: None },
            Series { x: &t, y: &lam, color: GREEN, width: 3.6, alpha: 1.0, upto: None },
        ],
    )?;
    // log reduction
    let mut bands = Vec::new();
    if let Some(u) = uq {
        bands.push(Band { x: &u.grid, lo: &u.lr[0], hi: &u.lr[2], color: GREEN, alpha: 0.18 });
    }
    one("log_reduction.png", mk("E. coli inactivation (log10 reduction), 90 % band from uncertainty", "log10 (N0/N)"), &bands, &[Series { x: &t, y: &lr, color: GREEN, width: 3.6, alpha: 1.0, upto: None }])?;
    // formula check
    if !formula_csv.is_empty() {
        let ft: Vec<f64> = formula_csv.iter().map(|r| r.0).collect();
        let fo: Vec<f64> = formula_csv.iter().map(|r| r.1).collect();
        let fl: Vec<f64> = formula_csv.iter().map(|r| r.2).collect();
        one(
            "formula_check.png",
            mk("ONOOH: ODE (solid) and closed-form formula, level 1 (orange)", "uM"),
            &[],
            &[
                Series { x: &ft, y: &fo, color: PURPLE, width: 4.0, alpha: 1.0, upto: None },
                Series { x: &ft, y: &fl, color: ORANGE, width: 2.4, alpha: 1.0, upto: None },
            ],
        )?;
    }
    // convergence: log10(error) against log10(rtol)
    if !conv.is_empty() {
        let cx: Vec<f64> = conv.iter().map(|c| c.0).collect();
        let cy: Vec<f64> = conv.iter().map(|c| c.1).collect();
        let ch = Chart {
            title: "Solver convergence: max error of ONOOH (relative to its maximum) against tolerance",
            xlabel: "log10 rtol",
            ylabel: "log10 error",
            xlim: (cx.iter().cloned().fold(f64::INFINITY, f64::min) - 0.3, cx.iter().cloned().fold(f64::NEG_INFINITY, f64::max) + 0.3),
            ylim: None,
            marks: &[],
            cursor: None,
            font: 26.0,
        };
        let mut img = Image::new(w, h);
        img.rect(0.0, 0.0, w as f32, h as f32, 0.0, LIGHT.bg, 1.0);
        draw_chart(&mut img, fonts, &LIGHT, (10.0, 10.0, w as f32 - 20.0, h as f32 - 20.0), &ch, &[], &[Series { x: &cx, y: &cy, color: BLUE, width: 3.6, alpha: 1.0, upto: None }], false);
        save(&img, &dir.join("convergence.png"))?;
    }
    // sensitivity bars
    if let Some(u) = uq {
        let (sw, sh) = (1500usize, 900usize);
        let mut img = Image::new(sw, sh);
        img.rect(0.0, 0.0, sw as f32, sh as f32, 0.0, LIGHT.bg, 1.0);
        img.text(fonts, true, "Sensitivity: correlation of each input with each output (Monte Carlo)", 30.0, 52.0, 30.0, LIGHT.ink, Align::Left);
        let cols = [BLUE, ORANGE, PURPLE, GREEN, [120, 120, 130]];
        let (gx, gy, gw, gh) = (260.0f32, 110.0f32, 1180.0f32, 700.0f32);
        let zero = gy + 0.5 * gh;
        img.polyline(&[(gx, zero), (gx + gw, zero)], 1.5, LIGHT.muted, 1.0);
        let group = gw / 5.0;
        for oi in 0..5 {
            let gx0 = gx + group * oi as f32;
            img.text(fonts, true, crate::analysis::OUT_NAMES[oi], gx0 + 0.5 * group, gy + gh + 40.0, 26.0, LIGHT.ink, Align::Center);
            for k in 0..5 {
                let v = u.sens[oi][k] as f32;
                let bx = gx0 + 14.0 + k as f32 * (group - 28.0) / 5.0;
                let bw = (group - 28.0) / 5.0 - 6.0;
                let hh = v.abs() * 0.5 * gh * 0.95;
                let yy = if v >= 0.0 { zero - hh } else { zero };
                img.rect(bx, yy, bw, hh.max(1.0), 2.0, cols[k], 1.0);
            }
        }
        for k in 0..5 {
            let lx = 30.0;
            let ly = 130.0 + k as f32 * 40.0;
            img.rect(lx, ly - 18.0, 22.0, 22.0, 3.0, cols[k], 1.0);
            img.text(fonts, false, crate::analysis::PARAM_NAMES[k], lx + 34.0, ly, 24.0, LIGHT.ink, Align::Left);
        }
        img.text(fonts, false, "+1 / -1", gx - 14.0, gy + 6.0, 22.0, LIGHT.muted, Align::Right);
        save(&img, &dir.join("sensitivity.png"))?;
    }
    Ok(())
}

//! 3-D film of the simulation: a 100 mL vessel under a gliding arc (2 cm above the water), a cloud of ONOOH
//! near the surface and a sample of E. coli cells that die according to the simulated survival S(t),
//! next to live charts. Rendering uses the software rasteriser of `raster.rs`.
//!
//! Every frame is a pure function of the frame number, so frames are rendered in parallel and written in order.

use crate::analysis::Critical;
use crate::model::*;
use crate::plots::*;
use crate::raster::*;
use crate::rng::Rng;
use std::f32::consts::PI;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

const R_CM: f32 = 2.5; // vessel radius (cm)
const H_CM: f32 = 5.093; // water depth for 100 mL in a 2.5 cm radius cylinder: 100 / (pi 2.5^2)
const GAP_CM: f32 = 2.0; // electrode tips to the water surface

struct Bact {
    dir: [f32; 3],
    t_death: f64,
}

pub struct Ctx<'a> {
    sol: &'a Sol,
    p: &'a Params,
    crit: &'a Critical,
    fonts: &'a Fonts,
    pub fps: f64,
    pub speed: f64,
    pub n_frames: usize,
    bact: Vec<Bact>,
    pos: Vec<Vec<[f32; 3]>>, // [frame][bacterium]
    cloud: Vec<[f32; 4]>,    // x, y, z, phase of the ONOOH particles
    t: Vec<f64>,
    ph: Vec<f64>,
    o: Vec<f64>,
    lam: Vec<f64>,
    lr: Vec<f64>,
}

fn rgb(c: [u8; 3]) -> Rgb {
    lin(c[0], c[1], c[2])
}

fn mixc(a: Rgb, b: Rgb, t: f32) -> Rgb {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

fn hash01(a: u64, b: u64) -> f32 {
    let mut x = a.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ b.wrapping_mul(0xC2B2_AE3D_27D4_EB4F);
    x ^= x >> 29;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 32;
    (x >> 40) as f32 / 16_777_216.0
}

pub fn frame_count(fps: f64, speed: f64) -> usize {
    ((T_END / speed) * fps).floor() as usize + 1
}

pub fn build_ctx<'a>(sol: &'a Sol, p: &'a Params, crit: &'a Critical, fonts: &'a Fonts, fps: f64, speed: f64, nb: usize) -> Ctx<'a> {
    let n_frames = frame_count(fps, speed);
    let mut rng = Rng::new(20260);
    // cells: random start positions, a uniform number each that fixes when the cell dies (inverse of S(t))
    let mut bact = Vec::with_capacity(nb);
    let mut cur: Vec<[f32; 3]> = Vec::with_capacity(nb);
    for _ in 0..nb {
        let r = R_CM * 0.9 * (rng.uniform() as f32).sqrt();
        let th = 2.0 * PI * rng.uniform() as f32;
        let z = -0.15 - (H_CM - 0.3) * rng.uniform() as f32;
        cur.push([r * th.cos(), r * th.sin(), z]);
        let a = 2.0 * PI * rng.uniform() as f32;
        let c = 2.0 * rng.uniform() as f32 - 1.0;
        let s = (1.0 - c * c).sqrt();
        let u = rng.uniform();
        let t_death = sol.rows.iter().find(|r| r.s <= u).map(|r| r.t).unwrap_or(f64::INFINITY);
        bact.push(Bact { dir: [s * a.cos(), s * a.sin(), c], t_death });
    }
    // positions in every frame (the motion is drawn at video time, independent of the playback speed)
    let dt = (1.0 / fps) as f32;
    let mut pos = Vec::with_capacity(n_frames);
    for k in 0..n_frames {
        let t = k as f64 * speed / fps;
        pos.push(cur.clone());
        for (i, b) in bact.iter().enumerate() {
            let q = &mut cur[i];
            if t >= b.t_death {
                q[2] = (q[2] - 0.05 * dt).max(-H_CM + 0.08); // dead cells sink slowly
                continue;
            }
            let r = (q[0] * q[0] + q[1] * q[1]).sqrt().max(1e-4);
            let (dr, dz) = (r - 1.5, q[2] + 1.6);
            let w = (-(dr * dr + dz * dz) / 1.8).exp();
            let (ur, uz) = (-0.5 * dz * w, 0.5 * dr * w);
            let s = 0.35 * dt.sqrt();
            q[0] += ur * q[0] / r * dt + s * rng.normal() as f32;
            q[1] += ur * q[1] / r * dt + s * rng.normal() as f32;
            q[2] += uz * dt + s * rng.normal() as f32;
            let r2 = (q[0] * q[0] + q[1] * q[1]).sqrt();
            if r2 > R_CM - 0.08 {
                let f = (R_CM - 0.08) / r2;
                q[0] *= f;
                q[1] *= f;
            }
            if q[2] > -0.08 {
                q[2] = -0.16 - q[2];
            }
            if q[2] < -H_CM + 0.08 {
                q[2] = -2.0 * H_CM + 0.16 - q[2];
            }
            q[2] = q[2].clamp(-H_CM + 0.08, -0.08);
        }
    }
    // ONOOH cloud: exponential depth profile below the surface (it is made at the surface and lives ~1 s)
    let mut cloud = Vec::with_capacity(1000);
    for _ in 0..1000 {
        let r = R_CM * 0.96 * (rng.uniform() as f32).sqrt();
        let th = 2.0 * PI * rng.uniform() as f32;
        let d = (-(1.0 - rng.uniform() as f32).ln() * 0.9).min(H_CM - 0.2);
        cloud.push([r * th.cos(), r * th.sin(), -0.05 - d, 2.0 * PI * rng.uniform() as f32]);
    }
    let dec = |f: &dyn Fn(&Row) -> f64| -> Vec<f64> { sol.rows.iter().step_by(2).map(|r| f(r)).collect() };
    Ctx {
        sol,
        p,
        crit,
        fonts,
        fps,
        speed,
        n_frames,
        bact,
        pos,
        cloud,
        t: dec(&|r| r.t),
        ph: dec(&|r| r.ph),
        o: dec(&|r| r.o),
        lam: dec(&|r| r.lam),
        lr: dec(&|r| -(r.s.max(1e-300)).log10()),
    }
}

fn ring(sc: &mut Scene, cam: &Camera, z: f32, rad: f32, segs: usize, width: f32, col: Rgb, alpha: f32) {
    for i in 0..segs {
        let (a0, a1) = (2.0 * PI * i as f32 / segs as f32, 2.0 * PI * (i + 1) as f32 / segs as f32);
        sc.line(cam, [rad * a0.cos(), rad * a0.sin(), z], [rad * a1.cos(), rad * a1.sin(), z], width, col, alpha);
    }
}

/// Renders frame k (w x h pixels; the 3-D scene is drawn at `ss` times the resolution).
pub fn render_frame(c: &Ctx, k: usize, w: usize, h: usize, ss: usize) -> Image {
    let s = w as f32 / 1920.0;
    let vw = (1130.0 * s).round() as usize;
    let t = k as f64 * c.speed / c.fps;
    let tv = k as f32 / c.fps as f32; // video time (drives the arc and the camera)
    let row = c.sol.at(t.min(T_END));
    let omax = c.crit.omax.max(1e-30);
    let cover = ((row.o / omax) as f32).clamp(0.0, 1.0);
    let active = row.lam > 0.05 * c.crit.lmax;

    let mut img = Image::new(w, h);
    // ---------------------------------------------------------------- 3-D scene
    let (sw, sh) = (vw * ss, h * ss);
    let mut sc = Scene::new(sw, sh);
    let az = 28.0 + 16.0 * (2.0 * PI * tv / 45.0).sin();
    let cam = Camera::orbit([0.0, 0.0, 0.1], az, 19.0, 60.0, sh as f32 / 13.6, (sw as f32 * 0.5, sh as f32 * 0.56));
    let px = (ss as f32) * s; // pixel factor for line widths

    // cells (opaque, drawn first so that the depth test hides the wire-frame behind them)
    let alive_c = rgb([70, 215, 120]);
    let dead_c = rgb([215, 62, 56]);
    let flash_c = rgb([255, 238, 150]);
    for (i, b) in c.bact.iter().enumerate() {
        let p = c.pos[k][i];
        let since = t - b.t_death;
        let (col, em) = if since < 0.0 {
            (alive_c, 0.18)
        } else if since < 0.6 {
            (mixc(flash_c, dead_c, (since / 0.6) as f32), 0.9)
        } else {
            (dead_c, 0.0)
        };
        let d = b.dir.map(|x| x * 0.05);
        sc.sphere(&cam, [p[0] + d[0], p[1] + d[1], p[2] + d[2]], 0.034, col, 1.0, em);
        sc.sphere(&cam, [p[0] - d[0], p[1] - d[1], p[2] - d[2]], 0.034, col, 1.0, em);
    }

    // vessel
    let glass = rgb([150, 190, 235]);
    ring(&mut sc, &cam, 0.0, R_CM, 72, 2.6 * px, rgb([205, 228, 255]), 0.9);
    ring(&mut sc, &cam, -H_CM, R_CM, 72, 2.0 * px, glass, 0.55);
    ring(&mut sc, &cam, -H_CM * 0.5, R_CM, 48, 1.2 * px, glass, 0.18);
    for i in 0..16 {
        let a = 2.0 * PI * i as f32 / 16.0;
        sc.line(&cam, [R_CM * a.cos(), R_CM * a.sin(), 0.0], [R_CM * a.cos(), R_CM * a.sin(), -H_CM], 1.4 * px, glass, 0.22);
    }
    // water surface, tinted by the ONOOH level
    let water = mixc(rgb([70, 150, 235]), rgb([200, 95, 255]), cover);
    for i in 1..=8 {
        ring(&mut sc, &cam, 0.0, R_CM * i as f32 / 8.0, 48, 1.3 * px, water, 0.38);
    }
    for i in 0..8 {
        let a = PI * i as f32 / 8.0;
        sc.line(&cam, [R_CM * a.cos(), R_CM * a.sin(), 0.0], [-R_CM * a.cos(), -R_CM * a.sin(), 0.0], 1.0 * px, water, 0.25);
    }

    // electrodes and nozzle
    let (z_top, z_tip) = (5.3f32, GAP_CM);
    let metal = rgb([190, 170, 150]);
    for sgn in [-1.0f32, 1.0] {
        sc.line(&cam, [sgn * 0.18, 0.0, z_top], [sgn * 1.15, 0.0, z_tip], 7.0 * px, metal, 1.0);
        sc.sphere(&cam, [sgn * 1.15, 0.0, z_tip], 0.07, metal, 1.0, 0.0);
    }
    ring(&mut sc, &cam, z_top + 0.25, 0.55, 28, 3.0 * px, rgb([120, 128, 150]), 0.9);
    sc.line(&cam, [-0.55, 0.0, z_top + 0.25], [-0.18, 0.0, z_top], 3.0 * px, rgb([120, 128, 150]), 0.9);
    sc.line(&cam, [0.55, 0.0, z_top + 0.25], [0.18, 0.0, z_top], 3.0 * px, rgb([120, 128, 150]), 0.9);

    // gliding arc: starts at the narrowest gap, is blown towards the water, lengthens and goes out
    let cyc = (tv * 1.7).fract();
    let z_arc = z_top - 0.1 - cyc * (z_top - 0.1 - (z_tip + 0.08));
    let half = 0.18 + (1.15 - 0.18) * ((z_top - z_arc) / (z_top - z_tip)).clamp(0.0, 1.0);
    let fade = if cyc > 0.92 { ((1.0 - cyc) / 0.08).max(0.0) } else { 1.0 };
    let arc_c = rgb([200, 150, 255]);
    let core_c = rgb([245, 235, 255]);
    let m = 22usize;
    let frame_id = (tv * 24.0) as u64; // the filament flickers at 24 Hz
    let mut prev: Option<[f32; 3]> = None;
    for i in 0..=m {
        let f = i as f32 / m as f32;
        let env = (PI * f).sin();
        let p = [
            -half + 2.0 * half * f,
            0.14 * env * (hash01(frame_id, i as u64) - 0.5),
            z_arc + 0.16 * env * (hash01(frame_id, 100 + i as u64) - 0.5),
        ];
        if let Some(q) = prev {
            sc.line(&cam, q, p, 15.0 * px, arc_c, 0.22 * fade);
            sc.line(&cam, q, p, 6.0 * px, arc_c, 0.95 * fade);
            sc.line(&cam, q, p, 2.4 * px, core_c, fade);
        }
        if i % 3 == 0 {
            sc.glow(&cam, p, 0.42, arc_c, 0.16 * fade);
        }
        prev = Some(p);
    }

    // ONOOH cloud (translucent, far to near)
    let n_show = (cover * c.cloud.len() as f32) as usize;
    let mut order: Vec<(f32, usize)> = (0..n_show)
        .map(|j| {
            let q = c.cloud[j];
            (cam.project([q[0], q[1], q[2]]).2, j)
        })
        .collect();
    order.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal));
    let oo = rgb([205, 105, 255]);
    for (_, j) in order {
        let q = c.cloud[j];
        let wob = 0.05 * (6.0 * tv + q[3]).sin();
        sc.sphere(&cam, [q[0] + wob, q[1] - wob, q[2] + 0.5 * wob], 0.036, oo, 0.7, 0.85);
    }
    // coupling glow on the water surface: strong while the arc couples to the liquid
    let e = eta(t, c.p) as f32;
    if e > 0.0 {
        sc.glow(&cam, [0.0, 0.0, 0.02], 1.9, mixc(arc_c, oo, 0.5), 0.10 + 0.34 * e * fade.max(0.35));
    }
    sc.resolve(ss, &mut img, 0);

    // ---------------------------------------------------------------- overlay on the 3-D view
    let f = c.fonts;
    let ink = DARK.ink;
    let muted = DARK.muted;
    img.text(f, true, "Plasma-activated water", 40.0 * s, 70.0 * s, 44.0 * s, ink, Align::Left);
    img.text(f, false, "Gliding arc in air  ·  100 mL distilled water  ·  nozzle 2 cm above the surface  ·  E. coli", 40.0 * s, 104.0 * s, 21.0 * s, muted, Align::Left);
    let (badge, bcol) = if active { ("BACTERICIDAL WATER: ONOOH ABOVE THRESHOLD", [60, 200, 110]) } else { ("NO KILLING: ONOOH BELOW THRESHOLD", [140, 150, 175]) };
    let bw = 560.0 * s;
    img.rect(40.0 * s, 128.0 * s, bw, 40.0 * s, 20.0 * s, bcol, 0.22);
    img.dot(66.0 * s, 148.0 * s, 8.0 * s, bcol);
    img.text(f, true, badge, 86.0 * s, 155.0 * s, 20.0 * s, if active { [150, 245, 185] } else { [200, 208, 225] }, Align::Left);
    // labels attached to the 3-D scene
    let lab = |img: &mut Image, p: [f32; 3], txt: &str, dx: f32, dy: f32, col: [u8; 3]| {
        let (x, y, _) = cam.project(p);
        let (x, y) = (x / ss as f32, y / ss as f32);
        img.polyline(&[(x, y), (x + dx * s, y + dy * s)], 1.6 * s, col, 0.7);
        img.text(f, false, txt, x + dx * s + 6.0 * s, y + dy * s + 7.0 * s, 20.0 * s, col, Align::Left);
    };
    lab(&mut img, [1.15, 0.0, z_tip], "electrode tip (gap 2 cm)", 70.0, -30.0, [205, 214, 235]);
    lab(&mut img, [-half, 0.0, z_arc], "gliding arc", -90.0, -50.0, [215, 175, 255]);
    lab(&mut img, [R_CM, 0.0, -H_CM * 0.45], "100 mL water", 60.0, 20.0, [160, 205, 250]);
    // progress bar with the critical times
    let (bx, by, bw2) = (40.0 * s, h as f32 - 70.0 * s, vw as f32 - 80.0 * s);
    img.rect(bx, by, bw2, 10.0 * s, 5.0 * s, DARK.grid, 1.0);
    img.rect(bx, by, (bw2 * (t / T_END) as f32).max(1.0), 10.0 * s, 5.0 * s, if active { [60, 200, 110] } else { [90, 140, 230] }, 1.0);
    for tm in [30.0f32, 60.0, 90.0] {
        let x = bx + bw2 * tm / T_END as f32;
        img.polyline(&[(x, by - 8.0 * s), (x, by + 18.0 * s)], 2.0 * s, DARK.mark, 0.9);
        img.text(f, false, &format!("{} s", tm as i32), x, by + 42.0 * s, 19.0 * s, muted, Align::Center);
    }
    // numbers
    let ytxt = h as f32 - 100.0 * s;
    img.text(f, true, &format!("t = {:5.1} s", t), 40.0 * s, ytxt, 54.0 * s, ink, Align::Left);
    let lrv = -(row.s.max(1e-300)).log10();
    img.text(f, false, &format!("pH {:.2}", row.ph), 470.0 * s, ytxt - 30.0 * s, 28.0 * s, [120, 180, 255], Align::Left);
    img.text(f, false, &format!("ONOOH {:.1e} µM", row.o), 470.0 * s, ytxt + 4.0 * s, 28.0 * s, [215, 140, 255], Align::Left);
    img.text(f, false, &format!("kill {:.1} log", lrv), 800.0 * s, ytxt - 30.0 * s, 28.0 * s, [110, 225, 150], Align::Left);
    let dead = c.bact.iter().filter(|b| b.t_death <= t).count();
    img.text(f, false, &format!("sample: {} / {} cells dead", dead, c.bact.len()), 800.0 * s, ytxt + 4.0 * s, 24.0 * s, muted, Align::Left);

    // ---------------------------------------------------------------- right panel with live charts
    let x0 = vw as f32;
    img.rect(x0, 0.0, w as f32 - x0, h as f32, 0.0, DARK.bg, 1.0);
    let pw = w as f32 - x0 - 24.0 * s;
    let ph_each = (h as f32 - 24.0 * s) / 4.0 - 10.0 * s;
    let marks = [30.0, 60.0, 90.0];
    let fsz = 21.0 * s;
    let pmin = c.ph.iter().cloned().fold(f64::INFINITY, f64::min);
    let pmax = c.ph.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let lrmax = c.lr.iter().cloned().fold(0.0, f64::max);
    let specs: [(&str, &str, &Vec<f64>, [u8; 3], (f64, f64)); 4] = [
        ("pH", "", &c.ph, BLUE_D, (pmin - 0.1, pmax + 0.1)),
        ("ONOOH", "µM", &c.o, PURPLE_D, (0.0, omax * 1.12)),
        ("E. coli kill rate", "1/s", &c.lam, GREEN_D, (0.0, c.crit.lmax.max(1e-30) * 1.15)),
        ("Inactivation", "log10 reduction", &c.lr, ORANGE_D, (0.0, (lrmax * 1.08).max(1e-3))),
    ];
    for (i, (title, unit, ys, col, lim)) in specs.iter().enumerate() {
        let ch = Chart { title, xlabel: if i == 3 { "t (s)" } else { "" }, ylabel: unit, xlim: (0.0, T_END), ylim: Some(*lim), marks: &marks, cursor: Some(t), font: fsz };
        let rect = (x0 + 12.0 * s, 12.0 * s + i as f32 * (ph_each + 10.0 * s), pw, ph_each);
        let series = [
            Series { x: &c.t, y: ys, color: *col, width: 2.0 * s, alpha: 0.28, upto: None },
            Series { x: &c.t, y: ys, color: *col, width: 4.0 * s, alpha: 1.0, upto: Some(t) },
        ];
        draw_chart(&mut img, f, &DARK, rect, &ch, &[], &series, true);
    }
    img
}

const BLUE_D: [u8; 3] = [90, 160, 255];
const PURPLE_D: [u8; 3] = [200, 120, 255];
const GREEN_D: [u8; 3] = [90, 225, 140];
const ORANGE_D: [u8; 3] = [255, 170, 80];

// ------------------------------------------------------------------ output
fn render_batches<F: FnMut(usize, &Image) -> Res<()>>(c: &Ctx, n: usize, w: usize, h: usize, ss: usize, mut sink: F) -> Res<()> {
    let nt = std::thread::available_parallelism().map(|x| x.get()).unwrap_or(2).clamp(1, 6);
    let mut k0 = 0usize;
    while k0 < n {
        let k1 = (k0 + nt).min(n);
        let mut slots: Vec<Option<Image>> = (k0..k1).map(|_| None).collect();
        std::thread::scope(|scope| {
            for (j, slot) in slots.iter_mut().enumerate() {
                let kk = k0 + j;
                scope.spawn(move || {
                    *slot = Some(render_frame(c, kk, w, h, ss));
                });
            }
        });
        for (j, im) in slots.into_iter().enumerate() {
            if let Some(im) = im {
                sink(k0 + j, &im)?;
            }
        }
        if (k0 / nt) % 10 == 0 {
            eprintln!("  frame {}/{}", k1, n);
        }
        k0 = k1;
    }
    Ok(())
}

pub fn write_stills(c: &Ctx, dir: &Path, w: usize, h: usize, times: &[f64]) -> Res<()> {
    for &t in times {
        let k = ((t * c.fps / c.speed).round() as usize).min(c.n_frames - 1);
        let im = render_frame(c, k, w, h, 2);
        image::save_buffer(dir.join(format!("still_{:03}s.png", t as i32)), &im.data, im.w as u32, im.h as u32, image::ColorType::Rgb8)?;
    }
    Ok(())
}

pub fn write_gif(c: &Ctx, path: &Path, w: usize, h: usize) -> Res<()> {
    let mut file = std::fs::File::create(path)?;
    let mut enc = gif::Encoder::new(&mut file, w as u16, h as u16, &[])?;
    enc.set_repeat(gif::Repeat::Infinite)?;
    let delay = (100.0 / c.fps).round().max(1.0) as u16;
    render_batches(c, c.n_frames, w, h, 2, |_, im| {
        let mut fr = gif::Frame::from_rgb_speed(w as u16, h as u16, &im.data, 10);
        fr.delay = delay;
        enc.write_frame(&fr)?;
        Ok(())
    })
}

pub fn write_mp4(c: &Ctx, path: &Path, w: usize, h: usize) -> Res<()> {
    let size = format!("{}x{}", w, h);
    let rate = format!("{}", c.fps);
    let mut child = Command::new("ffmpeg")
        .args(["-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", size.as_str(), "-r", rate.as_str(), "-i", "-"])
        .args(["-c:v", "libx264", "-preset", "slow", "-crf", "16", "-pix_fmt", "yuv420p", "-movflags", "+faststart"])
        .arg(path)
        .stdin(Stdio::piped())
        .spawn()
        .map_err(|e| format!("cannot start ffmpeg ({}); install it or use --no-mp4", e))?;
    {
        let stdin = child.stdin.as_mut().ok_or("ffmpeg stdin not available")?;
        render_batches(c, c.n_frames, w, h, 2, |_, im| {
            stdin.write_all(&im.data)?;
            Ok(())
        })?;
    }
    drop(child.stdin.take());
    let status = child.wait()?;
    if !status.success() {
        return Err("ffmpeg failed".into());
    }
    Ok(())
}

//! plasma_sim 0.2: mechanistic simulation of plasma-activated water made by a gliding arc in air.
//! Chemistry (pH, nitrite, H2O2, peroxynitrite), E. coli inactivation, calibration to the observed 30/60/90 s
//! behaviour, closed-form formula, convergence study, Monte Carlo uncertainty, figures and a 3-D film.

mod analysis;
mod film;
mod model;
mod plots;
mod raster;
mod rng;

use analysis::*;
use model::*;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

struct Args {
    params: Option<PathBuf>,
    out: PathBuf,
    video: bool,
    gif: bool,
    mp4: bool,
    speed: f64,
    gif_speed: f64,
    fps: f64,
    uq: usize,
    cells: usize,
    seed: u64,
}

fn parse_args() -> Res<Args> {
    let mut a = Args { params: None, out: PathBuf::from("results"), video: true, gif: true, mp4: true, speed: 2.0, gif_speed: 6.0, fps: 30.0, uq: 200, cells: 1100, seed: 1 };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    let need = |i: usize| -> Res<String> { v.get(i + 1).cloned().ok_or_else(|| format!("{} needs a value", v[i]).into()) };
    while i < v.len() {
        match v[i].as_str() {
            "--params" => {
                a.params = Some(PathBuf::from(need(i)?));
                i += 1;
            }
            "--out" => {
                a.out = PathBuf::from(need(i)?);
                i += 1;
            }
            "--speed" => {
                a.speed = need(i)?.parse()?;
                i += 1;
            }
            "--gif-speed" => {
                a.gif_speed = need(i)?.parse()?;
                i += 1;
            }
            "--fps" => {
                a.fps = need(i)?.parse()?;
                i += 1;
            }
            "--uq" => {
                a.uq = need(i)?.parse()?;
                i += 1;
            }
            "--cells" => {
                a.cells = need(i)?.parse()?;
                i += 1;
            }
            "--seed" => {
                a.seed = need(i)?.parse()?;
                i += 1;
            }
            "--no-uq" => a.uq = 0,
            "--no-video" => a.video = false,
            "--no-gif" => a.gif = false,
            "--no-mp4" => a.mp4 = false,
            "-h" | "--help" => {
                println!("plasma_sim [--params FILE] [--out DIR] [--no-video] [--no-gif] [--no-mp4] [--speed X] [--gif-speed X] [--fps N] [--uq N | --no-uq] [--cells N] [--seed N]");
                std::process::exit(0);
            }
            other => return Err(format!("unknown option '{}' (try --help)", other).into()),
        }
        i += 1;
    }
    if !(a.speed > 0.0 && a.gif_speed > 0.0 && a.fps >= 1.0) {
        return Err("speed, gif-speed and fps must be positive".into());
    }
    Ok(a)
}

fn write_result_csv(path: &Path, sol: &Sol) -> Res<()> {
    let mut s = String::from("t_s,pH,H_uM,nitrite_total_uM,H2O2_uM,ONOOH_uM,nitrate_uM,radical_N_uM,gas_N_uM,survival,log10_reduction,kill_rate_per_s,coupling_envelope\n");
    for r in &sol.rows {
        let _ = writeln!(
            s,
            "{:.3},{:.6},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6},{:.6e},{:.6}",
            r.t, r.ph, r.h, r.n, r.p, r.o, r.a, r.r, r.g, r.s, -(r.s.max(1e-300)).log10(), r.lam, r.eta
        );
    }
    fs::write(path, s)?;
    Ok(())
}

fn main() -> Res<()> {
    let a = parse_args()?;
    fs::create_dir_all(&a.out)?;
    let p0 = match &a.params {
        Some(f) => Params::parse(&fs::read_to_string(f)?)?,
        None => match fs::read_to_string("params.txt") {
            Ok(t) => Params::parse(&t)?,
            Err(_) => Params::default(),
        },
    };
    let p = if p0.calibrate > 0.5 { calibrate(&p0)? } else { p0.clone() };
    fs::write(a.out.join("calibrated_params.txt"), p.to_text())?;

    println!("integrating (Rosenbrock23, rtol {:e}) ...", RTOL);
    let sol = simulate(&p, RTOL, ATOL);
    let c = critical(&sol);
    write_result_csv(&a.out.join("result.csv"), &sol)?;
    let ledger = ledger_residual(&sol, &p);

    let fc = formula_check(&sol, &p, &c);
    fs::write(a.out.join("formula.txt"), &fc.text)?;
    fs::write(a.out.join("formula_check.csv"), &fc.csv)?;

    let conv_csv = convergence(&p);
    fs::write(a.out.join("convergence.csv"), &conv_csv)?;
    let conv: Vec<(f64, f64)> = conv_csv
        .lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let x: f64 = f.first()?.parse().ok()?;
            let y: f64 = f.get(3)?.parse().ok()?;
            Some((x.log10(), y.max(1e-17).log10()))
        })
        .collect();

    let uq = if a.uq >= 2 {
        println!("Monte Carlo uncertainty ({} runs) ...", a.uq);
        let u = uncertainty(&p, a.uq, a.seed);
        let mut s = String::from("t_s,ONOOH_q05,ONOOH_q50,ONOOH_q95,pH_q05,pH_q50,pH_q95,logred_q05,logred_q50,logred_q95\n");
        for i in 0..u.grid.len() {
            let _ = writeln!(s, "{:.2},{:.5e},{:.5e},{:.5e},{:.4},{:.4},{:.4},{:.4},{:.4},{:.4}", u.grid[i], u.o[0][i], u.o[1][i], u.o[2][i], u.ph[0][i], u.ph[1][i], u.ph[2][i], u.lr[0][i], u.lr[1][i], u.lr[2][i]);
        }
        fs::write(a.out.join("uncertainty_bands.csv"), s)?;
        fs::write(a.out.join("uncertainty_summary.txt"), &u.summary)?;
        Some(u)
    } else {
        None
    };

    let fonts = raster::Fonts::load();
    let fcsv: Vec<(f64, f64, f64)> = sol.rows.iter().zip(fc.o_rows.iter()).step_by(2).map(|(r, f)| (r.t, r.o, *f)).collect();
    plots::figures(&a.out, &sol, &p, uq.as_ref(), &fcsv, &conv, &fonts)?;

    // ------------------------------------------------------------ summary
    let mut s = String::new();
    let _ = writeln!(s, "plasma_sim 0.2 - gliding-arc plasma-activated water, air, 100 mL, 2 cm gap, E. coli");
    let _ = writeln!(s, "\nCALIBRATED PARAMETERS (calibrated_params.txt)");
    let _ = writeln!(s, "  delivery factor kappa = {:.3} x literature fluxes (q_a, q_n, q_p = {QA0}, {QN0}, {QP0} uM/s)", p.kappa);
    let _ = writeln!(s, "  coupling envelope eta ~ u^{:.2} (1-u)^{:.2} (t/{})^-m on [{}, {:.3}] s, m = {:.5} (m solved so that ONOOH peaks at {} s, window end solved so that the kill ends at {} s)", p.env_a, p.env_b, p.t_peak, p.t_on, p.t_off, p.env_m, p.t_peak, p.t_stop);
    let _ = writeln!(s, "  kill law: lambda = {:.4e} * O^{} / (O^{} + {:.4e}^{})", p.k_kill, p.n_hill, p.n_hill, p.kc, p.n_hill);
    let _ = writeln!(s, "\nRESULTS");
    let _ = writeln!(s, "  ONOOH maximum {:.4e} uM at {:.2} s; kill-rate maximum at {:.2} s", c.omax, c.peak_o, c.peak_lam);
    let _ = writeln!(s, "  kill window: 1 % of max rate {:.2} .. {:.2} s,  5 %: {:.2} .. {:.2} s,  50 %: {:.2} .. {:.2} s", c.onset1, c.end1, c.onset5, c.end5, c.onset50, c.end50);
    for t in [0.0, 30.0, 60.0, 90.0, 120.0] {
        let r = sol.at(t);
        let _ = writeln!(s, "  t = {:5.1} s   pH {:.3}   ONOOH {:.4e} uM   kill rate {:.4e} /s   reduction {:.3} log10", t, r.ph, r.o, r.lam, -(r.s.max(1e-300)).log10());
    }
    let _ = writeln!(s, "\nCHECKS");
    let _ = writeln!(s, "  nitrogen ledger N+O+A+R+G = kappa (q_n+q_a) t: relative residual {:.2e}", ledger);
    let _ = writeln!(s, "  solver: {} accepted, {} rejected steps (rtol {:e}); see convergence.csv / convergence.png", sol.steps, sol.rejected, RTOL);
    let _ = writeln!(s, "\n{}", fc.text);
    if let Some(u) = &uq {
        let _ = writeln!(s, "{}", u.summary);
    }
    let _ = writeln!(s, "SCOPE AND LIMITS");
    let _ = writeln!(s, "  - With a constant plasma source ONOOH only rises (see the unit test constant_source_cannot_collapse): the collapse at 90 s and");
    let _ = writeln!(s, "    the maximum at 60 s do not come out of this chemistry. They enter as the arc-water coupling envelope eta(t).");
    let _ = writeln!(s, "  - kappa, the kill-law parameters and the envelope shape are calibrated, not measured. Rate constants come from Lukes et al. 2014,");
    let _ = writeln!(s, "    Kim et al. 2013 and Park & Lee 1988; the papers of J. Taghinejad were not available and have not been used.");
    let _ = writeln!(s, "  - ONOO- is neglected in the charge balance (it is below 1 uM); radical-channel chemistry is not resolved.");
    fs::write(a.out.join("summary.txt"), &s)?;
    println!("{}", s);

    // ------------------------------------------------------------ film
    if a.video {
        if a.mp4 {
            println!("rendering MP4 1920x1080 ...");
            let ctx = film::build_ctx(&sol, &p, &c, &fonts, a.fps, a.speed, a.cells);
            film::write_stills(&ctx, &a.out, 1920, 1080, &[10.0, 30.0, 60.0, 90.0, 110.0])?;
            film::write_mp4(&ctx, &a.out.join("simulation.mp4"), 1920, 1080)?;
        }
        if a.gif {
            println!("rendering GIF 960x540 ...");
            let ctx = film::build_ctx(&sol, &p, &c, &fonts, 12.0, a.gif_speed, a.cells.min(700));
            if !a.mp4 {
                film::write_stills(&ctx, &a.out, 960, 540, &[30.0, 60.0, 90.0])?;
            }
            film::write_gif(&ctx, &a.out.join("simulation.gif"), 960, 540)?;
        }
    }
    println!("done: {}", a.out.display());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn calibrated() -> Params {
        calibrate(&Params::default()).expect("calibration")
    }

    #[test]
    fn electroneutrality_is_solved_exactly() {
        for &(a, n) in &[(0.0, 0.0), (5.0, 3.0), (300.0, 500.0), (1e4, 2e3), (0.0, 1e4)] {
            let h = h_of(a, n);
            let res = (h - a - n * KA_N / (KA_N + h) - CK / h).abs() / h;
            assert!(res < 1e-9, "residual {} at a={} n={}", res, a, n);
        }
        assert!((ph_of(h_of(0.0, 0.0)) - 5.6).abs() < 1e-9);
    }

    #[test]
    fn parameter_file_is_strict() {
        assert!(Params::parse("kappa = 12.5 # comment\n\nk1 = 1e-9\n").is_ok());
        assert!(Params::parse("kapa = 1").is_err());
        assert!(Params::parse("kappa = abc").is_err());
        assert!(Params::parse("kappa 3").is_err());
    }

    #[test]
    fn calibration_reproduces_30_60_90() {
        let p = calibrated();
        let sol = simulate(&p, RTOL, ATOL);
        let c = critical(&sol);
        assert!((c.peak_o - 60.0).abs() < 0.02, "ONOOH peak at {}", c.peak_o);
        assert!((c.peak_lam - 60.0).abs() < 0.1, "kill-rate peak at {}", c.peak_lam);
        assert!(c.onset1 >= 30.0 && c.onset1 < 30.3, "kill starts at {}", c.onset1);
        assert!((c.end1 - 90.0).abs() < 0.15, "kill ends at {}", c.end1);
        assert!((c.logred - p.target_logred).abs() < 0.01, "reduction {}", c.logred);
        // a real maximum, not a plateau
        assert!(sol.at(45.0).lam < 0.96 * c.lmax && sol.at(75.0).lam < 0.96 * c.lmax);
        // no killing before the window; practically none after it
        assert!(sol.at(29.9).lam == 0.0 && (sol.at(29.9).s - 1.0).abs() < 1e-12);
        assert!(sol.at(95.0).lam < 1e-3 * c.lmax && sol.at(100.0).lam < 1e-4 * c.lmax);
    }

    #[test]
    fn nitrogen_ledger_closes() {
        let p = calibrated();
        let sol = simulate(&p, RTOL, ATOL);
        assert!(ledger_residual(&sol, &p).abs() < 1e-9);
    }

    #[test]
    fn constant_source_cannot_collapse() {
        let mut p = calibrated();
        p.env_a = 0.0;
        p.env_b = 0.0; // constant coupling (eta = 1)
        p.kc = 1e30;
        let sol = simulate(&p, 1e-9, 1e-15);
        let c = critical(&sol);
        assert!(c.peak_o > 110.0, "with a constant source ONOOH should keep rising, peak at {}", c.peak_o);
    }

    #[test]
    fn closed_form_follows_the_ode() {
        let p = calibrated();
        let sol = simulate(&p, RTOL, ATOL);
        let c = critical(&sol);
        let f = formula_check(&sol, &p, &c);
        assert!(f.err_at_peak < 0.12, "error at the peak {}", f.err_at_peak);
        assert!(f.err_max < 0.12, "max error over O_max {}", f.err_max);
        assert!((f.logred_formula - c.logred).abs() < 0.3, "log reduction {} vs {}", f.logred_formula, c.logred);
    }

    #[test]
    fn solver_converges_with_tolerance() {
        let p = calibrated();
        let reference = simulate(&p, 1e-11, 1e-18);
        let omax = critical(&reference).omax;
        let err = |rtol: f64| -> f64 {
            let s = simulate(&p, rtol, rtol * 1e-6);
            s.rows.iter().zip(reference.rows.iter()).map(|(x, y)| (x.o - y.o).abs() / omax).fold(0.0, f64::max)
        };
        let (e4, e9) = (err(1e-4), err(1e-9));
        assert!(e9 < e4, "error did not shrink: {} -> {}", e4, e9);
        assert!(e9 < 1e-5, "error at rtol 1e-9 is {}", e9);
    }

    #[test]
    fn uncertainty_is_reproducible() {
        let p = calibrated();
        let u1 = uncertainty(&p, 6, 7);
        let u2 = uncertainty(&p, 6, 7);
        assert_eq!(u1.o[1], u2.o[1]);
        assert!(u1.lr[0].iter().zip(u1.lr[2].iter()).all(|(lo, hi)| lo <= hi));
    }
}

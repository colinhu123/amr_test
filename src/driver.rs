//! Time loop and I/O, separate from the numerical Solver.
use crate::field::Field;
use crate::solver::{Config, Solver};
use std::io::{self, ErrorKind};
use std::path::Path;

/// Write initial state, regular physical-time outputs and the final state.
/// The caller must initialize/label the static topology before calling.
/// For restart, use load_data first and pass the returned time as t0.
/// Use a new output directory on restart; existing frames are not overwritten.
/// Returns the final physical time.
pub fn run(
    u: &mut Field,
    t0: f64,
    config: &Config,
    output_dir: impl AsRef<Path>,
) -> io::Result<f64> {
    let bad = |msg| io::Error::new(ErrorKind::InvalidInput, msg);
    if !t0.is_finite() || !config.t_final.is_finite() || config.t_final < t0 {
        return Err(bad("invalid time interval"));
    }
    if !config.dt_factor.is_finite()
        || config.dt_factor <= 0.0
        || !config.store_interval.is_finite()
        || config.store_interval <= 0.0
    {
        return Err(bad("invalid CFL factor or output interval"));
    }
    let mut solver = Solver::new(u);
    let output_dir = output_dir.as_ref();
    std::fs::create_dir_all(output_dir)?;
    let mut t = t0;
    let mut frame = 0usize;
    let mut steps = 0usize;
    let save = |u: &Field, t: f64, frame: usize| -> io::Result<()> {
        let path = output_dir.join(format!("frame_{:06}.bin", frame));
        if path.exists() {
            return Err(io::Error::new(
                ErrorKind::AlreadyExists,
                "output frame exists; choose a new directory",
            ));
        }
        crate::io::save_data_to(u, &path, t)?;
        println!("Saved {} at t={:.12e}", path.display(), t);
        Ok(())
    };
    // No extra synchronization for output, including initial/restart frames.
    save(u, t, frame)?;
    while t < config.t_final {
        frame += 1;
        let target = (t0 + frame as f64 * config.store_interval).min(config.t_final);
        if target <= t {
            return Err(bad("output interval below time resolution"));
        }
        while t < target {
            let remaining = target - t;
            let dt = (config.dt_factor * solver.global_dt(u)).min(remaining);
            if !dt.is_finite() || dt <= 0.0 || t + dt <= t {
                return Err(bad("time step stagnation or invalid CFL step"));
            }
            solver.step(u, dt);
            t = if dt == remaining {
                target
            } else {
                (t + dt).min(target)
            };
            steps += 1;
        }
        save(u, t, frame)?;
    }
    println!("Finished: {} steps, t={:.12e}", steps, t);
    Ok(t)
}

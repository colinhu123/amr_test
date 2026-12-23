mod constant;
mod driver;
mod field;
mod io;
mod pr;
mod reconstruction;
mod solver;
mod state;

use field::{Field, GridInfo};
use state::{CellSate, State};
use std::f64::consts::PI;

fn initial_condition(x: f64) -> f64 {
    2.0 + (2.0 * PI * x).sin()
}

fn exact_solution(x: f64, t: f64) -> f64 {
    2.0 + (2.0 * PI * (x - constant::A * t)).sin()
}

/// Static three-level AMR hierarchy with fixed physical refinement regions:
/// level 0 = [0, 1], level 1 = [0.25, 0.75], level 2 = [0.375, 0.625].
/// `nx` is the level-0 cell count; levels 1 and 2 use 2*nx and 4*nx cells.
fn build_amr_field_with(nx: usize, init: impl Fn(f64) -> f64) -> Field {
    let dx = 1.0 / nx as f64;
    let mut field = Field::new(3, GridInfo::new(0.0, dx, nx), 2);
    for (l, level) in field.levels.iter_mut().enumerate() {
        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;
        for idx in 0..level.len() {
            let x = x0 + (idx as f64 + 0.5) * dx;
            let active = match l {
                0 => true,
                1 => (nx / 2..3 * nx / 2).contains(&idx),
                2 => (3 * nx / 2..5 * nx / 2).contains(&idx),
                _ => false,
            };
            if active {
                level.state[idx] = CellSate::ACTIVE;
                level.value[idx] = State::from_f64(init(x));
            } else {
                level.state[idx] = CellSate::EMPTY;
                level.value[idx] = State::from_f64(0.0);
            }
        }
    }
    field.label_state();
    field
}

fn build_amr_field(nx: usize) -> Field {
    build_amr_field_with(nx, initial_condition)
}

fn build_uniform_field(nx: usize, init: impl Fn(f64) -> f64) -> Field {
    let dx = 1.0 / nx as f64;
    let mut field = Field::new(1, GridInfo::new(0.0, dx, nx), 2);
    for i in 0..nx {
        let x = (i as f64 + 0.5) * dx;
        field.levels[0].state[i] = CellSate::ACTIVE;
        field.levels[0].value[i] = State::from_f64(init(x));
    }
    field
}

fn exact_error_norms(field: &Field, exact: impl Fn(f64) -> f64) -> (f64, f64, f64) {
    let mut l1 = 0.0;
    let mut l2 = 0.0;
    let mut linf: f64 = 0.0;
    let mut total_dx = 0.0;
    for level in &field.levels {
        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;
        for i in 0..level.len() {
            if level.state[i] != CellSate::ACTIVE {
                continue;
            }
            let x = x0 + (i as f64 + 0.5) * dx;
            let err = (level.value[i].u - exact(x)).abs();
            l1 += err * dx;
            l2 += err * err * dx;
            total_dx += dx;
            linf = linf.max(err);
        }
    }
    l1 /= total_dx;
    l2 = (l2 / total_dx).sqrt();
    (l1, l2, linf)
}

fn amr_error_norms(field: &Field, t: f64) -> (f64, f64, f64) {
    exact_error_norms(field, |x| exact_solution(x, t))
}

fn convergence_orders(
    previous: Option<(f64, f64, f64, f64)>,
    dx: f64,
    l1: f64,
    l2: f64,
    linf: f64,
) -> (f64, f64, f64) {
    match previous {
        Some((prev_dx, prev_l1, prev_l2, prev_linf)) => {
            let ratio = prev_dx / dx;
            (
                (prev_l1 / l1).ln() / ratio.ln(),
                (prev_l2 / l2).ln() / ratio.ln(),
                (prev_linf / linf).ln() / ratio.ln(),
            )
        }
        None => (f64::NAN, f64::NAN, f64::NAN),
    }
}

fn convergence_test() {
    use solver::Solver;

    // Small CFL keeps SSP-RK3 temporal error below the WENO5 spatial error
    // on these grids, so the observed order reflects the spatial operator.
    let cfl = 0.05;

    // --- Uniform-grid convergence ---
    let resolutions = [20usize, 40, 80, 160];
    let t_final = 0.4;

    println!("\n===== Convergence order test (uniform grid) =====");
    println!(
        "advection velocity a = {}, t_final = {}, CFL = {}",
        constant::A,
        t_final,
        cfl
    );
    println!(
        "{:>6} {:>12} {:>12} {:>12} {:>12} {:>10} {:>10} {:>10}",
        "nx", "dx", "L1", "L2", "Linf", "order_L1", "order_L2", "order_Linf"
    );

    let mut previous: Option<(f64, f64, f64, f64)> = None;
    for nx in resolutions {
        let dx = 1.0 / nx as f64;
        let mut field = Field::new(1, GridInfo::new(0.0, dx, nx), 2);
        for i in 0..nx {
            let x = (i as f64 + 0.5) * dx;
            field.levels[0].state[i] = CellSate::ACTIVE;
            field.levels[0].value[i] = State::from_f64(initial_condition(x));
        }

        let mut solver = Solver::new(&field);
        let dt = cfl * solver.global_dt(&field);
        let n_steps = (t_final / dt).round() as usize;
        for _ in 0..n_steps {
            solver.step(&mut field, dt);
        }
        let t = n_steps as f64 * dt;

        let mut l1 = 0.0;
        let mut l2 = 0.0;
        let mut linf: f64 = 0.0;
        for i in 0..nx {
            let x = (i as f64 + 0.5) * dx;
            let err = (field.levels[0].value[i].u - exact_solution(x, t)).abs();
            l1 += err * dx;
            l2 += err * err * dx;
            linf = linf.max(err);
        }
        l2 = l2.sqrt();

        let (order_l1, order_l2, order_linf) = convergence_orders(previous, dx, l1, l2, linf);
        println!(
            "{:>6} {:>12.5e} {:>12.5e} {:>12.5e} {:>12.5e} {:>10.3} {:>10.3} {:>10.3}",
            nx, dx, l1, l2, linf, order_l1, order_l2, order_linf
        );
        previous = Some((dx, l1, l2, linf));
    }

    // --- AMR-grid convergence (all three levels refined together) ---
    let amr_resolutions = [32usize, 64, 128];
    let amr_t_final = 0.05;

    println!("\n===== Convergence order test (3-level AMR) =====");
    println!(
        "advection velocity a = {}, t_final = {}, CFL = {}, levels = 3",
        constant::A,
        amr_t_final,
        cfl
    );
    println!(
        "{:>8} {:>12} {:>12} {:>12} {:>12} {:>10} {:>10} {:>10}",
        "base_nx", "dx_min", "L1", "L2", "Linf", "order_L1", "order_L2", "order_Linf"
    );

    let mut previous: Option<(f64, f64, f64, f64)> = None;
    for nx in amr_resolutions {
        let mut field = build_amr_field(nx);
        let mut solver = Solver::new(&field);
        let dx_min = field.levels.last().unwrap().grid_info.dx;
        let dt = cfl * solver.global_dt(&field);
        let n_steps = (amr_t_final / dt).round() as usize;
        for _ in 0..n_steps {
            solver.step(&mut field, dt);
        }
        let t = n_steps as f64 * dt;

        let (l1, l2, linf) = amr_error_norms(&field, t);
        let (order_l1, order_l2, order_linf) = convergence_orders(previous, dx_min, l1, l2, linf);
        println!(
            "{:>8} {:>12.5e} {:>12.5e} {:>12.5e} {:>12.5e} {:>10.3} {:>10.3} {:>10.3}",
            nx, dx_min, l1, l2, linf, order_l1, order_l2, order_linf
        );
        previous = Some((dx_min, l1, l2, linf));
    }
}

fn pulse_initial(x: f64) -> f64 {
    let xr = x.rem_euclid(1.0);
    if xr > 0.25 && xr < 0.75 { 3.0 } else { 1.0 }
}

fn pulse_exact(x: f64, t: f64) -> f64 {
    pulse_initial(x - constant::A * t)
}

fn discontinuity_test() {
    use solver::Solver;

    let cfl = 0.4;
    let t_final = 0.1;

    println!("\n===== Discontinuous solution test (square pulse) =====");
    println!(
        "u0 = 3 on (0.25, 0.75), 1 elsewhere; a = {}, t_final = {}, CFL = {}",
        constant::A,
        t_final,
        cfl
    );

    // Uniform fine grid (dx = dx_min of the AMR case).
    let nx_uniform = 400usize;
    let mut field = build_uniform_field(nx_uniform, pulse_initial);
    let mut solver = Solver::new(&field);
    let dt = cfl * solver.global_dt(&field);
    let n_steps = (t_final / dt).round() as usize;
    for _ in 0..n_steps {
        solver.step(&mut field, dt);
    }
    let t = n_steps as f64 * dt;
    let (l1, l2, linf) = exact_error_norms(&field, |x| pulse_exact(x, t));
    let (mut mn, mut mx, mut outside) = (f64::INFINITY, f64::NEG_INFINITY, 0usize);
    for i in 0..nx_uniform {
        let v = field.levels[0].value[i].u;
        mn = mn.min(v);
        mx = mx.max(v);
        if !(1.0..=3.0).contains(&v) {
            outside += 1;
        }
    }
    println!(
        "Uniform nx={} dx={:.5e} steps={}: L1={:.4e} L2={:.4e} Linf={:.4e} min={:.6} max={:.6} outside[1,3]={}",
        nx_uniform, field.levels[0].grid_info.dx, n_steps, l1, l2, linf, mn, mx, outside
    );

    // Three-level AMR.
    let nx_amr = 100usize;
    let mut field = build_amr_field_with(nx_amr, pulse_initial);
    let mut solver = Solver::new(&field);
    let dt = cfl * solver.global_dt(&field);
    let n_steps = (t_final / dt).round() as usize;
    for _ in 0..n_steps {
        solver.step(&mut field, dt);
    }
    let t = n_steps as f64 * dt;
    let (l1, l2, linf) = exact_error_norms(&field, |x| pulse_exact(x, t));
    let (mut mn, mut mx, mut outside) = (f64::INFINITY, f64::NEG_INFINITY, 0usize);
    for level in &field.levels {
        for i in 0..level.len() {
            if level.state[i] != CellSate::ACTIVE {
                continue;
            }
            let v = level.value[i].u;
            mn = mn.min(v);
            mx = mx.max(v);
            if !(1.0..=3.0).contains(&v) {
                outside += 1;
            }
        }
    }
    println!(
        "AMR base_nx={} dx_min={:.5e} steps={}: L1={:.4e} L2={:.4e} Linf={:.4e} min={:.6} max={:.6} outside[1,3]={}",
        nx_amr,
        field.levels.last().unwrap().grid_info.dx,
        n_steps,
        l1,
        l2,
        linf,
        mn,
        mx,
        outside
    );
    for (l, level) in field.levels.iter().enumerate() {
        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;
        let mut level_linf: f64 = 0.0;
        let mut level_min = f64::INFINITY;
        let mut level_max = f64::NEG_INFINITY;
        for i in 0..level.len() {
            if level.state[i] != CellSate::ACTIVE {
                continue;
            }
            let x = x0 + (i as f64 + 0.5) * dx;
            let v = level.value[i].u;
            level_linf = level_linf.max((v - pulse_exact(x, t)).abs());
            level_min = level_min.min(v);
            level_max = level_max.max(v);
        }
        println!(
            "  level {} ACTIVE: Linf={:.4e} min={:.6} max={:.6}",
            l, level_linf, level_min, level_max
        );
    }
}

fn main() -> std::io::Result<()> {
    // ========================================
    // 1. Grid configuration and static AMR topology
    // ========================================

    let nx = 100;
    let mut field = build_amr_field(nx);

    field.debug_plot("initial.svg")?;

    // ========================================
    // 4. Solver configuration
    // ========================================

    let config = solver::Config {
        t_final: 1.0,
        dt_factor: 0.4,
        store_interval: 0.02,
    };

    io::clear_data_folder()?;

    driver::run(&mut field, 0.0, &config, "data")?;

    // ========================================
    // 5. Final diagnostics
    // ========================================

    field.debug_plot("final.svg")?;

    // ========================================
    // 6. Convergence order test
    // ========================================

    convergence_test();

    // ========================================
    // 7. Discontinuous solution test
    // ========================================

    discontinuity_test();

    Ok(())
}

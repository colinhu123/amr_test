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

fn main() -> std::io::Result<()> {
    // ========================================
    // 1. Grid configuration
    // ========================================

    let nx = 100;
    let x0 = 0.0;
    let dx = 1.0 / nx as f64;

    let r = 2;
    let max_depth = 3;

    let grid_info = GridInfo::new(x0, dx, nx);

    let mut field = Field::new(max_depth, grid_info, r);

    // ========================================
    // 2. Initialize static AMR topology
    // ========================================

    for (l, level) in field.levels.iter_mut().enumerate() {
        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;

        for idx in 0..level.len() {
            let x = x0 + (idx as f64 + 0.5) * dx;

            let active = match l {
                0 => true,
                1 => (50..150).contains(&idx),
                2 => (150..250).contains(&idx),
                _ => false,
            };

            if active {
                level.state[idx] = CellSate::ACTIVE;
                level.value[idx] = State::from_f64(initial_condition(x));
            } else {
                level.state[idx] = CellSate::EMPTY;
                level.value[idx] = State::from_f64(0.0);
            }
        }
    }

    // ========================================
    // 3. Label topology
    // ========================================

    field.label_state();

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

    Ok(())
}

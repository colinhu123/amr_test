mod field;
mod state;
mod constant;
mod pr;
mod reconstruction;
mod solver;

use field::{Field, GridInfo};
use state::{State, CellSate};

fn target_fn(x: f64) -> f64 {
    x.exp()
}

fn main() -> std::io::Result<()> {

    // ==========================================
    // 1. Initialize AMR hierarchy
    // ==========================================

    let x0 = 0.0;
    let dx = 0.1;
    let nx = 20;

    let r = 2;
    let max_depth = 3;

    let grid_info = GridInfo::new(x0, dx, nx);

    let mut field = Field::new(
        max_depth,
        grid_info,
        r,
    );

    // ==========================================
    // 2. Initialize topology and exact solution
    // ==========================================

    for (l, level) in field.levels.iter_mut().enumerate() {

        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;

        for idx in 0..level.len() {

            // Cell-centered coordinate
            let x = x0 + (idx as f64 + 0.5) * dx;

            let active = match l {
                0 => true,

                1 => (8..32).contains(&idx),

                2 => (32..48).contains(&idx),

                _ => false,
            };

            if active {
                level.state[idx] = CellSate::ACTIVE;
                level.value[idx] =
                    State::from_f64(target_fn(x));
            } else {
                level.state[idx] = CellSate::EMPTY;
                level.value[idx] =
                    State::from_f64(0.0);
            }
        }
    }

    field.debug_plot("00_initial.svg")?;

    // ==========================================
    // 3. Label COVERED and GHOST cells
    // ==========================================

    field.label_state();

    field.debug_plot("01_labelled.svg")?;

    // ==========================================
    // 4. Print topology statistics
    // ==========================================

    println!("\n===== AMR topology =====");

    for (l, level) in field.levels.iter().enumerate() {

        let mut active = 0;
        let mut covered = 0;
        let mut ghost = 0;
        let mut empty = 0;

        for cell_state in &level.state {
            match cell_state {
                CellSate::ACTIVE => active += 1,
                CellSate::COVERED => covered += 1,
                CellSate::GHOST => ghost += 1,
                CellSate::EMPTY => empty += 1,
            }
        }

        println!(
            "Level {}: ACTIVE={}, COVERED={}, GHOST={}, EMPTY={}",
            l, active, covered, ghost, empty
        );
    }

    // ==========================================
    // 5. Verify topology
    // ==========================================

    for idx in 0..field.levels[0].len() {
        let expected = if (4..16).contains(&idx) {
            CellSate::COVERED
        } else {
            CellSate::ACTIVE
        };

        assert!(
            field.levels[0].state[idx] == expected,
            "Incorrect topology: level 0, idx {}",
            idx
        );
    }

    for idx in 0..field.levels[1].len() {
        let expected = match idx {
            16..=23 => CellSate::COVERED,
            8..=15 | 24..=31 => CellSate::ACTIVE,
            5..=7 | 32..=34 => CellSate::GHOST,
            _ => CellSate::EMPTY,
        };

        assert!(
            field.levels[1].state[idx] == expected,
            "Incorrect topology: level 1, idx {}",
            idx
        );
    }

    for idx in 0..field.levels[2].len() {
        let expected = match idx {
            32..=47 => CellSate::ACTIVE,
            29..=31 | 48..=50 => CellSate::GHOST,
            _ => CellSate::EMPTY,
        };

        assert!(
            field.levels[2].state[idx] == expected,
            "Incorrect topology: level 2, idx {}",
            idx
        );
    }

    println!("Topology test passed.");

    // ==========================================
    // 6. Synchronize AMR hierarchy
    // ==========================================

    field.debug_plot("02_before_sync.svg")?;

    // Internally:
    // ghost_prolongation();
    // covered_restriction();

    field.sync_state();

    field.debug_plot("03_after_sync.svg")?;

    // ==========================================
    // 7. Compare with analytical solution
    // ==========================================

    println!("\n===== Numerical errors =====");

    for (l, level) in field.levels.iter().enumerate() {

        let dx = level.grid_info.dx;
        let x0 = level.grid_info.x0;

        let mut active_error = 0.0_f64;
        let mut ghost_error = 0.0_f64;
        let mut covered_error = 0.0_f64;

        for idx in 0..level.len() {

            let cell_state = &level.state[idx];

            if *cell_state == CellSate::EMPTY {
                continue;
            }

            let x = x0 + (idx as f64 + 0.5) * dx;

            let numerical = level.value[idx].u;
            let exact = target_fn(x);

            let error = (numerical - exact).abs();

            assert!(
                numerical.is_finite(),
                "Non-finite value: level {}, idx {}",
                l, idx
            );

            match cell_state {
                CellSate::ACTIVE => {
                    active_error = active_error.max(error);
                }

                CellSate::GHOST => {
                    ghost_error = ghost_error.max(error);
                }

                CellSate::COVERED => {
                    covered_error = covered_error.max(error);
                }

                CellSate::EMPTY => {}
            }
        }

        println!("\nLevel {}", l);
        println!("ACTIVE  L_inf error = {:.8e}", active_error);
        println!("GHOST   L_inf error = {:.8e}", ghost_error);
        println!("COVERED L_inf error = {:.8e}", covered_error);

        // Synchronization must not modify ACTIVE cells
        assert!(
            active_error < 1e-12,
            "ACTIVE cells modified on level {}",
            l
        );

        // Initial numerical sanity checks
        assert!(
            ghost_error < 1e-2,
            "Ghost prolongation error on level {}",
            l
        );

        assert!(
            covered_error < 1e-2,
            "Covered restriction error on level {}",
            l
        );
    }

    println!("\n===== All checks passed =====");

    Ok(())
}
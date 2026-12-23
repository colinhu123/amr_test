//! Static 1-D AMR, scalar linear advection, FD-WENO, SSP-RK3.
//! The driver owns Field and physical time. This module owns reusable scratch.
//! Construct after label_state(); rebuild after any topology change.

use crate::constant;
use crate::field::Field;
use crate::state::{CellSate, Flux, State};

#[cfg(feature = "parallel")]
use rayon::prelude::*;

#[inline]
fn evolvable(s: &CellSate) -> bool {
    matches!(s, CellSate::ACTIVE | CellSate::COVERED)
}

/// Generic SSP-RK3 stage update: new = alpha * U^n + beta * (U + dt * L(U)).
#[inline]
fn rk_stage_value(base: f64, current: f64, rhs: f64, dt: f64, alpha: f64, beta: f64) -> f64 {
    alpha * base + beta * (current + dt * rhs)
}

/// All indices are physical cell/interface indices unless named *_slot.
/// flux_indices[k] is the left cell of interface k's compact flux entry.
struct FluxLevel {
    indices: Vec<usize>,
    values: Vec<Flux>,
    // (left interface slot, right interface slot), one pair per evolved cell.
    pairs: Vec<(usize, usize)>,
}

impl FluxLevel {
    fn new(n: usize, cells: &[usize]) -> Self {
        let mut indices = Vec::with_capacity(2 * cells.len());
        for &i in cells {
            indices.push(i);
            indices.push(if i == 0 { n - 1 } else { i - 1 });
        }
        indices.sort_unstable();
        indices.dedup();
        let pairs = cells
            .iter()
            .map(|&i| {
                let im1 = if i == 0 { n - 1 } else { i - 1 };
                (
                    indices.binary_search(&im1).unwrap(),
                    indices.binary_search(&i).unwrap(),
                )
            })
            .collect();
        let values = (0..indices.len())
            .map(|_| Flux::compute(State::from_f64(0.0)))
            .collect();
        Self {
            indices,
            values,
            pairs,
        }
    }

    fn reconstruct(&mut self, u: &Field, l: usize) {
        for (&i, out) in self.indices.iter().zip(self.values.iter_mut()) {
            // Existing Field API: i denotes the interface i+1/2.
            *out = u.flux_reconstruction(l, i as isize);
        }
    }

    fn div(&self, dx: f64, rhs: &mut [f64]) {
        for (&(left, right), out) in self.pairs.iter().zip(rhs.iter_mut()) {
            // Assumes Flux::diff(self, other) = self - other.
            *out = -self.values[right].diff(self.values[left]) / dx;
        }
    }
}

/// Compact per-level buffers. No per-stage allocation or EMPTY-cell scan.
struct LevelScratch {
    n: usize,
    dx: f64,
    cells: Vec<usize>,
    flux: FluxLevel,
    rhs: Vec<f64>,
    base: Vec<f64>,
    residual: Vec<f64>,
}

impl LevelScratch {
    fn new(u: &Field, l: usize) -> Self {
        let level = &u.levels[l];
        let n = level.len();
        let dx = level.grid_info.dx;
        assert_eq!(
            level.state.len(),
            n,
            "state/value length mismatch at level {}",
            l
        );
        assert!(n > 0 && n <= isize::MAX as usize, "invalid level length");
        assert!(dx.is_finite() && dx > 0.0, "invalid dx");
        let cells: Vec<usize> = level
            .state
            .iter()
            .enumerate()
            .filter_map(|(i, s)| if evolvable(s) { Some(i) } else { None })
            .collect();
        let flux = FluxLevel::new(n, &cells);
        let count = cells.len();
        Self {
            n,
            dx,
            cells,
            flux,
            rhs: vec![0.0; count],
            base: vec![0.0; count],
            residual: vec![0.0; count],
        }
    }

    fn compute_rhs(&mut self, u: &Field, l: usize) {
        if constant::A == 0.0 {
            self.rhs.fill(0.0);
            return;
        }
        self.flux.reconstruct(u, l);
        self.flux.div(self.dx, &mut self.rhs);
    }
}

pub struct Solver {
    scratch: Vec<LevelScratch>,
    dx_min: f64,
    has_step: bool,
}

impl Solver {
    /// Build once from the final static topology, after labeling.
    pub fn new(u: &Field) -> Self {
        assert_eq!(u.r, 2, "current P/R requires refinement ratio 2");
        assert!(constant::A.is_finite(), "invalid advection velocity");
        let scratch: Vec<_> = (0..u.levels.len())
            .map(|l| LevelScratch::new(u, l))
            .collect();
        let dx_min = scratch
            .iter()
            .filter(|s| !s.cells.is_empty())
            .map(|s| s.dx)
            .fold(f64::INFINITY, f64::min);
        assert!(dx_min.is_finite(), "no evolvable cells");
        Self {
            scratch,
            dx_min,
            has_step: false,
        }
    }

    /// Unscaled CFL time step; the driver multiplies by Config::dt_factor.
    /// Returns infinity for zero advection speed.
    pub fn global_dt(&self, u: &Field) -> f64 {
        self.check_shape(u);
        if constant::A == 0.0 {
            f64::INFINITY
        } else {
            self.dx_min / constant::A.abs()
        }
    }

    // Cheap shape guard only. Static topology is a caller invariant.
    // This is deliberately NOT a full topology/stencil validator.
    fn check_shape(&self, u: &Field) {
        assert_eq!(
            self.scratch.len(),
            u.levels.len(),
            "rebuild Solver after regridding"
        );
        for (s, level) in self.scratch.iter().zip(&u.levels) {
            assert_eq!(s.n, level.len(), "rebuild Solver after regridding");
            assert_eq!(s.n, level.state.len(), "state/value length mismatch");
            assert_eq!(s.dx, level.grid_info.dx, "rebuild Solver after regridding");
        }
    }

    fn snapshot(&mut self, u: &Field) {
        for (s, level) in self.scratch.iter_mut().zip(&u.levels) {
            for (&i, out) in s.cells.iter().zip(s.base.iter_mut()) {
                *out = level.value[i].u;
                assert!(
                    out.is_finite(),
                    "non-finite step-start value: level {}, cell {}",
                    level.level,
                    i
                );
            }
        }
    }

    /// All level RHS evaluations finish before any evolved cell is modified.
    fn compute_rhs(&mut self, u: &Field) {
        #[cfg(feature = "parallel")]
        self.scratch
            .par_iter_mut()
            .enumerate()
            .for_each(|(l, s)| s.compute_rhs(u, l));

        #[cfg(not(feature = "parallel"))]
        for (l, s) in self.scratch.iter_mut().enumerate() {
            s.compute_rhs(u, l);
        }
    }

    fn update_stage(&self, u: &mut Field, dt: f64, alpha: f64, beta: f64, stage: usize) {
        // Each level writes only its own ACTIVE/COVERED values.
        // No stencil reads take place during this operation.
        let update = |(level, s): (&mut crate::field::Level, &LevelScratch)| {
            for (k, &i) in s.cells.iter().enumerate() {
                let current = level.value[i].u;
                let value = rk_stage_value(s.base[k], current, s.rhs[k], dt, alpha, beta);
                assert!(
                    value.is_finite(),
                    "non-finite RK{} value: level {}, cell {}, current={}, rhs={}, dt={}",
                    stage,
                    level.level,
                    i,
                    current,
                    s.rhs[k],
                    dt
                );
                level.value[i] = State::from_f64(value);
            }
        };
        #[cfg(feature = "parallel")]
        u.levels
            .par_iter_mut()
            .zip(self.scratch.par_iter())
            .for_each(update);
        #[cfg(not(feature = "parallel"))]
        u.levels
            .iter_mut()
            .zip(self.scratch.iter())
            .for_each(update);
    }

    /// Advance one global SSP-RK3 step. Time is maintained by the driver.
    /// Exactly three sync_state calls: one before each RHS evaluation.
    /// On return ACTIVE/COVERED are at the final RK stage; GHOST still holds
    /// the last RHS-stage values, and COVERED is the final RK predictor.
    /// The next step starts by synchronizing. Do not add a diagnostic sync
    /// between steps unless you deliberately want to change the algorithm.
    pub fn step(&mut self, u: &mut Field, dt: f64) {
        self.check_shape(u);
        assert!(dt.is_finite() && dt > 0.0, "invalid dt");

        // Stage 1: sync -> save U^n -> RHS -> all-level update.
        u.sync_state();
        self.snapshot(u);
        self.compute_rhs(u);
        for s in &mut self.scratch {
            s.residual.copy_from_slice(&s.rhs);
        }
        self.update_stage(u, dt, 0.0, 1.0, 1);

        // Stage 2
        u.sync_state();
        self.compute_rhs(u);
        self.update_stage(u, dt, 0.75, 0.25, 2);

        // Stage 3
        u.sync_state();
        self.compute_rhs(u);
        self.update_stage(u, dt, 1.0 / 3.0, 2.0 / 3.0, 3);
        self.has_step = true;
    }

    /// Compact physical cell indices, in the same order as the RHS/base.
    pub fn evolution_indices(&self, l: usize) -> &[usize] {
        &self.scratch[l].cells
    }

    /// Synchronized step-start U^n, ACTIVE/COVERED only (not a full Field).
    pub fn previous_state(&self, l: usize) -> &[f64] {
        assert!(self.has_step, "no completed step");
        &self.scratch[l].base
    }

    /// Stage-1 dU/dt, ACTIVE/COVERED only; monitoring does not affect evolution.
    pub fn residual(&self, l: usize) -> &[f64] {
        assert!(self.has_step, "no completed step");
        &self.scratch[l].residual
    }
}

pub struct Config {
    pub t_final: f64,
    pub dt_factor: f64,
    pub store_interval: f64,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            t_final: 10.0,
            dt_factor: 0.4,
            store_interval: 0.05,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compact_flux_indices_keep_disjoint_patches_separate() {
        let f = FluxLevel::new(12, &[0, 1, 6, 7]);
        assert_eq!(f.indices, vec![0, 1, 5, 6, 7, 11]);
        assert_eq!(f.pairs, vec![(5, 0), (0, 1), (2, 3), (3, 4)]);
    }

    #[test]
    fn periodic_flux_pair_at_first_cell() {
        let f = FluxLevel::new(8, &[0, 7]);
        assert_eq!(f.indices, vec![0, 6, 7]);
        assert_eq!(f.pairs, vec![(2, 0), (1, 2)]);
    }

    #[test]
    fn flux_difference_sign() {
        let mut f = FluxLevel::new(8, &[3]);
        // For linear advection, F(u)=A*u. This tests Flux::diff semantics.
        f.values[0] = Flux::compute(State::from_f64(1.0));
        f.values[1] = Flux::compute(State::from_f64(2.0));
        let mut rhs = [0.0];
        f.div(0.5, &mut rhs);
        assert!(
            (rhs[0] + 2.0 * constant::A).abs() < 1e-12,
            "Flux::diff sign or Flux::compute convention differs"
        );
    }

    #[test]
    fn periodic_uniform_grid_rhs_and_rk3() {
        use crate::field::GridInfo;
        let n = 64usize;
        let dx = 1.0 / n as f64;
        let mut u = Field::new(1, GridInfo::new(0.0, dx, n), 2);
        let k = 2.0 * std::f64::consts::PI;
        for i in 0..n {
            let x = (i as f64 + 0.5) * dx;
            u.levels[0].state[i] = CellSate::ACTIVE;
            u.levels[0].value[i] = State::from_f64(2.0 + (k * x).sin());
        }
        let mut solver = Solver::new(&u);
        let dt = (0.2 * solver.global_dt(&u)).min(0.01);
        solver.step(&mut u, dt);
        for (j, &i) in solver.evolution_indices(0).iter().enumerate() {
            let x = (i as f64 + 0.5) * dx;
            let exact_rhs = -constant::A * k * (k * x).cos();
            let exact_u = 2.0 + (k * (x - constant::A * dt)).sin();
            assert!((solver.residual(0)[j] - exact_rhs).abs() < 1e-3 * constant::A.abs().max(1.0));
            assert!((u.levels[0].value[i].u - exact_u).abs() < 1e-3);
        }
    }

    use crate::field::GridInfo;
    use crate::reconstruction::Stencil6;

    const PI: f64 = std::f64::consts::PI;

    fn exact_value(x: f64, t: f64) -> f64 {
        2.0 + (2.0 * PI * (x - constant::A * t)).sin()
    }

    fn exact_rhs(x: f64) -> f64 {
        -2.0 * PI * constant::A * (2.0 * PI * x).cos()
    }

    fn uniform_field(n: usize, init: impl Fn(f64) -> f64) -> Field {
        let dx = 1.0 / n as f64;
        let mut u = Field::new(1, GridInfo::new(0.0, dx, n), 2);
        for i in 0..n {
            let x = (i as f64 + 0.5) * dx;
            u.levels[0].state[i] = CellSate::ACTIVE;
            u.levels[0].value[i] = State::from_f64(init(x));
        }
        u
    }

    fn amr_field(init: impl Fn(f64) -> f64) -> Field {
        let nx = 100usize;
        let dx = 1.0 / nx as f64;
        let r = 2usize;
        let max_depth = 3usize;
        let mut field = Field::new(max_depth, GridInfo::new(0.0, dx, nx), r);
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

    fn reference_flux(field: &Field, l: usize, idx: isize) -> f64 {
        let stencil = Stencil6::new([
            field.get(l, idx - 2),
            field.get(l, idx - 1),
            field.get(l, idx),
            field.get(l, idx + 1),
            field.get(l, idx + 2),
            field.get(l, idx + 3),
        ]);
        stencil.reconstruction(constant::A)
    }

    #[test]
    fn uniform_grid_constant_preservation() {
        let n = 100usize;
        let mut u = uniform_field(n, |_| 2.0);
        let mut solver = Solver::new(&u);

        for i in 0..n as isize {
            let flux = u.flux_reconstruction(0, i).flux;
            assert!(
                (flux - 2.0 * constant::A).abs() < 1e-12,
                "uniform flux at interface {} = {}, expected {}",
                i,
                flux,
                2.0 * constant::A
            );
        }

        let dt = 0.4 * solver.global_dt(&u);
        for step in 0..20 {
            solver.step(&mut u, dt);
            for i in 0..n {
                let actual = u.levels[0].value[i].u;
                assert!(
                    (actual - 2.0).abs() < 1e-12,
                    "step {} cell {}: {} != 2.0",
                    step,
                    i,
                    actual
                );
            }
            for &r in solver.residual(0) {
                assert!(r.abs() < 1e-11, "non-zero RHS {} for constant state", r);
            }
        }
    }

    #[test]
    fn three_level_amr_constant_preservation() {
        let mut u = amr_field(|_| 2.0);
        let mut solver = Solver::new(&u);
        let dt = 0.4 * solver.global_dt(&u);

        u.sync_state();
        for l in 0..u.levels.len() {
            for i in 0..u.levels[l].len() {
                match u.levels[l].state[i] {
                    CellSate::ACTIVE | CellSate::COVERED | CellSate::GHOST => {
                        let v = u.levels[l].value[i].u;
                        assert!(
                            (v - 2.0).abs() < 1e-12,
                            "after sync level {} cell {}: {} != 2.0",
                            l,
                            i,
                            v
                        );
                    }
                    CellSate::EMPTY => {}
                }
            }
            for &idx in &solver.scratch[l].flux.indices {
                let flux = u.flux_reconstruction(l, idx as isize).flux;
                assert!(
                    (flux - 2.0 * constant::A).abs() < 1e-12,
                    "level {} interface {} flux {} != {}",
                    l,
                    idx,
                    flux,
                    2.0 * constant::A
                );
            }
        }

        for step in 0..20 {
            solver.step(&mut u, dt);
            for l in 0..u.levels.len() {
                for i in 0..u.levels[l].len() {
                    match u.levels[l].state[i] {
                        CellSate::ACTIVE | CellSate::COVERED | CellSate::GHOST => {
                            let v = u.levels[l].value[i].u;
                            assert!(
                                (v - 2.0).abs() < 1e-12,
                                "step {} level {} cell {}: {} != 2.0",
                                step,
                                l,
                                i,
                                v
                            );
                        }
                        CellSate::EMPTY => {}
                    }
                }
                for &r in &solver.scratch[l].rhs {
                    assert!(
                        r.abs() < 1e-11,
                        "level {} non-zero RHS {} on constant state",
                        l,
                        r
                    );
                }
            }
        }
    }

    #[test]
    fn uniform_grid_sinusoidal_rhs() {
        let n = 100usize;
        let dx = 1.0 / n as f64;
        let mut u = uniform_field(n, |x| 2.0 + (2.0 * PI * x).sin());
        let mut solver = Solver::new(&u);
        solver.compute_rhs(&u);

        let mut l1 = 0.0;
        let mut l2 = 0.0;
        let mut linf: f64 = 0.0;
        for (j, &i) in solver.evolution_indices(0).iter().enumerate() {
            let x = (i as f64 + 0.5) * dx;
            let err = (solver.scratch[0].rhs[j] - exact_rhs(x)).abs();
            l1 += err * dx;
            l2 += err * err * dx;
            linf = linf.max(err);
        }
        l2 = l2.sqrt();
        println!(
            "uniform sinusoidal RHS: L1={:.3e} L2={:.3e} Linf={:.3e} (a={})",
            l1,
            l2,
            linf,
            constant::A
        );
        assert!(l1 < 1e-3, "uniform RHS L1 error too large: {}", l1);
        assert!(l2 < 1e-3, "uniform RHS L2 error too large: {}", l2);
        assert!(linf < 1e-2, "uniform RHS Linf error too large: {}", linf);

        // Sign and magnitude check at x = 0.5: L(u) = +2*pi*a.
        let i = n / 2 - 1; // cell center closest to 0.5
        let x = (i as f64 + 0.5) * dx;
        let expected = exact_rhs(x);
        let j = solver
            .evolution_indices(0)
            .iter()
            .position(|&c| c == i)
            .unwrap();
        assert!(
            (solver.scratch[0].rhs[j] - expected).abs() < 1e-2 * 2.0 * PI * constant::A.abs(),
            "RHS sign/magnitude at x={}: got {}, expected {}",
            x,
            solver.scratch[0].rhs[j],
            expected
        );
    }

    #[test]
    fn amr_sinusoidal_rhs() {
        let mut u = amr_field(|x| 2.0 + (2.0 * PI * x).sin());
        u.sync_state();

        // Synchronization should reproduce the analytical point values on
        // ACTIVE, COVERED and GHOST cells.
        for (l, level) in u.levels.iter().enumerate() {
            let dx = level.grid_info.dx;
            let x0 = level.grid_info.x0;
            let mut max_state_err = 0.0f64;
            for i in 0..level.len() {
                if level.state[i] != CellSate::EMPTY {
                    let x = x0 + (i as f64 + 0.5) * dx;
                    max_state_err =
                        max_state_err.max((level.value[i].u - exact_value(x, 0.0)).abs());
                }
            }
            println!(
                "level {} synchronized state max error: {:.3e}",
                l, max_state_err
            );
            assert!(
                max_state_err < 1e-5,
                "level {} sync state error {}",
                l,
                max_state_err
            );
        }

        let mut solver = Solver::new(&u);
        solver.compute_rhs(&u);

        for l in 0..u.levels.len() {
            let dx = u.levels[l].grid_info.dx;
            let x0 = u.levels[l].grid_info.x0;
            let level = &u.levels[l];
            let mut l1 = 0.0;
            let mut l2 = 0.0;
            let mut linf: f64 = 0.0;
            let mut iface_linf: f64 = 0.0;
            let mut n_evolved = 0usize;
            for (j, &i) in solver.evolution_indices(l).iter().enumerate() {
                let x = x0 + (i as f64 + 0.5) * dx;
                let err = (solver.scratch[l].rhs[j] - exact_rhs(x)).abs();
                l1 += err;
                l2 += err * err;
                linf = linf.max(err);
                n_evolved += 1;

                let near_interface = (-4isize..=4).any(|off| {
                    let idx = (i as isize + off).rem_euclid(level.len() as isize) as usize;
                    level.state[idx] != CellSate::ACTIVE
                });
                if near_interface {
                    iface_linf = iface_linf.max(err);
                }
            }
            l1 /= n_evolved as f64;
            l2 = (l2 / n_evolved as f64).sqrt();
            println!(
                "AMR level {} RHS: L1={:.3e} L2={:.3e} Linf={:.3e} interface-Linf={:.3e}",
                l, l1, l2, linf, iface_linf
            );
            assert!(l1 < 1e-3, "level {} RHS L1 error {}", l, l1);
            assert!(l2 < 1e-3, "level {} RHS L2 error {}", l, l2);
            assert!(linf < 1e-2, "level {} RHS Linf error {}", l, linf);
            assert!(
                iface_linf < 1e-2,
                "level {} interface RHS error {}",
                l,
                iface_linf
            );
        }
    }

    #[test]
    fn compact_rhs_matches_reference_with_disconnected_periodic_patches() {
        let nx = 100usize;
        let dx = 1.0 / nx as f64;
        let mut u = Field::new(2, GridInfo::new(0.0, dx, nx), 2);
        for i in 0..nx {
            let x = (i as f64 + 0.5) * dx;
            u.levels[0].state[i] = CellSate::ACTIVE;
            u.levels[0].value[i] = State::from_f64(2.0 + (2.0 * PI * x).sin());
        }
        let fine_n = u.levels[1].len();
        let fine_dx = u.levels[1].grid_info.dx;
        for i in 0..fine_n {
            let x = (i as f64 + 0.5) * fine_dx;
            let active = (0..20).contains(&i) || (70..120).contains(&i);
            if active {
                u.levels[1].state[i] = CellSate::ACTIVE;
                u.levels[1].value[i] = State::from_f64(2.0 + (2.0 * PI * x).sin());
            } else {
                u.levels[1].state[i] = CellSate::EMPTY;
                u.levels[1].value[i] = State::from_f64(0.0);
            }
        }
        u.label_state();
        u.sync_state();

        let mut solver = Solver::new(&u);
        solver.compute_rhs(&u);

        for l in 0..u.levels.len() {
            let dx = u.levels[l].grid_info.dx;
            let level = &u.levels[l];
            for (j, &i) in solver.evolution_indices(l).iter().enumerate() {
                let f_right = reference_flux(&u, l, i as isize);
                let f_left = reference_flux(&u, l, i as isize - 1);
                let expected = -(f_right - f_left) / dx;
                let actual = solver.scratch[l].rhs[j];
                assert!(
                    (actual - expected).abs() < 1e-10,
                    "compact RHS mismatch level {} cell {}: {} vs {}",
                    l,
                    i,
                    actual,
                    expected
                );
            }
            // Make sure this topology really contains disconnected patches
            // and a patch touching the periodic boundary.
            assert!(level.len() > 0);
        }
        let evolved1 = solver.evolution_indices(1);
        assert!(evolved1.contains(&0));
        assert!(evolved1.contains(&70));
        assert!(evolved1.contains(&119));
        assert!(!evolved1.contains(&60));
        let evolved0 = solver.evolution_indices(0);
        assert!(evolved0.contains(&0)); // periodic boundary covered cell
        assert!(evolved0.contains(&35));
        assert!(evolved0.contains(&59));
    }

    #[test]
    fn ssp_rk3_stage_update() {
        let states = [
            CellSate::ACTIVE,
            CellSate::ACTIVE,
            CellSate::GHOST,
            CellSate::ACTIVE,
            CellSate::EMPTY,
        ];
        let current = [1.0, 2.0, 99.0, -0.5, 42.0];
        let base = [0.5, -1.25, 2.0];
        let rhs = [-2.0, 0.75, 4.0];
        let dt = 0.2;
        let coeffs = [(0.0, 1.0, 1), (0.75, 0.25, 2), (1.0 / 3.0, 2.0 / 3.0, 3)];

        for (alpha, beta, stage) in coeffs {
            let mut u = Field::new(1, GridInfo::new(0.0, 0.1, 5), 2);
            for i in 0..5 {
                u.levels[0].state[i] = states[i];
                u.levels[0].value[i] = State::from_f64(current[i]);
            }
            let mut solver = Solver::new(&u);
            assert_eq!(solver.evolution_indices(0), &[0, 1, 3]);
            solver.scratch[0].base.copy_from_slice(&base);
            solver.scratch[0].rhs.copy_from_slice(&rhs);

            solver.update_stage(&mut u, dt, alpha, beta, stage);

            for (k, &i) in solver.evolution_indices(0).iter().enumerate() {
                let expected = match stage {
                    1 => current[i] + dt * rhs[k],
                    2 => 0.75 * base[k] + 0.25 * (current[i] + dt * rhs[k]),
                    3 => (1.0 / 3.0) * base[k] + (2.0 / 3.0) * (current[i] + dt * rhs[k]),
                    _ => unreachable!(),
                };
                let actual = u.levels[0].value[i].u;
                assert!(
                    (actual - expected).abs() < 1e-14,
                    "stage {} cell {}: {} != {}",
                    stage,
                    i,
                    actual,
                    expected
                );
                assert_eq!(solver.scratch[0].base[k], base[k], "base buffer mutated");
            }
            // GHOST and EMPTY cells must not be updated by RK.
            assert_eq!(u.levels[0].value[2].u, 99.0);
            assert_eq!(u.levels[0].value[4].u, 42.0);
        }
    }

    #[test]
    fn full_linear_advection_three_level() {
        let mut u = amr_field(|x| 2.0 + (2.0 * PI * x).sin());
        let mut solver = Solver::new(&u);
        let cfl = 0.4;
        let dt = cfl * solver.global_dt(&u);
        let t_final = 1.0;
        let mut t = 0.0;
        let mut steps = 0usize;
        while t < t_final {
            let step_dt = dt.min(t_final - t);
            solver.step(&mut u, step_dt);
            t += step_dt;
            steps += 1;
        }
        assert!((t - t_final).abs() < 1e-14);

        let mut total_w = 0.0;
        let mut l1 = 0.0;
        let mut l2 = 0.0;
        let mut linf: f64 = 0.0;
        let mut iface_linf: f64 = 0.0;
        let mut all_finite = true;

        for (l, level) in u.levels.iter().enumerate() {
            let dx = level.grid_info.dx;
            let x0 = level.grid_info.x0;
            let mut level_min = f64::INFINITY;
            let mut level_max = f64::NEG_INFINITY;
            let mut level_linf: f64 = 0.0;
            let mut evolved = 0usize;
            for i in 0..level.len() {
                let v = level.value[i].u;
                match level.state[i] {
                    CellSate::ACTIVE | CellSate::COVERED => {
                        all_finite &= v.is_finite();
                        level_min = level_min.min(v);
                        level_max = level_max.max(v);
                        evolved += 1;
                    }
                    _ => {}
                }
                if level.state[i] == CellSate::ACTIVE {
                    let x = x0 + (i as f64 + 0.5) * dx;
                    let err = (v - exact_value(x, t_final)).abs();
                    l1 += err * dx;
                    l2 += err * err * dx;
                    total_w += dx;
                    linf = linf.max(err);
                    level_linf = level_linf.max(err);
                    let near_interface = (-4isize..=4).any(|off| {
                        let idx = (i as isize + off).rem_euclid(level.len() as isize) as usize;
                        level.state[idx] != CellSate::ACTIVE
                    });
                    if near_interface {
                        iface_linf = iface_linf.max(err);
                    }
                }
            }
            println!(
                "full run level {}: evolved={} min={:.6} max={:.6} ACTIVE-Linf={:.3e}",
                l, evolved, level_min, level_max, level_linf
            );
            assert!(evolved > 0);
            assert!(
                level_min > 0.9 && level_max < 3.1,
                "level {} values out of range: [{}, {}]",
                l,
                level_min,
                level_max
            );
            assert!(
                level_linf < 1e-3,
                "level {} ACTIVE error too large: {}",
                l,
                level_linf
            );
        }
        l1 /= total_w;
        l2 = (l2 / total_w).sqrt();
        println!(
            "full run t={} steps={} a={} CFL={} dt={:.3e}: L1={:.3e} L2={:.3e} Linf={:.3e} interface-Linf={:.3e} finite={}",
            t,
            steps,
            constant::A,
            cfl,
            dt,
            l1,
            l2,
            linf,
            iface_linf,
            all_finite
        );
        assert!(all_finite, "solution contains non-finite values");
        assert!(l1 < 1e-4, "L1 error too large: {}", l1);
        assert!(l2 < 1e-4, "L2 error too large: {}", l2);
        assert!(linf < 1e-4, "Linf error too large: {}", linf);
        assert!(
            iface_linf < 1e-4,
            "interface-localized error too large: {}",
            iface_linf
        );
    }
}

use std::f32::NEG_INFINITY;

use crate::pr::CellPosition;
use crate::state;
use crate::pr;

pub struct GridInfo {
    pub x0: f64,
    pub dx: f64,
    pub nx: usize,
}

impl GridInfo {
    pub fn new(x0: f64, dx: f64, nx: usize) -> Self {
        Self {
            x0,
            dx,
            nx,
        }
    }
}

pub struct Level {
    pub level: usize,
    pub grid_info: GridInfo,
    pub value: Vec<state::State>,
    pub state: Vec<state::CellSate>,
}

impl Level {
    pub fn new(l: usize, grid_info: GridInfo) -> Self {
        let nx = grid_info.nx;
        Self {
            level: l,
            grid_info,
            value: vec![state::State::new(); nx],
            state: vec![state::CellSate::EMPTY; nx],
        }
    }

    pub fn len(&self) -> usize {
        self.value.len()
    }
}

pub struct Field {
    pub grid_info: GridInfo,
    pub r: usize,
    pub levels: Vec<Level>,
}

impl Field {
    pub fn new(max_depth: usize, grid_info: GridInfo, r: usize) -> Self {
        let mut levels:Vec<Level> = vec![];
        let nx = grid_info.nx;
        let dx = grid_info.dx;
        let x0 = grid_info.x0;
        for i in 0..max_depth {
            let local_nx = nx*((r as f64).powi(i as i32) as usize);
            let local_dx = dx/((r as f64).powi(i as i32) as f64);
            let local_grid_info = GridInfo::new(x0,local_dx,local_nx);
            levels.push(Level::new(i, local_grid_info));
        }

        Self {
            grid_info,
            r,
            levels,
        }
    }

    pub fn get(&self,l: usize,idx: usize) -> state::State {
        let level = &self.levels[l];

        let idx = idx % level.len();

        if level.state[idx] == state::CellSate::EMPTY {
            panic!("trying to fetch value from undefined cell")
        }
        else {
            return level.value[idx]
        }
    }

    pub fn prolongation_point(&self, l: usize, idx: usize) 
    -> state::State {
        let fine_level = &self.levels[l];
        let idx = idx % fine_level.len();
        let center = ((idx as f64) /(self.r as f64)).floor() as usize;
        let mut position = pr::CellPosition::LEFT;
        if idx % self.r == 0 {
            position = pr::CellPosition::LEFT;
        }
        else {
            position = pr::CellPosition::RIGHT;
        }

        let stencil = [
            self.get(l-1, center -2),
            self.get(l-1, center - 1),
            self.get(l-1, center),
            self.get(l-1, center + 1),
            self.get(l-1, center + 2),
        ];

        prolongation_1d(stencil, position)
    }

    pub fn restriction_point(&self, l: usize, idx: usize)
    -> state::State {
        let coarse_level = &self.levels[l];
        let idx = idx % coarse_level.len();
        let center = self.r * idx;
        let stencil = [
            self.get(l+1, center - 2),
            self.get(l+1, center - 1),
            self.get(l+1, center),
            self.get(l+1, center + 1),
            self.get(l+1, center + 2),
            self.get(l+1, center + 3),
        ];
        return restriction_1d(stencil)
    }

    fn label_ghost(&mut self) {
        // Start from level 1, excluding the coarsest level
        for l in 1..self.levels.len() {

        // Clone original topology
            let original_state = self.levels[l].state.clone();
            let n = original_state.len();

            if n == 0 {
                continue;
            }

        // Record ghost indices
            let mut ghost_mask = vec![false; n];

            for i in 0..n {

                let j = (i + 1) % n;

            // Left boundary: EMPTY | ACTIVE
                if original_state[i] == state::CellSate::EMPTY
                    && original_state[j] == state::CellSate::ACTIVE
                {
                    ghost_mask[(i + n - (2 % n)) % n] = true;
                    ghost_mask[(i + n - (1 % n)) % n] = true;
                    ghost_mask[i] = true;
                }

            // Right boundary: ACTIVE | EMPTY
                else if original_state[i] == state::CellSate::ACTIVE
                    && original_state[j] == state::CellSate::EMPTY
                {
                    ghost_mask[(i + 1) % n] = true;
                    ghost_mask[(i + 2) % n] = true;
                    ghost_mask[(i + 3) % n] = true;
                }
            }

        // Only EMPTY cells can become GHOST
            for idx in 0..n {
                if ghost_mask[idx]
                    && original_state[idx] == state::CellSate::EMPTY
                {
                    self.levels[l].state[idx] = state::CellSate::GHOST;
                }
            }
        }
    }
}

fn stencil2list(stencil: Vec<state::State>) -> Vec<f64> {
    let length = stencil.len();
    let mut target = vec![];

    for i in 0..length {
        target.push(stencil[i].u);
    }
    target
}


fn restriction_1d(stencil:[state::State; 6]) -> state::State {
    let stencil_tmp: [f64; 6] = std::array::from_fn(|i| stencil[i].u);
    let conservative = pr::weno5_symmetric_integral01(stencil_tmp);
    let left = stencil_tmp.iter().copied().fold(f64::INFINITY, f64::min);
    let right = stencil_tmp.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let du = right - left;
    let left = left - 0.5*du;
    let right = right + 0.5*du;
    let known = [stencil_tmp[0], stencil_tmp[1], stencil_tmp[4], stencil_tmp[5]];
    let value = pr::solve_u_half_bisection(known, conservative, left, right);
    state::State::from_f64(value)
}

fn prolongation_1d(
    stencil: [state::State; 5],
    position: pr::CellPosition,
) -> state::State {
    let mut tmp: [f64; 5] = std::array::from_fn(|i| stencil[i].u);

    if position == pr::CellPosition::LEFT {
        tmp.reverse();
    }

    let conservative = pr::weno5_integral_half(tmp);

    let min_u = tmp.iter().copied().fold(f64::INFINITY, f64::min);
    let max_u = tmp.iter().copied().fold(f64::NEG_INFINITY, f64::max);

    let du = max_u - min_u;

    let left = min_u - 0.5 * du;
    let right = max_u + 0.5 * du;

    let value = pr::solve_u_quat_bisection(
        tmp,
        conservative,
        left,
        right,
    );

    state::State::from_f64(value)
}











#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-10;

    fn assert_close(a: f64, b: f64) {
        assert!(
            (a - b).abs() < EPS,
            "Expected {}, got {}, error = {}",
            b,
            a,
            (a - b).abs()
        );
    }

    // ==========================================
    // Restriction tests
    // ==========================================

    #[test]
    fn test_restriction_constant() {
        let stencil: [state::State; 6] =
            std::array::from_fn(|_| state::State::from_f64(2.5));

        let result = restriction_1d(stencil);

        assert_close(result.u, 2.5);
    }

    #[test]
    fn test_restriction_finite() {
        let values = [1.0, 1.2, 1.5, 1.8, 2.0, 2.2];

        let stencil: [state::State; 6] =
            std::array::from_fn(|i| state::State::from_f64(values[i]));

        let result = restriction_1d(stencil);

        assert!(result.u.is_finite());
    }

    // ==========================================
    // Prolongation tests
    // ==========================================

    #[test]
    fn test_prolongation_constant_left() {
        let stencil: [state::State; 5] =
            std::array::from_fn(|_| state::State::from_f64(3.0));

        let result = prolongation_1d(
            stencil,
            pr::CellPosition::LEFT,
        );

        assert_close(result.u, 3.0);
    }

    #[test]
    fn test_prolongation_constant_right() {
        let stencil: [state::State; 5] =
            std::array::from_fn(|_| state::State::from_f64(3.0));

        let result = prolongation_1d(
            stencil,
            pr::CellPosition::RIGHT,
        );

        assert_close(result.u, 3.0);
    }

    #[test]
    fn test_prolongation_finite() {
        let values = [1.0, 1.2, 1.5, 1.8, 2.0];

        let stencil: [state::State; 5] =
            std::array::from_fn(|i| state::State::from_f64(values[i]));

        let left = prolongation_1d(
            stencil,
            pr::CellPosition::LEFT,
        );

        let right = prolongation_1d(
            stencil,
            pr::CellPosition::RIGHT,
        );

        assert!(left.u.is_finite());
        assert!(right.u.is_finite());
    }

    #[test]
fn restriction_1d_exp_test() {
    // U(x) = exp(x)

    // Stencil coordinates:
    // [-0.75, -0.25, 0.25, 0.75, 1.25, 1.75]

    let x: [f64; 6] = [
        -0.75,
        -0.25,
         0.25,
         0.75,
         1.25,
         1.75,
    ];

    let stencil: [state::State; 6] =
        std::array::from_fn(|i| {
            state::State::from_f64(x[i].exp())
        });

    let result = restriction_1d(stencil);

    // Exact solution: U(0.5)
    let exact = 0.5_f64.exp();

    let error = (result.u - exact).abs();

    println!("Restriction result = {:.12}", result.u);
    println!("Exact value        = {:.12}", exact);
    println!("Absolute error     = {:.12e}", error);

    assert!(
        error < 2e-1,
        "Restriction error too large: {}",
        error
    );
}

#[test]
fn prolongation_1d_exp_test() {

    // U(x) = exp(x)

    // Original stencil coordinates:
    // [-2, -1, 0, 1, 2]

    let x: [f64; 5] = [-2.0, -1.0, 0.0, 1.0, 2.0];

    let make_stencil = || -> [state::State; 5] {
        std::array::from_fn(|i| {
            state::State::from_f64(x[i].exp())
        })
    };

    // RIGHT: reconstruct U(0.25)
    let right = prolongation_1d(
        make_stencil(),
        pr::CellPosition::RIGHT,
    );

    // LEFT: reconstruct U(-0.25)
    let left = prolongation_1d(
        make_stencil(),
        pr::CellPosition::LEFT,
    );

    let exact_right = 0.25_f64.exp();
    let exact_left = (-0.25_f64).exp();

    let error_right = (right.u - exact_right).abs();
    let error_left = (left.u - exact_left).abs();

    println!("LEFT:");
    println!("Numerical = {:.12}", left.u);
    println!("Exact     = {:.12}", exact_left);
    println!("Error     = {:.12e}", error_left);

    println!("\nRIGHT:");
    println!("Numerical = {:.12}", right.u);
    println!("Exact     = {:.12}", exact_right);
    println!("Error     = {:.12e}", error_right);

    assert!(
        error_left < 2e-1,
        "LEFT prolongation error too large: {}",
        error_left
    );

    assert!(
        error_right < 2e-1,
        "RIGHT prolongation error too large: {}",
        error_right
    );
}
}
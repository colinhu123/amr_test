use std::f32::NEG_INFINITY;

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
            levels[i] = Level::new(i, local_grid_info)
        }

        Self {
            grid_info,
            r,
            levels,
        }
    }

    pub fn get(&self,l: usize,idx: usize) -> state::State {
        state::State::new()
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
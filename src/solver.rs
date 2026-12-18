use crate::state;
use crate::reconstruction;
use crate::field;
use crate::constant;

pub struct Solver {
    field: field::Field,
    t0: f64,
    cfl: f64,
    tf: f64,
    dt_store: f64,
}

struct FluxLevel {
    flux: Vec<state::Flux>
}

impl FluxLevel {
    pub fn new(length: usize) -> Self {
        Self {
            flux: vec![state::Flux::compute(state::State::new()); length],
        }
    }
}

impl Solver {
    pub fn new(field: field::Field, t0: f64, tf: f64, dt_store: f64, cfl: f64) -> Self {
        Self {
            field,
            t0,tf,dt_store,cfl
        }
    }

    fn calc_dt(&self) -> f64{
        let k = self.field.levels.len();
        let dx_min = self.field.levels[k-1].grid_info.dx;

        let dt = dx_min/constant::A*self.cfl;

        dt

    }

    fn flux_calc(&mut self, l: usize) 
    -> FluxLevel {

        let leng = self.field.levels[l].len();
        for i in 0..leng {
            if self.field.levels[l].state[i] == state::CellSate::ACTIVE ||
                self.field.levels[l].state[i] == state::CellSate::COVERED {
                    
                }
        }
        FluxLevel::new(100)
    }

}
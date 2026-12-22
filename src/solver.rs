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

    pub fn new_from_vec(target: Vec<state::Flux>) -> Self {
        Self {
            flux: target,
        }
    }

    pub fn div(&self,dx:f64) -> Vec<state::State> {
        let mut div_target = vec![];
        for i in 0..(self.flux.len()-1) {
            div_target.push(state::State::from_f64((self.flux[i+1].diff(self.flux[i]))/dx));
        }

        div_target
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

    fn flux_calc(&self, l: usize) 
    -> FluxLevel {

        let leng = self.field.levels[l].len();
        let mut flux = vec![];
        for i in 0..leng {
            let indicator_left = self.field.levels[l].state[i] == state::CellSate::GHOST && 
                self.field.levels[l].state[i+1] == state::CellSate::ACTIVE;
            let indicator_right = self.field.levels[l].state[i+1] == state::CellSate::GHOST && 
                self.field.levels[l].state[i] == state::CellSate::ACTIVE;
            
            if self.field.levels[l].state[i] == state::CellSate::ACTIVE ||
                self.field.levels[l].state[i] == state::CellSate::COVERED || 
                indicator_left || 
                indicator_right {
                    flux.push(self.field.flux_reconstruction(l, i as isize));
                }
        }
        FluxLevel::new_from_vec(flux)
    }

    fn rhs(&self, l: usize) {
        let flux_list = self.flux_calc(l);
        let dx = self.field.levels[l].grid_info.dx;

        flux_list.div(dx);
    }

}
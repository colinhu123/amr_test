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
}
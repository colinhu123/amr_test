use crate::constant;

#[derive(Clone, Copy,Debug)]
pub struct State {
    pub u: f64,
}

impl State {
    pub fn flux(&self) -> f64 {
        self.u*constant::A
    }

    pub fn new() -> Self {
        Self {
            u: 0.0,
        }
    }

    pub fn from_f64(value: f64) -> Self {
        Self {
            u: value,
        }
    }
}
#[derive(Clone,Copy,Debug)]
pub struct Flux {
    pub flux: f64,
}

impl Flux {
    pub fn compute(state:State) -> Self {
        Self {
            flux: constant::A * state.u
        }
    }

    pub fn diff(&self, flux1: Self) -> f64 {
        self.flux - flux1.flux
    }
}

#[derive(PartialEq,Clone,Copy,Debug)]
pub enum CellSate {
    ACTIVE,
    COVERED,
    GHOST,
    EMPTY,
}
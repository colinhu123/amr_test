use crate::constant;

#[derive(Clone, Copy, Debug)]
pub struct State {
    pub u: f64,
}

impl State {
    pub fn flux(&self) -> f64 {
        self.u * constant::A
    }

    pub fn new() -> Self {
        Self { u: 0.0 }
    }

    pub fn from_f64(value: f64) -> Self {
        Self { u: value }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Flux {
    pub flux: f64,
}

impl Flux {
    pub fn compute(state: State) -> Self {
        Self {
            flux: constant::A * state.u,
        }
    }

    pub fn diff(&self, flux1: Self) -> f64 {
        self.flux - flux1.flux
    }

    pub fn zero() -> Self {
        Self { flux: 0.0 }
    }

    pub fn new_from_f64(u: f64) -> Self {
        Self { flux: u }
    }

    pub fn div(&self, u: f64) -> Self {
        Self {
            flux: self.flux / u,
        }
    }

    pub fn flux2state(&self) -> State {
        State {
            u: if constant::A != 0.0 {
                self.flux / constant::A
            } else {
                0.0
            },
        }
    }
}

#[derive(PartialEq, Clone, Copy, Debug)]
pub enum CellSate {
    ACTIVE,
    COVERED,
    GHOST,
    EMPTY,
}

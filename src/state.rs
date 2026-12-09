use crate::constant;

#[derive(Clone, Copy)]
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
}
#[derive(PartialEq,Clone,Copy,Eq)]
pub enum CellSate {
    ACTIVE,
    COVERED,
    GHOST,
    EMPTY,
}
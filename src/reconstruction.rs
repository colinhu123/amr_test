


use crate::{constant, state::State};

#[derive(Clone, Copy, Debug)]
pub struct Stencil6 {
    pub points: [State; 6],
}

impl Stencil6 {
    pub fn new(points: [State; 6]) -> Self {
        Self { points }
    }

    #[inline]
    pub fn stencil2arr(&self) -> [f64; 6] {
        std::array::from_fn(|i| self.points[i].u)
    }

    /// Numerical flux at interface i + 1/2.
    ///
    /// points = [u_{i-2}, u_{i-1}, u_i,
    ///           u_{i+1}, u_{i+2}, u_{i+3}]
    #[inline]
    pub fn reconstruction(&self, a: f64) -> f64 {
        let u = self.stencil2arr();

        if a > 0.0 {
            let stencil = [
                u[0],
                u[1],
                u[2],
                u[3],
                u[4],
            ];

            a * weno5(&stencil)

        } else if a < 0.0 {
            let stencil = [
                u[5],
                u[4],
                u[3],
                u[2],
                u[1],
            ];

            a * weno5(&stencil)

        } else {
            0.0
        }
    }
}

// ============================================================
// Scalar WENO5-JS reconstruction
// ============================================================

#[inline]
pub fn weno5(stencil: &[f64; 5]) -> f64 {
    let u0 = stencil[0];
    let u1 = stencil[1];
    let u2 = stencil[2];
    let u3 = stencil[3];
    let u4 = stencil[4];

    // Smoothness indicators
    let beta0 =
        (13.0 / 12.0) * (u0 - 2.0 * u1 + u2).powi(2)
        + 0.25 * (u0 - 4.0 * u1 + 3.0 * u2).powi(2);

    let beta1 =
        (13.0 / 12.0) * (u1 - 2.0 * u2 + u3).powi(2)
        + 0.25 * (u1 - u3).powi(2);

    let beta2 =
        (13.0 / 12.0) * (u2 - 2.0 * u3 + u4).powi(2)
        + 0.25 * (3.0 * u2 - 4.0 * u3 + u4).powi(2);

    // Optimal linear weights
    let d0 = 0.1;
    let d1 = 0.6;
    let d2 = 0.3;

    let eps = constant::WENO_EPS;

    // Unnormalized nonlinear weights
    let a0 = d0 / (eps + beta0).powi(2);
    let a1 = d1 / (eps + beta1).powi(2);
    let a2 = d2 / (eps + beta2).powi(2);

    let sum = a0 + a1 + a2;

    // Normalized nonlinear weights
    let w0 = a0 / sum;
    let w1 = a1 / sum;
    let w2 = a2 / sum;

    // Candidate numerical fluxes
    let p0 =
        u0 / 3.0
        - 7.0 / 6.0 * u1
        + 11.0 / 6.0 * u2;

    let p1 =
        -u1 / 6.0
        + 5.0 / 6.0 * u2
        + u3 / 3.0;

    let p2 =
        u2 / 3.0
        + 5.0 / 6.0 * u3
        - u4 / 6.0;

    w0 * p0 + w1 * p1 + w2 * p2
}


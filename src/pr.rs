/*
This file aims to store pre-computed coefficient for WENO-integral constraint prolongation and restrictrion algo
*/

use crate::constant::{self, N_SCAN};

enum CellPosition {
    LEFT,
    RIGHT,
}

pub fn weno5_integral_half(u:[f64;5]) 
-> f64 {
    let um2 = u[0];
    let um1 = u[1];
    let u0 = u[2];
    let up1 = u[3];
    let up2 = u[4];

    let q0 = (2.0 * um2 - 7.0 * um1 + 17.0 * u0) / 24.0;
    let q1 = (-um1 + 11.0 * u0 + 2.0 * up1) / 24.0;
    let q2 = (8.0 * u0 + 5.0 * up1 - up2) / 24.0;

    let beta0 = (13.0 / 12.0) * (um2 - 2.0 * um1 + u0).powi(2) + 0.25 * (um2 - 4.0 * um1 + 3.0 * u0).powi(2);
    let beta1 = (13.0 / 12.0) * (um1 - 2.0 * u0 + up1).powi(2) + 0.25 * (um1 - up1).powi(2);
    let beta2 = (13.0 / 12.0) * (u0 - 2.0 * up1 + up2).powi(2) + 0.25 * (3.0 * u0 - 4.0 * up1 + up2).powi(2);

    let d0 = 11.0 / 120.0;
    let d1 = 157.0/240.0;
    let d2 = 61.0/240.0;

    let a0 = d0 / (constant::WENO_EPS + beta0).powi(2);
    let a1 = d1 / (constant::WENO_EPS + beta1).powi(2);
    let a2 = d2 / (constant::WENO_EPS + beta2).powi(2);

    let a_sum = a0 + a1 + a2;

    let w0 = a0/a_sum;
    let w1 = a1/a_sum;
    let w2 = a2/a_sum;

    return w0*q0 + w1*q1 + w2*q2

}

pub fn weno6_integral_half(u: [f64;5],u_quat: f64)
-> f64 {
    let um2 = u[0];
    let um1 = u[1];
    let u0 = u[2];
    let up1 = u[3];
    let up2 = u[4];
    let uq = u_quat;

    let q0 = (1.0 / 12.0) * um2 - (7.0 / 24.0) * um1 + (17.0 / 24.0) * u0;
    let q1 = (1.0 / 120.0) * um1 - (1.0 / 24.0) * u0 + (8.0 / 15.0) * uq;
    let q2 = (1.0 / 24.0) * u0 + (4.0 / 9.0) * uq + (1.0 / 72.0) * up1;
    let q3 = (32.0 / 63.0) * uq - (1.0 / 72.0) * up1 + (1.0 / 168.0) * up2;

    let beta0 = (
        19.0 * um2.powi(2)
        - 94.0 * um2 * um1
        + 56.0 * um2 * u0
        + 124.0 * um1.powi(2)
        - 154.0 * um1 * u0
        + 49.0 * u0.powi(2)
    ) / 24.0;

    let beta1 = (
        199.0 * um1.powi(2)
        - 2110.0 * um1 * u0
        + 1712.0 * um1 * uq
        + 6775.0 * u0.powi(2)
        - 11440.0 * u0 * uq
        + 4864.0 * uq.powi(2)
    ) / 150.0;

    let beta2 = (
        2007.0 * u0.powi(2)
        - 5136.0 * u0 * uq
        + 1122.0 * u0 * up1
        + 3328.0 * uq.powi(2)
        - 1520.0 * uq * up1
        + 199.0 * up1.powi(2)
    ) / 54.0;

    let beta3 = (
        7936.0 * uq.powi(2)
        - 22736.0 * uq * up1
        + 6864.0 * uq * up2
        + 16807.0 * up1.powi(2)
        - 10878.0 * up1 * up2
        + 2007.0 * up2.powi(2)
    ) / 2646.0;

    let sigma_p = 1297.0 / 576.0;
    let sigma_m = 721.0 / 576.0;

    let gp0 = 23.0 / 19455.0;
    let gp1 = 758.0 / 3891.0;
    let gp2 = 996.0 / 1297.0;
    let gp3 = 234.0 / 6485.0;

    let gm0 = 46.0 / 10815.0;
    let gm1 = 379.0 / 2163.0;
    let gm2 = 498.0 / 721.0;
    let gm3 = 468.0 / 3605.0;

    let ap0 = gp0 / (constant::WENO_EPS + beta0).powi(2);
    let ap1 = gp1 / (constant::WENO_EPS + beta1).powi(2);
    let ap2 = gp2 / (constant::WENO_EPS + beta2).powi(2);
    let ap3 = gp3 / (constant::WENO_EPS + beta3).powi(2);

    let am0 = gm0 / (constant::WENO_EPS + beta0).powi(2);
    let am1 = gm1 / (constant::WENO_EPS + beta1).powi(2);
    let am2 = gm2 / (constant::WENO_EPS + beta2).powi(2);
    let am3 = gm3 / (constant::WENO_EPS + beta3).powi(2);

    let sum_p = ap0 + ap1 + ap2 + ap3;
    let sum_m = am0 + am1 + am2 + am3;

    let wp0 = ap0 / sum_p;
    let wp1 = ap1 / sum_p;
    let wp2 = ap2 / sum_p;
    let wp3 = ap3 / sum_p;

    let wm0 = am0 / sum_m;
    let wm1 = am1 / sum_m;
    let wm2 = am2 / sum_m;
    let wm3 = am3 / sum_m;

    let r_plus = wp0 * q0 + wp1 * q1 + wp2 * q2 + wp3 * q3;
    let r_minus = wm0 * q0 + wm1 * q1 + wm2 * q2 + wm3 * q3;

    return sigma_p * r_plus - sigma_m * r_minus
}

fn quadratic_quarter(u: [f64;5])
-> f64 {
    return -3.0/32.0*u[1] + 15.0/16.0*u[2] + 5.0/32.0*u[3]
}

fn bisection(
    residual: fn([f64; 5], f64, f64) -> f64,
    u: [f64; 5],
    conservative: f64,
    mut left: f64,
    mut right: f64,
) -> f64 {

    let mut fa = residual(u, left, conservative);
    let mut fb = residual(u, right, conservative);

    // Check whether the initial interval brackets a root
    if fa * fb > 0.0 {
        panic!("Bisection: root is not bracketed!");
    }

    for _ in 0..constant::MAX_ITER {

        let mid = left + 0.5 * (right - left);

        if mid == left || mid == right {
            return mid;
        }

        let fm = residual(u, mid, conservative);

        if fm.abs() <= constant::TOL
            || (right - left).abs() <= constant::TOL {
            return mid;
        }

        if fa * fm <= 0.0 {
            right = mid;
            fb = fm;
        }
        else {
            left = mid;
            fa = fm;
        }
    }

    left + 0.5 * (right - left)
}

pub fn solve_u_quat_bisection(u: [f64;5], conservative: f64, left: f64, right: f64)
-> f64 {
    let baseline = quadratic_quarter(u);
    if left >= right {
        return 0.0
    }
    else {
        let mut roots:Vec<f64> = vec![];
        let xa = left;
        let fa = weno6_integral_half(u, xa) - conservative;
        if fa.abs() < constant::TOL {
            roots.push(xa);
        }

        for j in 0..(constant::N_SCAN+1) {
            let xb = left + (right - left) * (j as f64) /(constant::N_SCAN as f64);
            let fb = weno6_integral_half(u, xb) - conservative;

            if fb.abs() < constant::TOL {
                roots.push(xb);
            }

            else if fa*fb < 0.0 {
                
            }
        }

        return 0.0
    }
}

#[cfg(test)]

mod test {

    use crate::{constant, pr};
    fn residual(u:[f64;5],u_half: f64, consesrvative: f64) 
    -> f64{
        u_half*u_half - consesrvative
    }

    fn approx_eq(a: f64, b: f64, tol: f64) ->bool {
        if (a-b).abs() <= tol {
            true
        }
        else {
            false
        }
    }

    fn target_fn(u: f64) -> f64 {
        u.exp()
    }
    #[test]
    fn bisection_test(){
        let result_test = pr::bisection(residual,[1.0,2.0,3.0,4.0,5.0],2.0,0.5,2.0);
        assert!(approx_eq(result_test, 2.0_f64.sqrt(),1e-10));
    }

    #[test]
    fn weno5_integral_half_test(){
        let h = 0.1;
        let stencil = [target_fn(-2.0*h), 
            target_fn(-1.0*h),
            1.0,
            target_fn(1.0*h),
            target_fn(2.0*h)];
        let result = pr::weno5_integral_half(stencil);
        let std_result = (0.5*h).exp()-1.0;
        let std_result = std_result/h;
        println!("{:2}",result);
        println!("std result {:2}",std_result);
        assert!(approx_eq(result, std_result,0.001));
    }

    #[test]
    fn weno6_integral_half_test() {
        let h = 0.1;
        let stencil = [target_fn(-2.0*h), 
            target_fn(-1.0*h),
            1.0,
            target_fn(1.0*h),
            target_fn(2.0*h)];
        let result = pr::weno6_integral_half(stencil,target_fn(0.25*h));
        let std_result = (0.5*h).exp()-1.0;
        let std_result = std_result/h;
        println!("{:2}",result);
        println!("std result {:2}",std_result);
        assert!(approx_eq(result, std_result,0.001));
    }

    
}
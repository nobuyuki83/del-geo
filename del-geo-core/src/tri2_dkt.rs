//! DKT (Discrete Kirchhoff Triangle) plate bending element on a flat triangle.
//!
//! Each node has three degrees of freedom `[w, rx, ry]`: the displacement in the z-direction and
//! the rotations around the x- and y-axes. This is the same as [`crate::tri2_mitc`].
//! The transverse shear strain is assumed to be zero, so this is for a thin plate.
//!
//! This is a port of `fem_dkt.cpp` in delfem2.
//!
//! # Reference
//! Batoz, J.L., Bathe, K.J. & Ho, L.W. (1980). "A study of three-node triangular plate bending
//! elements" International Journal for Numerical Methods in Engineering 15, 1771-1812.

/// derivative of the curvature w.r.t. the degrees of freedom
///
/// The curvature is `(d(ry)/dx, -d(rx)/dy, d(ry)/dy - d(rx)/dx)`,
/// i.e., `-(ddw/dxdx, ddw/dydy, 2 * ddw/dxdy)`.
///
/// * `p` - undeformed xy positions
/// * `l1`, `l2` - barycentric coordinates for `p[1]` and `p[2]` where the curvature is evaluated
///
/// # return
/// `b[i_curvature][i_node][i_dof]`
pub fn dcurvature<T>(p: &[[T; 2]; 3], l1: T, l2: T) -> [[[T; 3]; 3]; 3]
where
    T: num_traits::Float,
{
    let one = T::one();
    let two = one + one;
    let three = two + one;
    let six = three + three;
    let l0 = one - l1 - l2;
    // coefficients for the edge opposite to each vertex
    let mut c = [[T::zero(); 3]; 4];
    for i in 0..3 {
        let [x, y] = crate::vec2::sub(&p[(i + 2) % 3], &p[(i + 1) % 3]);
        let invsqlen = one / (x * x + y * y);
        c[0][i] = -six * x * invsqlen;
        c[1][i] = three * x * y * invsqlen;
        c[2][i] = three * y * y * invsqlen;
        c[3][i] = -six * y * invsqlen;
    }
    let [p_, q, r, t] = c;
    let h: [[[T; 3]; 3]; 4] = [
        // derivative of `rx` w.r.t. `l1`
        [
            [
                -(l1 - l0) * t[2] + l2 * t[1],
                -one + (l1 - l0) * r[2] + l2 * r[1],
                -(l1 - l0) * q[2] - l2 * q[1],
            ],
            [
                (l1 - l0) * t[2] + l2 * t[0],
                one + (l1 - l0) * r[2] - l2 * r[0],
                -(l1 - l0) * q[2] + l2 * q[0],
            ],
            [-l2 * (t[0] + t[1]), -l2 * (r[0] - r[1]), l2 * (q[0] - q[1])],
        ],
        // derivative of `rx` w.r.t. `l2`
        [
            [
                (l2 - l0) * t[1] - l1 * t[2],
                -one + l1 * r[2] + (l2 - l0) * r[1],
                -l1 * q[2] - (l2 - l0) * q[1],
            ],
            [l1 * (t[0] + t[2]), -l1 * (r[0] - r[2]), l1 * (q[0] - q[2])],
            [
                -l1 * t[0] - (l2 - l0) * t[1],
                one - l1 * r[0] + (l2 - l0) * r[1],
                l1 * q[0] - (l2 - l0) * q[1],
            ],
        ],
        // derivative of `ry` w.r.t. `l1`
        [
            [
                (l1 - l0) * p_[2] - l2 * p_[1],
                -(l1 - l0) * q[2] - l2 * q[1],
                two - six * l0 - (l1 - l0) * r[2] - l2 * r[1],
            ],
            [
                -(l1 - l0) * p_[2] - l2 * p_[0],
                -(l1 - l0) * q[2] + l2 * q[0],
                -two + six * l1 - (l1 - l0) * r[2] + l2 * r[0],
            ],
            [l2 * (p_[0] + p_[1]), l2 * (q[0] - q[1]), l2 * (r[0] - r[1])],
        ],
        // derivative of `ry` w.r.t. `l2`
        [
            [
                -(l2 - l0) * p_[1] + l1 * p_[2],
                -l1 * q[2] - (l2 - l0) * q[1],
                two - six * l0 - l1 * r[2] - (l2 - l0) * r[1],
            ],
            [
                -l1 * (p_[0] + p_[2]),
                l1 * (q[0] - q[2]),
                l1 * (r[0] - r[2]),
            ],
            [
                l1 * p_[0] + (l2 - l0) * p_[1],
                l1 * q[0] - (l2 - l0) * q[1],
                -two + six * l2 + l1 * r[0] - (l2 - l0) * r[1],
            ],
        ],
    ];
    let ([dldx, dldy], _) = crate::tri2::dldx(&p[0], &p[1], &p[2]);
    let mut b = [[[T::zero(); 3]; 3]; 3];
    for (i, k) in itertools::iproduct!(0..3, 0..3) {
        // `h[0]` and `h[1]` are for `rx`, while the in-plane displacement in y is `-z * rx`
        b[0][i][k] = dldx[1] * h[2][i][k] + dldx[2] * h[3][i][k];
        b[1][i][k] = -dldy[1] * h[0][i][k] - dldy[2] * h[1][i][k];
        b[2][i][k] = dldy[1] * h[2][i][k] + dldy[2] * h[3][i][k]
            - dldx[1] * h[0][i][k]
            - dldx[2] * h[1][i][k];
    }
    b
}

/// elastic energy of the plate bending and its 1st and 2nd derivatives
///
/// * `p` - undeformed xy positions (counter-clockwise)
/// * `u` - `[w, rx, ry]` for each node: z displacement and xy-axis rotation
/// * `thick` - thickness of the plate
/// * `young` - Young's modulus
/// * `poisson` - Poisson's ratio (plane stress is assumed)
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dof]` - gradient. The residual in delfem2 is `-dw`.
/// * `ddw[i_node][j_node]` - hessian (column-major 3x3 matrix), which is constant w.r.t. `u`
#[allow(clippy::type_complexity)]
pub fn wdwddw_plate_bending<T>(
    p: &[[T; 2]; 3],
    u: &[[T; 3]; 3],
    thick: T,
    young: T,
    poisson: T,
) -> (T, [[T; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let one = T::one();
    let two = one + one;
    let three = two + one;
    let half = one / two;
    let twelve = three * (three + one);
    let area = crate::tri2::area(&p[0], &p[1], &p[2]);
    let stiff = young * thick * thick * thick / (twelve * (one - poisson * poisson));
    let d = [
        [one, poisson, zero],
        [poisson, one, zero],
        [zero, zero, (one - poisson) * half],
    ];
    let mut w = zero;
    let mut dw = [[zero; 3]; 3];
    let mut ddw = [[[zero; 9]; 3]; 3];
    // The curvature is linear, so the integration at the middle of the edges is exact
    for (l1, l2) in [(half, half), (zero, half), (half, zero)] {
        let b = dcurvature(p, l1, l2);
        crate::tri2_mitc::add_quadratic_energy(
            (&mut w, &mut dw, &mut ddw),
            area / three * stiff,
            &d,
            &b,
            u,
        );
    }
    (w, dw, ddw)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tri2_mitc::tests::{assert_close, cantilever_tip_displacements, sample_tri};
    use rand::RngExt;
    use rand::SeedableRng;

    #[test]
    fn test_derivatives() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-4;
        for _itr in 0..200 {
            let p = sample_tri(&mut rng);
            let u0: [[f64; 3]; 3] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-0.5..0.5)));
            let thick = rng.random_range(0.01..1.0);
            let young = rng.random_range(0.01..1.0);
            let poisson = rng.random_range(0.0..0.45);
            let eval = |u: &[[f64; 3]; 3]| wdwddw_plate_bending(&p, u, thick, young, poisson);
            let (_, dw0, ddw0) = eval(&u0);
            for (j_node, j_dof) in itertools::iproduct!(0..3, 0..3) {
                let (mut up, mut um) = (u0, u0);
                up[j_node][j_dof] += eps;
                um[j_node][j_dof] -= eps;
                let (wp, dwp, _) = eval(&up);
                let (wm, dwm, _) = eval(&um);
                assert_close((wp - wm) / (2. * eps), dw0[j_node][j_dof], 1.0e-7);
                for (i_node, i_dof) in itertools::iproduct!(0..3, 0..3) {
                    let num = (dwp[i_node][i_dof] - dwm[i_node][i_dof]) / (2. * eps);
                    let ana = ddw0[i_node][j_node][i_dof + 3 * j_dof];
                    assert_close(num, ana, 1.0e-7);
                    assert_close(ddw0[j_node][i_node][j_dof + 3 * i_dof], ana, 1.0e-12);
                }
            }
        }
    }

    /// compare with the exact curvature and energy for the rigid motion and constant curvature
    #[test]
    fn test_patch() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let (thick, young, poisson) = (0.3, 1.2, 0.3);
        for _itr in 0..100 {
            let p = sample_tri(&mut rng);
            let area = crate::tri2::area(&p[0], &p[1], &p[2]);
            let [a, b, c]: [f64; 3] = std::array::from_fn(|_| rng.random_range(-1f64..1f64));
            let eval = |u: &[[f64; 3]; 3]| wdwddw_plate_bending(&p, u, thick, young, poisson).0;
            // rigid motion
            let w = eval(&p.map(|[x, y]| [a + b * x + c * y, c, -b]));
            assert_close(w, 0., 1.0e-12);
            // `w = 0.5 * a * x^2 + b * x * y + 0.5 * c * y^2`
            let u = p.map(|[x, y]| {
                [
                    0.5 * a * x * x + b * x * y + 0.5 * c * y * y,
                    b * x + c * y,
                    -a * x - b * y,
                ]
            });
            let bmat = dcurvature(&p, 0.2, 0.5);
            for (b_i, k_ana) in bmat.iter().zip([-a, -c, -2. * b]) {
                let k: f64 = itertools::iproduct!(0..3, 0..3)
                    .map(|(i, j)| b_i[i][j] * u[i][j])
                    .sum();
                assert_close(k, k_ana, 1.0e-10);
            }
            let stiff = young * thick.powi(3) / (12. * (1. - poisson * poisson));
            let density =
                0.5 * stiff * (a * a + c * c + 2. * poisson * a * c + 2. * (1. - poisson) * b * b);
            assert_close(eval(&u), density * area, 1.0e-10);
        }
    }

    /// the energy does not depend on the order of the vertices
    #[test]
    fn test_isotropy() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let p = sample_tri(&mut rng);
            let u: [[f64; 3]; 3] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-0.5..0.5)));
            let (w0, _, _) = wdwddw_plate_bending(&p, &u, 0.3, 1.2, 0.3);
            let (w1, _, _) =
                wdwddw_plate_bending(&[p[1], p[2], p[0]], &[u[1], u[2], u[0]], 0.3, 1.2, 0.3);
            assert_close(w0, w1, 1.0e-10);
        }
    }

    /// deflection of a cantilever under the gravity is compared with the beam theory
    #[test]
    fn test_cantilever() {
        let (lenx, leny, thick, young) = (1.0f64, 0.2f64, 0.05f64, 2.0e4);
        let (rho, gravity) = (1.0, -10.0);
        let load = thick * leny * rho * gravity;
        let disp = load * lenx.powi(4) / (8. * young * thick.powi(3) * leny / 12.);
        for d in cantilever_tip_displacements(lenx, leny, thick, rho * gravity, |p| {
            wdwddw_plate_bending(p, &[[0.; 3]; 3], thick, young, 0.).2
        }) {
            assert!((d / disp - 1.).abs() < 0.01, "{}", d / disp);
        }
    }
}

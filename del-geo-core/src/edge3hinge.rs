//! Two consecutive 3D edges `(p0, p1)` and `(p1, p2)` sharing the point `p1` (i.e., hinge).
//!
//! The functions here are for the bending of a rod whose rest shape is straight.
//! The bending is measured by `tan(theta / 2)`, where `theta` is the angle between the two edges,
//! so this is zero when the hinge is straight and infinite when it is completely folded.
//!
//! This is a port of `fem_rod3_straight.cpp` in delfem2.

/// bending vector of a hinge and its derivative
///
/// The direction of the vector is the axis of the bending, i.e., `(p1 - p0) x (p2 - p1)`,
/// and the magnitude is `tan(theta / 2)`.
///
/// * `p` - positions of the three points
///
/// # return
/// `(c, dcdp)`
/// * `c` - bending vector
/// * `dcdp[i_dim][j_node][j_dim]` - derivative of `c[i_dim]` w.r.t. `p[j_node][j_dim]`
pub fn cdc_straight_bending<T>(p: &[[T; 3]; 3]) -> ([T; 3], [[[T; 3]; 3]; 3])
where
    T: num_traits::Float + std::fmt::Debug,
{
    use crate::vec3::Vec3;
    let e01 = p[1].sub(&p[0]);
    let e12 = p[2].sub(&p[1]);
    let (c, dc_de01, dc_de12) = crate::vec3::wdw_angle_between_two_vecs_using_half_tan(&e01, &e12);
    let dcdp = std::array::from_fn(|i_dim| {
        let d01: [T; 3] = std::array::from_fn(|j_dim| dc_de01[i_dim + 3 * j_dim]);
        let d12: [T; 3] = std::array::from_fn(|j_dim| dc_de12[i_dim + 3 * j_dim]);
        [d01.scale(-T::one()), d01.sub(&d12), d12]
    });
    (c, dcdp)
}

/// bending energy `0.5 * tan(theta / 2)^2` of a hinge and its 1st and 2nd derivatives
///
/// This is the half of the squared norm of the vector computed by [`cdc_straight_bending`].
/// The energy is approximately `theta^2 / 8` for a small angle. This needs to be multiplied by
/// the stiffness, as the length of the edges is not taken into account.
///
/// * `p` - positions of the three points
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient
/// * `ddw[i_node][j_node]` - hessian (column-major 3x3 matrix). This is exact, so it is not always
///   positive semi-definite if the hinge is bent.
#[allow(clippy::type_complexity)]
pub fn wdwddw_straight_bending<T>(p: &[[T; 3]; 3]) -> (T, [[T; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{Mat3ColMajor, from_scaled_outer_product};
    use crate::vec3::Vec3;
    let zero = T::zero();
    let one = T::one();
    let two = one + one;
    let half = one / two;
    let e = [p[1].sub(&p[0]), p[2].sub(&p[1])];
    let inv_len = e.map(|e| one / e.norm());
    let u = [e[0].scale(inv_len[0]), e[1].scale(inv_len[1])];
    let cos = u[0].dot(&u[1]);
    // The energy is the function of cosine: `w = 1 / (1 + cos) - 0.5`
    let tmp = one / (one + cos);
    let w = half * u[0].cross(&u[1]).squared_norm() * tmp * tmp; // accurate for a small angle
    let dw_dcos = -tmp * tmp;
    let ddw_dcos = two * tmp * tmp * tmp;
    // derivative of the cosine w.r.t. the edge vectors
    let dcos = [
        u[1].sub(&u[0].scale(cos)).scale(inv_len[0]),
        u[0].sub(&u[1].scale(cos)).scale(inv_len[1]),
    ];
    // projection to the plane orthogonal to the edge divided by the length
    let proj: [[T; 9]; 2] = std::array::from_fn(|i| {
        <[T; 9]>::from_identity()
            .sub(&from_scaled_outer_product(one, &u[i], &u[i]))
            .scale(inv_len[i])
    });
    // hessian of the energy w.r.t. the edge vectors
    let hess: [[[T; 9]; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let ddcos = if i == j {
                from_scaled_outer_product(-inv_len[i], &u[i], &dcos[i])
                    .add(&from_scaled_outer_product(-inv_len[i], &dcos[i], &u[i]))
                    .sub(&proj[i].scale(cos * inv_len[i]))
            } else {
                proj[i].mult_mat_col_major(&proj[j])
            };
            from_scaled_outer_product(ddw_dcos, &dcos[i], &dcos[j]).add(&ddcos.scale(dw_dcos))
        })
    });
    // derivative of the edge vectors w.r.t. the points
    let sign = [[-one, one, zero], [zero, -one, one]];
    let mut dw = [[zero; 3]; 3];
    let mut ddw = [[[zero; 9]; 3]; 3];
    for (i_node, i) in itertools::iproduct!(0..3, 0..2) {
        dw[i_node].add_in_place(&dcos[i].scale(dw_dcos * sign[i][i_node]));
        for (j_node, j) in itertools::iproduct!(0..3, 0..2) {
            let m = hess[i][j].scale(sign[i][i_node] * sign[j][j_node]);
            ddw[i_node][j_node] = ddw[i_node][j_node].add(&m);
        }
    }
    (w, dw, ddw)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::Vec3;
    use rand::SeedableRng;

    /// random hinges that are not nearly folded or degenerate
    fn samples() -> Vec<[[f64; 3]; 3]> {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let mut res = vec![];
        while res.len() < 100 {
            let p: [[f64; 3]; 3] = std::array::from_fn(|_| crate::vec3::sample_unit_cube(&mut rng));
            let (e0, e1) = (p[1].sub(&p[0]), p[2].sub(&p[1]));
            if e0.norm() < 0.1 || e1.norm() < 0.1 || e0.normalize().dot(&e1.normalize()) < -0.5 {
                continue;
            }
            res.push(p);
        }
        res
    }

    fn perturb(p: &[[f64; 3]; 3], i_node: usize, i_dim: usize, eps: f64) -> [[f64; 3]; 3] {
        let mut q = *p;
        q[i_node][i_dim] += eps;
        q
    }

    fn assert_close(num: f64, ana: f64) {
        assert!(
            (num - ana).abs() < 1.0e-5 * (1.0 + ana.abs()),
            "{num} {ana}"
        );
    }

    #[test]
    fn test_cdc_straight_bending() {
        let eps = 1.0e-5;
        for p in samples() {
            let (_, dcdp) = cdc_straight_bending(&p);
            for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
                let (cp, _) = cdc_straight_bending(&perturb(&p, j_node, j_dim, eps));
                let (cm, _) = cdc_straight_bending(&perturb(&p, j_node, j_dim, -eps));
                for i_dim in 0..3 {
                    let num = (cp[i_dim] - cm[i_dim]) / (2. * eps);
                    assert_close(num, dcdp[i_dim][j_node][j_dim]);
                }
            }
        }
    }

    #[test]
    fn test_wdwddw_straight_bending() {
        let eps = 1.0e-5;
        // the straight hinge, where the hessian should not vanish, is tested too
        let straight = [[0.1, 0.2, 0.3], [0.3, 0.6, 0.2], [0.6, 1.2, 0.05]];
        assert!(wdwddw_straight_bending(&straight).0 < 1.0e-20);
        for p in samples().into_iter().chain([straight]) {
            let (w, dw, ddw) = wdwddw_straight_bending(&p);
            let (c, dcdp) = cdc_straight_bending(&p);
            assert!((w - 0.5 * c.squared_norm()).abs() < 1.0e-12 * (1. + w));
            for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
                let cdc: f64 = (0..3).map(|i| c[i] * dcdp[i][j_node][j_dim]).sum();
                assert!((cdc - dw[j_node][j_dim]).abs() < 1.0e-10 * (1. + cdc.abs()));
                let (wp, dwp, _) = wdwddw_straight_bending(&perturb(&p, j_node, j_dim, eps));
                let (wm, dwm, _) = wdwddw_straight_bending(&perturb(&p, j_node, j_dim, -eps));
                assert_close((wp - wm) / (2. * eps), dw[j_node][j_dim]);
                for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                    assert_close(num, ddw[i_node][j_node][i_dim + 3 * j_dim]);
                }
            }
        }
    }

    #[test]
    fn test_angle() {
        for theta in [0f64, 1.0e-6, 0.3, -0.3, 1.5, 3.0] {
            let p = [
                [0., 0.],
                [2., 0.],
                [2. + 3. * theta.cos(), 3. * theta.sin()],
            ];
            let q = p.map(|[x, y]| [x, y, 0.]);
            let tan = (theta * 0.5).tan();
            let (c, _) = cdc_straight_bending(&q);
            assert!(c.sub(&[0., 0., tan]).norm() < 1.0e-10 * (1. + tan.abs()));
            let (w, dw, _) = wdwddw_straight_bending(&q);
            assert!((w - 0.5 * tan * tan).abs() < 1.0e-8 * tan * tan + 1.0e-30);
            // compare with the bending energy of the 2D rod
            let (w2, dw2, _) = crate::edge2::wdwddw_elastic_rod(&p, &[2., 3.], &[0., 0.], 1.);
            assert!((w - w2).abs() < 1.0e-10 * (1. + w2));
            for (i_node, i_dim) in itertools::iproduct!(0..3, 0..2) {
                let diff = dw[i_node][i_dim] - dw2[i_node][i_dim];
                assert!(diff.abs() < 1.0e-10 * (1. + dw2[i_node][i_dim].abs()));
            }
        }
    }
}

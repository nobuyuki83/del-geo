//! Two adjacent 3D triangles sharing an edge (i.e., hinge).
//!
//! The four vertices are ordered such that the triangles are `(p0, p2, p3)` and `(p1, p3, p2)`,
//! where `(p2, p3)` is the shared edge and `p0` and `p1` are the opposite vertices.
//!
//! This is a port of `fem_quadratic_bending.cpp` and `fem_discreteshell.cpp` in delfem2.
//! The quadratic bending model assumes the rest shape is flat and the deformation is isometric.

use crate::vec3::Vec3;

/// weights of the vertices `K` such that `sum_i K[i] * p[i]` is zero if `p` is a flat hinge
///
/// # return
/// `(k, area, len)`
/// * `k` - weight for each vertex
/// * `area` - sum of the areas of two triangles
/// * `len` - length of the shared edge
fn cotangent_weights<T>(p_ini: &[[T; 3]; 4]) -> ([T; 4], T, T)
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = p_ini;
    let two = T::one() + T::one();
    let area0 = crate::tri3::area(p0, p2, p3);
    let area1 = crate::tri3::area(p1, p3, p2);
    let e23 = p3.sub(p2);
    let len = e23.norm();
    let h0 = two * area0 / len;
    let h1 = two * area1 / len;
    // cotangents multiplied by `len`
    let cot023 = p0.sub(p2).dot(&e23) / h0;
    let cot032 = p3.sub(p0).dot(&e23) / h0;
    let cot123 = p1.sub(p2).dot(&e23) / h1;
    let cot132 = p3.sub(p1).dot(&e23) / h1;
    let k = [
        -cot023 - cot032,
        -cot123 - cot132,
        cot032 + cot132,
        cot023 + cot123,
    ];
    (k, area0 + area1, len)
}

/// `sum_i k[i] * p[i]`
fn weighted_sum<T>(k: &[T; 4], p: &[[T; 3]; 4]) -> [T; 3]
where
    T: num_traits::Float,
{
    crate::vec3::add4(&p[0], k[0], &p[1], k[1], &p[2], k[2], &p[3], k[3])
}

/// constraint vector of the quadratic bending and its derivative
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
///
/// # return
/// `(c, dcdp)`
/// * `c` - constraint, which is zero when the hinge is flat
/// * `dcdp[i_dim][j_node][j_dim]` - derivative of `c[i_dim]` w.r.t. `p_def[j_node][j_dim]`
pub fn cdc_quadratic_bending<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
) -> ([T; 3], [[[T; 3]; 4]; 3])
where
    T: num_traits::Float,
{
    let three = T::one() + T::one() + T::one();
    let (k, area, len) = cotangent_weights(p_ini);
    let coeff = three.sqrt() / (area.sqrt() * len);
    let k = k.map(|v| v * coeff);
    let c = weighted_sum(&k, p_def);
    let mut dcdp = [[[T::zero(); 3]; 4]; 3];
    for i_dim in 0..3 {
        for j_node in 0..4 {
            dcdp[i_dim][j_node][i_dim] = k[j_node];
        }
    }
    (c, dcdp)
}

/// `w = 0.5 * coeff * |sum_i k[i] * p[i]|^2` and its derivatives w.r.t. `p`
#[allow(clippy::type_complexity)]
fn wdwddw_from_weights<T>(
    k: &[T; 4],
    coeff: T,
    p_def: &[[T; 3]; 4],
) -> (T, [[T; 3]; 4], [[[T; 9]; 4]; 4])
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let half = T::one() / (T::one() + T::one());
    let kp = weighted_sum(k, p_def);
    let w = half * coeff * kp.squared_norm();
    let dw = k.map(|ki| kp.scale(coeff * ki));
    let mut ddw = [[[zero; 9]; 4]; 4];
    for i_node in 0..4 {
        for j_node in 0..4 {
            let v = k[i_node] * k[j_node] * coeff;
            ddw[i_node][j_node] = [v, zero, zero, zero, v, zero, zero, zero, v];
        }
    }
    (w, dw, ddw)
}

/// energy of the quadratic bending and its 1st and 2nd derivatives
///
/// Note that the energy is half of the one in delfem2 (`WdWddW_Bend`)
/// such that `dw` is exactly the gradient of `w`. `dw` and `ddw` are the same as delfem2.
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
/// * `stiff` - bending stiffness
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient
/// * `ddw[i_node][j_node]` - hessian (column-major 3x3 matrix), which is constant w.r.t. `p_def`
#[allow(clippy::type_complexity)]
pub fn wdwddw_quadratic_bending<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    stiff: T,
) -> (T, [[T; 3]; 4], [[[T; 9]; 4]; 4])
where
    T: num_traits::Float,
{
    let (k, area, len) = cotangent_weights(p_ini);
    let coeff = stiff / (area * len * len);
    wdwddw_from_weights(&k, coeff, p_def)
}

/// derivatives of the cotangents at `q1` and `q2` multiplied by the length of the edge `(q1, q2)`
///
/// # return
/// `[dcot1, dcot2]` where `dcot[i_node][i_dim]` is the derivative w.r.t. `[q0, q1, q2]`
fn dcot_scaled<T>(q0: &[T; 3], q1: &[T; 3], q2: &[T; 3]) -> [[[T; 3]; 3]; 2]
where
    T: num_traits::Float,
{
    let one = T::one();
    let e12 = q2.sub(q1);
    let e01 = q1.sub(q0);
    let e02 = q2.sub(q0);
    let d1 = -e01.dot(&e12);
    let d2 = e02.dot(&e12);
    // the foot of the perpendicular from `q0` is `r1 * q1 + r2 * q2`
    let r1 = d2 / (d1 + d2);
    let r2 = one - r1;
    // vector from `q0` to the foot, whose length is the height
    let h = e01.scale(r1).add(&e02.scale(r2));
    let inv_h = one / h.norm();
    // derivative of the inverse of the height w.r.t. `q0`
    let g = h.scale(inv_h * inv_h * inv_h);
    let dcot1 = [
        e12.scale(inv_h).add(&g.scale(d1)),
        e01.sub(&e12).scale(inv_h).sub(&g.scale(r1 * d1)),
        e01.scale(-inv_h).sub(&g.scale(r2 * d1)),
    ];
    let dcot2 = [
        e12.scale(-inv_h).add(&g.scale(d2)),
        e02.scale(-inv_h).sub(&g.scale(r1 * d2)),
        e12.add(&e02).scale(inv_h).sub(&g.scale(r2 * d2)),
    ];
    [dcot1, dcot2]
}

/// sensitivity of the quadratic bending w.r.t. the undeformed shape
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
/// * `stiff` - bending stiffness
///
/// # return
/// `(dw, ddw, drdp)`
/// * `dw[i_node][i_dim]` - gradient of the energy w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian of the energy w.r.t. `p_def` (column-major 3x3 matrix)
/// * `drdp[i_node][j_node][i_dim + 3 * j_dim]` - derivative of `dw[i_node][i_dim]`
///   w.r.t. `p_ini[j_node][j_dim]`
#[allow(clippy::type_complexity)]
pub fn dwddw_quadratic_bending_sensitivity<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    stiff: T,
) -> ([[T; 3]; 4], [[[T; 9]; 4]; 4], [[[T; 9]; 4]; 4])
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let one = T::one();
    let two = one + one;
    let half = one / two;
    let [p0, p1, p2, p3] = p_ini;
    let (k, area, len) = cotangent_weights(p_ini);
    let coeff = stiff / (area * len * len);
    let (_w, dw, ddw) = wdwddw_from_weights(&k, coeff, p_def);

    // derivative of `coeff`
    let dcoeff = {
        let (un0, _) = crate::tri3::unit_normal_area(p0, p2, p3);
        let (un1, _) = crate::tri3::unit_normal_area(p1, p3, p2);
        let darea = [
            un0.cross(&p3.sub(p2)),
            un1.cross(&p2.sub(p3)),
            un0.cross(&p0.sub(p3)).add(&un1.cross(&p3.sub(p1))),
            un0.cross(&p2.sub(p0)).add(&un1.cross(&p1.sub(p2))),
        ]
        .map(|v| v.scale(half));
        // derivative of `ln(len^2)` w.r.t. `p3`
        let dlen = p3.sub(p2).scale(two / (len * len));
        let mut dlog = darea.map(|v| v.scale(one / area));
        dlog[2].sub_in_place(&dlen);
        dlog[3].add_in_place(&dlen);
        dlog.map(|v| v.scale(-coeff))
    };

    // derivative of `k`: `dk[j_node][i_node][j_dim]` is `k[i_node]` w.r.t. `p_ini[j_node][j_dim]`
    let mut dk = [[[zero; 3]; 4]; 4];
    for (i_opp, p_opp) in [p0, p1].into_iter().enumerate() {
        let [dcot2, dcot3] = dcot_scaled(p_opp, p2, p3);
        for (i, j_node) in [i_opp, 2, 3].into_iter().enumerate() {
            dk[j_node][i_opp].sub_in_place(&dcot2[i].add(&dcot3[i]));
            dk[j_node][2].add_in_place(&dcot3[i]);
            dk[j_node][3].add_in_place(&dcot2[i]);
        }
    }

    let kp = weighted_sum(&k, p_def);
    let mut drdp = [[[zero; 9]; 4]; 4];
    for j_node in 0..4 {
        for j_dim in 0..3 {
            let dk_j = dk[j_node].map(|v| v[j_dim]);
            let dkp = weighted_sum(&dk_j, p_def);
            for i_node in 0..4 {
                for i_dim in 0..3 {
                    drdp[i_node][j_node][i_dim + 3 * j_dim] =
                        dcoeff[j_node][j_dim] * k[i_node] * kp[i_dim]
                            + coeff * dk_j[i_node] * kp[i_dim]
                            + coeff * k[i_node] * dkp[i_dim];
                }
            }
        }
    }
    (dw, ddw, drdp)
}

/// constraint of the discrete shell and its derivative
///
/// The constraint is `cos(theta) - 1`, where `theta` is the angle between the unit normals of
/// the two triangles. Note that not only the constraint but also its gradient is zero when the
/// hinge is flat, and that the sign of `theta` is not distinguished.
///
/// * `p` - vertex positions
///
/// # return
/// `(c, dc)`
/// * `c` - constraint, which is zero when the hinge is flat and `-2` when it is completely folded
/// * `dc[i_node][i_dim]` - derivative of `c` w.r.t. `p[i_node][i_dim]`
pub fn cdc_discrete_shell<T>(p: &[[T; 3]; 4]) -> (T, [[T; 3]; 4])
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = p;
    let one = T::one();
    let v02 = p2.sub(p0);
    let v03 = p3.sub(p0);
    let v12 = p2.sub(p1);
    let v13 = p3.sub(p1);
    let v23 = p3.sub(p2);
    let a = v02.cross(&v03);
    let b = v13.cross(&v12);
    let la = a.norm();
    let lb = b.norm();
    let a = a.scale(one / la);
    let b = b.scale(one / lb);
    let ab = a.dot(&b);
    // derivative of `ab` w.r.t. the (unnormalized) normals
    let dab_da = b.sub(&a.scale(ab)).scale(one / la);
    let dab_db = a.sub(&b.scale(ab)).scale(one / lb);
    let dc = [
        dab_da.cross(&v23),
        v23.cross(&dab_db),
        v03.cross(&dab_da).add(&dab_db.cross(&v13)),
        dab_da.cross(&v02).add(&v12.cross(&dab_db)),
    ];
    (ab - one, dc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;

    const STIFF: f64 = 1.3;

    /// random (undeformed, deformed) hinges without nearly-degenerate triangles
    #[allow(clippy::type_complexity)]
    fn samples() -> Vec<([[f64; 3]; 4], [[f64; 3]; 4])> {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let mut res = vec![];
        while res.len() < 100 {
            let p_ini: [[f64; 3]; 4] =
                std::array::from_fn(|_| crate::vec3::sample_unit_cube(&mut rng));
            let p_def: [[f64; 3]; 4] =
                std::array::from_fn(|_| crate::vec3::sample_unit_cube(&mut rng));
            let [p0, p1, p2, p3] = &p_ini;
            if crate::tri3::height(p2, p3, p0) < 0.2
                || crate::tri3::height(p2, p3, p1) < 0.2
                || p2.sub(p3).norm() < 0.2
            {
                continue;
            }
            res.push((p_ini, p_def));
        }
        res
    }

    fn perturb(p: &[[f64; 3]; 4], i_node: usize, i_dim: usize, eps: f64) -> [[f64; 3]; 4] {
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
    fn test_cdc_quadratic_bending() {
        let eps = 1.0e-4;
        for (p_ini, p_def) in samples() {
            let (c, dcdp) = cdc_quadratic_bending(&p_ini, &p_def);
            for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
                let (cp, _) = cdc_quadratic_bending(&p_ini, &perturb(&p_def, j_node, j_dim, eps));
                let (cm, _) = cdc_quadratic_bending(&p_ini, &perturb(&p_def, j_node, j_dim, -eps));
                for i_dim in 0..3 {
                    let num = (cp[i_dim] - cm[i_dim]) / (2.0 * eps);
                    assert_close(num, dcdp[i_dim][j_node][j_dim]);
                }
            }
            // `|c|^2` is proportional to the energy
            let (w, _, _) = wdwddw_quadratic_bending(&p_ini, &p_def, STIFF);
            assert_close(STIFF * c.squared_norm() / 6.0, w);
        }
    }

    #[test]
    fn test_wdwddw_quadratic_bending() {
        let eps = 1.0e-4;
        for (p_ini, p_def) in samples() {
            let (_w, dw, ddw) = wdwddw_quadratic_bending(&p_ini, &p_def, STIFF);
            for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
                let pp = perturb(&p_def, j_node, j_dim, eps);
                let pm = perturb(&p_def, j_node, j_dim, -eps);
                let (wp, dwp, _) = wdwddw_quadratic_bending(&p_ini, &pp, STIFF);
                let (wm, dwm, _) = wdwddw_quadratic_bending(&p_ini, &pm, STIFF);
                assert_close((wp - wm) / (2.0 * eps), dw[j_node][j_dim]);
                for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2.0 * eps);
                    assert_close(num, ddw[i_node][j_node][i_dim + 3 * j_dim]);
                }
            }
        }
    }

    #[test]
    fn test_quadratic_bending_flat() {
        // zero energy for a rigidly transformed flat hinge, positive energy if it is folded
        let p_ini = [
            [0.3, -0.8, 0.],
            [0.6, 0.9, 0.],
            [0.1, 0.05, 0.],
            [1.1, -0.1, 0.],
        ];
        let rot = crate::vec3::to_mat3_from_axisangle_vec(&[0.3, -0.7, 0.5]);
        let p_def = p_ini.map(|p| crate::mat3_col_major::mult_vec(&rot, &p).add(&[0.2, 0.4, -0.3]));
        let (w, dw, _) = wdwddw_quadratic_bending(&p_ini, &p_def, STIFF);
        assert!(w.abs() < 1.0e-20);
        assert!(dw.iter().all(|v| v.norm() < 1.0e-10));
        let p_fold = perturb(&p_ini, 0, 2, 0.1);
        let (w, _, _) = wdwddw_quadratic_bending(&p_ini, &p_fold, STIFF);
        assert!(w > 1.0e-3);
    }

    #[test]
    fn test_dwddw_quadratic_bending_sensitivity() {
        let eps = 1.0e-5;
        for (p_ini, p_def) in samples() {
            let (dw, ddw, drdp) = dwddw_quadratic_bending_sensitivity(&p_ini, &p_def, STIFF);
            let (_, dw1, ddw1) = wdwddw_quadratic_bending(&p_ini, &p_def, STIFF);
            assert_eq!(dw, dw1);
            assert_eq!(ddw, ddw1);
            for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
                let pp = perturb(&p_ini, j_node, j_dim, eps);
                let pm = perturb(&p_ini, j_node, j_dim, -eps);
                let (_, dwp, _) = wdwddw_quadratic_bending(&pp, &p_def, STIFF);
                let (_, dwm, _) = wdwddw_quadratic_bending(&pm, &p_def, STIFF);
                for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2.0 * eps);
                    assert_close(num, drdp[i_node][j_node][i_dim + 3 * j_dim]);
                }
            }
        }
    }

    #[test]
    fn test_cdc_discrete_shell() {
        let eps = 1.0e-5;
        for (p, _) in samples() {
            let (_c, dc) = cdc_discrete_shell(&p);
            for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                let (cp, _) = cdc_discrete_shell(&perturb(&p, i_node, i_dim, eps));
                let (cm, _) = cdc_discrete_shell(&perturb(&p, i_node, i_dim, -eps));
                assert_close((cp - cm) / (2.0 * eps), dc[i_node][i_dim]);
            }
        }
    }

    #[test]
    fn test_cdc_discrete_shell_angle() {
        use std::f64::consts::PI;
        // fold the triangle `(p1, p3, p2)` around the shared edge on the x-axis
        for theta in [0., 0.3, -0.3, 0.5 * PI, 2.0, PI] {
            let p = [
                [0.3, -0.8, 0.],
                [0.6, 0.9 * f64::cos(theta), 0.9 * f64::sin(theta)],
                [0., 0., 0.],
                [1.1, 0., 0.],
            ];
            let (c, dc) = cdc_discrete_shell(&p);
            assert!((c - (theta.cos() - 1.)).abs() < 1.0e-10, "{theta} {c}");
            if theta == 0. {
                assert!(dc.iter().all(|v| v.norm() < 1.0e-10));
            }
        }
    }
}

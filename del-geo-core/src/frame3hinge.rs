//! Two consecutive 3D frames attached to the edges `(p0, p1)` and `(p1, p2)` sharing the point `p1`.
//!
//! The functions here are for the bending and twisting of a rod, which are measured by the
//! Darboux vector, i.e., the relative rotation between the two frames.
//!
//! `frame[i_axis][i_dim]` is an orthonormal frame where `frame[2]` is the direction of the edge.
//! A frame is represented by the edge and its x-axis `frame[0]`, which should be a unit vector
//! orthogonal to the edge.
//!
//! The degrees of freedom of a frame are the edge vector and the rotation around the edge.
//! When the edge vector changes, the frame follows it with the minimum rotation
//! (see [`updated_rod_frame`]). All the derivatives here are based on this parameterization.

/// frame from the two end points of an edge and the x-axis
/// * `ux` - x-axis of the frame (unit vector orthogonal to the edge)
///
/// # return
/// `(frame, length)`
pub fn frame<T>(p0: &[T; 3], p1: &[T; 3], ux: &[T; 3]) -> ([[T; 3]; 3], T)
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let z = p1.sub(p0);
    let len = z.norm();
    let uz = z.normalize();
    let uy = uz.cross(ux);
    ([*ux, uy, uz], len)
}

/// frame after the rotation around the z-axis and the movement of the edge vector
/// * `ux0` - x-axis of the frame before the update
/// * `z0` - edge vector before the update (does not need to be normalized)
/// * `dz` - change of the edge vector
/// * `dtheta` - rotation angle around the z-axis
pub fn updated_rod_frame<T>(ux0: &[T; 3], z0: &[T; 3], dz: &[T; 3], dtheta: T) -> [[T; 3]; 3]
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::Mat3ColMajor;
    use crate::vec3::Vec3;
    let uz0 = z0.normalize();
    let uz1 = z0.add(dz).normalize();
    let uy0 = uz0.cross(ux0);
    let (sin, cos) = dtheta.sin_cos();
    let ux1 = ux0.scale(cos).add(&uy0.scale(sin));
    let uy1 = uy0.scale(cos).sub(&ux0.scale(sin));
    let r_mat = crate::mat3_col_major::minimum_rotation_matrix(&uz0, &uz1);
    [r_mat.mult_vec(&ux1), r_mat.mult_vec(&uy1), uz1]
}

/// derivative of a frame w.r.t. the edge vector and the rotation around the edge
/// * `length` - length of the edge
///
/// # return
/// `(dfdv, dfdt)`
/// * `dfdv[i_axis][i_dim][j_dim]` - derivative of `frame[i_axis][i_dim]` w.r.t. the edge vector `v[j_dim]`
/// * `dfdt[i_axis][i_dim]` - derivative of `frame[i_axis][i_dim]` w.r.t. the rotation angle
#[allow(clippy::type_complexity)]
pub fn rod_frame_gradient<T>(length: T, frame: &[[T; 3]; 3]) -> ([[[T; 3]; 3]; 3], [[T; 3]; 3])
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{
        Mat3ColMajor, from_projection_onto_plane, from_scaled_outer_product,
    };
    use crate::vec3::Vec3;
    let leninv = T::one() / length;
    let dfdv = [
        from_scaled_outer_product(-leninv, &frame[2], &frame[0]).to_mat3_array_of_array(),
        from_scaled_outer_product(-leninv, &frame[2], &frame[1]).to_mat3_array_of_array(),
        from_projection_onto_plane(&frame[2])
            .scale(leninv)
            .to_mat3_array_of_array(),
    ];
    // [z^x, z^y, z^z]
    let dfdt = [frame[1], frame[0].scale(-T::one()), [T::zero(); 3]];
    (dfdv, dfdt)
}

/// add derivative of `c * dot(frma[i0_axis], frmb[i1_axis])` w.r.t. the 3 points and 2 rotations
/// * `dvdp[i_node][i_dim]` - derivative w.r.t. the points (updated)
/// * `dvdt[i_edge]` - derivative w.r.t. the rotations around the edges (updated)
/// * `(dfadp, dfadt)`, `(dfbdp, dfbdt)` - derivatives of the frames by [`rod_frame_gradient`]
#[allow(clippy::too_many_arguments)]
pub fn add_gradient_of_dot_frame_axis<T>(
    dvdp: &mut [[T; 3]; 3],
    dvdt: &mut [T; 2],
    c: T,
    i0_axis: usize,
    frma: &[[T; 3]; 3],
    dfadp: &[[[T; 3]; 3]; 3],
    dfadt: &[[T; 3]; 3],
    i1_axis: usize,
    frmb: &[[T; 3]; 3],
    dfbdp: &[[[T; 3]; 3]; 3],
    dfbdt: &[[T; 3]; 3],
) where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    dvdt[0] = dvdt[0] + c * frmb[i1_axis].dot(&dfadt[i0_axis]);
    dvdt[1] = dvdt[1] + c * frma[i0_axis].dot(&dfbdt[i1_axis]);
    let da = frmb[i1_axis]
        .mult_mat3_array_of_array(&dfadp[i0_axis])
        .scale(c);
    dvdp[0].sub_in_place(&da);
    dvdp[1].add_in_place(&da);
    let db = frma[i0_axis]
        .mult_mat3_array_of_array(&dfbdp[i1_axis])
        .scale(c);
    dvdp[1].sub_in_place(&db);
    dvdp[2].add_in_place(&db);
}

/// Darboux vector in the local coordinate of the frames
///
/// The direction of the vector is the axis of the relative rotation from the first frame to
/// the second one, and the magnitude is `tan(theta / 2)`, where `theta` is the rotation angle.
/// The first two components are bending and the last one is twist.
/// This is not divided by the length of the edges.
///
/// * `p` - positions of the three points
/// * `x` - x-axes of the two frames (unit vectors orthogonal to the edges)
pub fn local_darboux_vector_from_positions<T>(p: &[[T; 3]; 3], x: &[[T; 3]; 2]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (frma, _) = frame(&p[0], &p[1], &x[0]);
    let (frmb, _) = frame(&p[1], &p[2], &x[1]);
    let s = T::one() + frma[0].dot(&frmb[0]) + frma[1].dot(&frmb[1]) + frma[2].dot(&frmb[2]);
    std::array::from_fn(|iaxis| {
        let jaxis = (iaxis + 1) % 3;
        let kaxis = (iaxis + 2) % 3;
        (frma[kaxis].dot(&frmb[jaxis]) - frma[jaxis].dot(&frmb[kaxis])) / s
    })
}

/// Darboux vector in the local coordinate of the frames given by quaternions
///
/// This is the same quantity as [`local_darboux_vector_from_positions`].
///
/// * `q01`, `q12` - rotations from the local coordinates of the frames to the world coordinate.
///   The components are in the order of `[x, y, z, w]`.
pub fn local_darboux_vector_from_quaternions<T>(q01: &[T; 4], q12: &[T; 4]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::quaternion::Quaternion;
    let q = q01.conjugate().mult_quaternion(q12);
    [q[0] / q[3], q[1] / q[3], q[2] / q[3]]
}

/// Darboux vector in the local coordinate of the frames and its derivative
///
/// See [`local_darboux_vector_from_positions`] for the definition of the vector.
///
/// * `p` - positions of the three points
/// * `x` - x-axes of the two frames (unit vectors orthogonal to the edges)
///
/// # return
/// `(c, dcdp, dcdt)`
/// * `c` - Darboux vector
/// * `dcdp[i_axis][j_node][j_dim]` - derivative of `c[i_axis]` w.r.t. `p[j_node][j_dim]`
/// * `dcdt[i_axis][j_edge]` - derivative of `c[i_axis]` w.r.t. the rotation around the edge
#[allow(clippy::type_complexity)]
pub fn cdc_local_darboux_vector<T>(
    p: &[[T; 3]; 3],
    x: &[[T; 3]; 2],
) -> ([T; 3], [[[T; 3]; 3]; 3], [[T; 2]; 3])
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let one = T::one();
    let (frma, lena) = frame(&p[0], &p[1], &x[0]);
    let (frmb, lenb) = frame(&p[1], &p[2], &x[1]);
    let (dfadp, dfadt) = rod_frame_gradient(lena, &frma);
    let (dfbdp, dfbdt) = rod_frame_gradient(lenb, &frmb);
    // sum of `coeff * dot(frma[i], frmb[j])` and its derivative
    let sum_dot = |terms: &[(T, usize, usize)]| {
        let mut v = zero;
        let mut dvdp = [[zero; 3]; 3];
        let mut dvdt = [zero; 2];
        for &(coeff, i, j) in terms {
            v = v + coeff * frma[i].dot(&frmb[j]);
            add_gradient_of_dot_frame_axis(
                &mut dvdp, &mut dvdt, coeff, i, &frma, &dfadp, &dfadt, j, &frmb, &dfbdp, &dfbdt,
            );
        }
        (v, dvdp, dvdt)
    };
    let (trace, dsdp, dsdt) = sum_dot(&[(one, 0, 0), (one, 1, 1), (one, 2, 2)]);
    let s = one + trace;
    let mut c = [zero; 3];
    let mut dcdp = [[[zero; 3]; 3]; 3];
    let mut dcdt = [[zero; 2]; 3];
    for iaxis in 0..3 {
        let jaxis = (iaxis + 1) % 3;
        let kaxis = (iaxis + 2) % 3;
        let (u, dudp, dudt) = sum_dot(&[(one, kaxis, jaxis), (-one, jaxis, kaxis)]);
        c[iaxis] = u / s;
        let t0 = one / s;
        let t1 = -u / (s * s);
        dcdp[iaxis] = std::array::from_fn(|i| dudp[i].scale(t0).add(&dsdp[i].scale(t1)));
        dcdt[iaxis] = std::array::from_fn(|i| dudt[i] * t0 + dsdt[i] * t1);
    }
    (c, dcdp, dcdt)
}

/// elastic energy of bending and twisting at a hinge, its gradient and approximated hessian
///
/// `w = 0.5 * \sum_i stiff_bendtwist[i] * (darboux[i] - darboux_ini[i])^2`
///
/// The hessian ignores the 2nd derivative of the Darboux vector (i.e., Gauss-Newton),
/// so it is always positive semi-definite.
///
/// The four DoFs of a node are `[x, y, z, theta]`, where `theta` is the rotation around the edge
/// starting from the node. There is no such edge for the last node, so its `theta` has no effect.
///
/// * `p` - positions of the three points
/// * `x` - x-axes of the two frames (unit vectors orthogonal to the edges)
/// * `stiff_bendtwist` - stiffness of the bending (the first two) and the twisting (the last)
/// * `darboux_ini` - Darboux vector at rest, see [`local_darboux_vector_from_positions`]
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dof]`
/// * `ddw[i_node][j_node]` - column-major 4x4 matrix
#[allow(clippy::type_complexity)]
pub fn wdwddw_bendtwist<T>(
    p: &[[T; 3]; 3],
    x: &[[T; 3]; 2],
    stiff_bendtwist: &[T; 3],
    darboux_ini: &[T; 3],
) -> (T, [[T; 4]; 3], [[[T; 16]; 3]; 3])
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let half = T::one() / (T::one() + T::one());
    let (c, dcdp, dcdt) = cdc_local_darboux_vector(p, x);
    let mut w = zero;
    let mut dw = [[zero; 4]; 3];
    let mut ddw = [[[zero; 16]; 3]; 3];
    for i_axis in 0..3 {
        let stiff = stiff_bendtwist[i_axis];
        let r = c[i_axis] - darboux_ini[i_axis];
        // derivative w.r.t. the four DoFs. There is no frame on the last node
        let [d0, d1, d2] = dcdp[i_axis];
        let [t0, t1] = dcdt[i_axis];
        let dc = [
            [d0[0], d0[1], d0[2], t0],
            [d1[0], d1[1], d1[2], t1],
            [d2[0], d2[1], d2[2], zero],
        ];
        w = w + half * stiff * r * r;
        for (i_node, i_dof) in itertools::iproduct!(0..3, 0..4) {
            let a = stiff * dc[i_node][i_dof];
            dw[i_node][i_dof] = dw[i_node][i_dof] + a * r;
            for (j_node, j_dof) in itertools::iproduct!(0..3, 0..4) {
                let v = &mut ddw[i_node][j_node][i_dof + 4 * j_dof];
                *v = *v + a * dc[j_node][j_dof];
            }
        }
    }
    (w, dw, ddw)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::Vec3;
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaChaRng;

    /// three points and x-axes of the frames that are not nearly folded or degenerate
    fn sample_hinge(rng: &mut ChaChaRng) -> ([[f64; 3]; 3], [[f64; 3]; 2]) {
        loop {
            let p: [[f64; 3]; 3] =
                std::array::from_fn(|_| crate::ndc::sample_inside_uniformly(rng));
            let e = [p[1].sub(&p[0]), p[2].sub(&p[1])];
            if e[0].norm() < 0.01
                || e[1].norm() < 0.01
                || crate::tri3::angle(&p[0], &p[1], &p[2]) < 0.3
            {
                continue;
            }
            let x = e.map(|e| {
                let x: [f64; 3] = std::array::from_fn(|_| rng.random());
                crate::vec3::orthogonalize(&e, &x).normalize()
            });
            return (p, x);
        }
    }

    #[test]
    fn test_rod_frame_gradient() {
        let mut rng = ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-5f64;
        for _itr in 0..50 {
            let len = rng.random::<f64>() + 0.1;
            let frm = {
                let ez =
                    crate::sphere::sample_surface_uniform::<f64>(&[rng.random(), rng.random()]);
                let (ex, ey) = crate::vec3::basis_xy_from_basis_z(&ez);
                [ex, ey, ez]
            };
            let dv: [f64; 3] = crate::ndc::sample_inside_uniformly(&mut rng);
            let dt = 2.0 * rng.random::<f64>() - 1.0;
            let (dfdv, dfdt) = rod_frame_gradient(len, &frm);
            let z = frm[2].scale(len);
            let frm_p = updated_rod_frame(&frm[0], &z, &dv.scale(eps), dt * eps);
            let frm_m = updated_rod_frame(&frm[0], &z, &dv.scale(-eps), -dt * eps);
            for (i_axis, i_dim) in itertools::iproduct!(0..3, 0..3) {
                let num = (frm_p[i_axis][i_dim] - frm_m[i_axis][i_dim]) * 0.5 / eps;
                let ana = dfdv[i_axis][i_dim].dot(&dv) + dfdt[i_axis][i_dim] * dt;
                assert!((num - ana).abs() < 1.0e-6 * (1. + ana.abs()), "{num} {ana}");
            }
        }
    }

    #[test]
    fn test_updated_rod_frame() {
        let mut rng = ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let (p, x) = sample_hinge(&mut rng);
            let (z0, z1) = (p[1].sub(&p[0]), p[2].sub(&p[1]));
            // finite (i.e., not small) movement
            let dt = rng.random::<f64>();
            let frm = updated_rod_frame(&x[0], &z0, &z1.sub(&z0), dt);
            assert!(frm[2].sub(&z1.normalize()).norm() < 1.0e-10);
            for (i, j) in itertools::iproduct!(0..3, 0..3) {
                let delta = if i == j { 1. } else { 0. };
                assert!((frm[i].dot(&frm[j]) - delta).abs() < 1.0e-10);
            }
            assert!(frm[0].cross(&frm[1]).sub(&frm[2]).norm() < 1.0e-10);
        }
    }

    #[test]
    fn test_cdc_local_darboux_vector() {
        let mut rng = ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-4;
        for _itr in 0..100 {
            let (p, x) = sample_hinge(&mut rng);
            let (c, dcdp, dcdt) = cdc_local_darboux_vector(&p, &x);
            let c1 = local_darboux_vector_from_positions(&p, &x);
            assert!(c.sub(&c1).norm() < 1.0e-10 * (1. + c.norm()));
            let dp: [[f64; 3]; 3] =
                std::array::from_fn(|_| crate::ndc::sample_inside_uniformly(&mut rng));
            let dt: [f64; 2] = std::array::from_fn(|_| 2.0 * rng.random::<f64>() - 1.0);
            let perturbed = |eps: f64| {
                let q: [[f64; 3]; 3] = std::array::from_fn(|i| p[i].add(&dp[i].scale(eps)));
                let y: [[f64; 3]; 2] = std::array::from_fn(|i| {
                    let z = p[i + 1].sub(&p[i]);
                    let dz = dp[i + 1].sub(&dp[i]).scale(eps);
                    updated_rod_frame(&x[i], &z, &dz, dt[i] * eps)[0]
                });
                local_darboux_vector_from_positions(&q, &y)
            };
            let (cp, cm) = (perturbed(eps), perturbed(-eps));
            for i in 0..3 {
                let num = (cp[i] - cm[i]) * 0.5 / eps;
                let ana = (0..3).map(|j| dcdp[i][j].dot(&dp[j])).sum::<f64>()
                    + dcdt[i][0] * dt[0]
                    + dcdt[i][1] * dt[1];
                let err = (num - ana).abs() / (num.abs() + ana.abs() + 1.0);
                assert!(err < 5.0e-5, "{num} {ana} {err}");
            }
        }
    }

    #[test]
    fn test_wdwddw_bendtwist() {
        let mut rng = ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-5;
        let stiff = [0.7, 1.1, 1.9];
        for _itr in 0..100 {
            let (p, x) = sample_hinge(&mut rng);
            let c = local_darboux_vector_from_positions(&p, &x);
            if c.norm() > 50. {
                // the finite difference is inaccurate when the relative rotation is near 180 degrees
                continue;
            }
            let dof: [[f64; 4]; 3] =
                std::array::from_fn(|_| std::array::from_fn(|_| 2. * rng.random::<f64>() - 1.));
            let perturbed = |eps: f64, darboux_ini: &[f64; 3]| {
                let d = dof.map(|d| [d[0], d[1], d[2]].scale(eps));
                let q: [[f64; 3]; 3] = std::array::from_fn(|i| p[i].add(&d[i]));
                let y: [[f64; 3]; 2] = std::array::from_fn(|i| {
                    let z = p[i + 1].sub(&p[i]);
                    updated_rod_frame(&x[i], &z, &d[i + 1].sub(&d[i]), dof[i][3] * eps)[0]
                });
                wdwddw_bendtwist(&q, &y, &stiff, darboux_ini)
            };
            // gradient
            let darboux_ini = c.add(&[0.1, -0.2, 0.3]);
            let (w, dw, _) = wdwddw_bendtwist(&p, &x, &stiff, &darboux_ini);
            let w_ana = 0.5 * (0.7 * 0.01 + 1.1 * 0.04 + 1.9 * 0.09);
            assert!((w - w_ana).abs() < 1.0e-10 * (1. + c.norm()));
            let num =
                (perturbed(eps, &darboux_ini).0 - perturbed(-eps, &darboux_ini).0) / (2. * eps);
            let ana: f64 = (0..3).map(|i| crate::vecn::dot(&dw[i], &dof[i])).sum();
            let err = (num - ana).abs() / (num.abs() + ana.abs() + 1.0);
            assert!(err < 5.0e-5, "{num} {ana} {err}");
            // hessian, which is exact at the rest shape
            let (_, _, ddw) = wdwddw_bendtwist(&p, &x, &stiff, &c);
            let (_, dwp, _) = perturbed(eps, &c);
            let (_, dwm, _) = perturbed(-eps, &c);
            for (i_node, i_dof) in itertools::iproduct!(0..3, 0..4) {
                let num = (dwp[i_node][i_dof] - dwm[i_node][i_dof]) / (2. * eps);
                let ana: f64 = itertools::iproduct!(0..3, 0..4)
                    .map(|(j_node, j_dof)| {
                        let a = ddw[i_node][j_node][i_dof + 4 * j_dof];
                        let b = ddw[j_node][i_node][j_dof + 4 * i_dof];
                        assert!((a - b).abs() < 1.0e-12 * (1. + a.abs()), "{a} {b}");
                        a * dof[j_node][j_dof]
                    })
                    .sum();
                let err = (num - ana).abs() / (num.abs() + ana.abs() + 1.0);
                assert!(err < 5.0e-5, "{num} {ana} {err}");
            }
        }
    }

    #[test]
    fn test_local_darboux_vector_from_quaternions() {
        use crate::quaternion::Quaternion;
        let mut rng = ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let q: [[f64; 4]; 2] = std::array::from_fn(|_| {
                std::array::from_fn(|_| 2. * rng.random::<f64>() - 1.).normalized()
            });
            let c0 = local_darboux_vector_from_quaternions(&q[0], &q[1]);
            let r = q.map(|q| q.to_mat3_col_major());
            let x = r.map(|r| [r[0], r[1], r[2]]);
            let z = r.map(|r| [r[6], r[7], r[8]]);
            let p1 = [0.1, 0.2, 0.3];
            let p = [p1.sub(&z[0].scale(0.7)), p1, p1.add(&z[1].scale(1.3))];
            let c1 = local_darboux_vector_from_positions(&p, &x);
            // the error is large when the relative rotation is near 180 degrees
            let tol = 1.0e-10 * (1. + c0.squared_norm());
            assert!(c0.sub(&c1).norm() < tol * (1. + c0.norm()), "{c0:?} {c1:?}");
        }
    }

    /// pure twist
    #[test]
    fn test_twist() {
        let p = [[0., 0., 0.], [0., 0., 1.], [0., 0., 3f64]];
        for theta in [0f64, 0.3, -0.3, 1.5, 3.0] {
            let x = [[1., 0., 0.], [theta.cos(), theta.sin(), 0.]];
            let c = local_darboux_vector_from_positions(&p, &x);
            let tan = (theta * 0.5).tan();
            assert!(c.sub(&[0., 0., tan]).norm() < 1.0e-10 * (1. + tan.abs()));
        }
    }

    /// pure bending should be the same as the one without the frame
    #[test]
    fn test_bending() {
        let mut rng = ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let (p, x) = sample_hinge(&mut rng);
            let (z0, z1) = (p[1].sub(&p[0]), p[2].sub(&p[1]));
            let x1 = updated_rod_frame(&x[0], &z0, &z1.sub(&z0), 0.)[0];
            let c = local_darboux_vector_from_positions(&p, &[x[0], x1]);
            assert!(c[2].abs() < 1.0e-10 * (1. + c.squared_norm()));
            let (frm, _) = frame(&p[0], &p[1], &x[0]);
            let c = crate::vec3::add_three(
                &frm[0].scale(c[0]),
                &frm[1].scale(c[1]),
                &frm[2].scale(c[2]),
            );
            let (c1, _) = crate::edge3hinge::cdc_straight_bending(&p);
            assert!(c.sub(&c1).norm() < 1.0e-8 * (1. + c1.squared_norm()));
        }
    }
}

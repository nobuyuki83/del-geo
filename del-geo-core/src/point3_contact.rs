//! Contact and friction potentials for the point-triangle and edge-edge pairs in 3D in
//! Incremental Potential Contact [Li et al. 2020].
//!
//! A pair is given by the positions of four nodes `node2xyz` and the coefficients `node2coeff`,
//! where the vector between the nearest points is `sum_i node2coeff[i] * node2xyz[i]`.
//!
//! Test: cargo test -p del-geo-core point3_contact

/// coefficients of the nearest points between a point and a triangle
///
/// * `node2xyz` - the point followed by the three vertices of the triangle
pub fn node2coeff_point_tri<T>(node2xyz: &[[T; 3]; 4]) -> [T; 4]
where
    T: num_traits::Float + std::fmt::Debug,
{
    let [p, q0, q1, q2] = node2xyz;
    let (_, r0, r1) = crate::tri3::nearest_to_point3(q0, q1, q2, p);
    let one = T::one();
    [one, -r0, -r1, r0 + r1 - one]
}

/// coefficients of the nearest points between two edges
///
/// * `node2xyz` - the two ends of the first edge followed by those of the second edge
pub fn node2coeff_edge_edge<T>(node2xyz: &[[T; 3]; 4]) -> [T; 4]
where
    T: num_traits::Float,
{
    let [a0, a1, b0, b1] = node2xyz;
    let [_, ra, rb] = crate::edge3::nearest_to_edge3_accurate(a0, a1, b0, b1);
    let one = T::one();
    [one - ra, ra, rb - one, -rb]
}

/// weighted sum of the nodes, e.g., the vector between the nearest points
pub fn relative_vector<T>(node2xyz: &[[T; 3]; 4], node2coeff: &[T; 4]) -> [T; 3]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i_dim| {
        std::iter::zip(node2xyz, node2coeff).fold(T::zero(), |sum, (p, &c)| sum + p[i_dim] * c)
    })
}

/// Barrier potential that keeps a pair away from each other
///
/// The energy is `-stiff * (d - dhat)^2 * ln(d / dhat)` if `d < dhat`, where `d` is the distance.
///
/// * `SPLIT` - the nodes `0..SPLIT` belong to one side of the pair, and `SPLIT..4` to the other.
///   One for point-triangle and two for edge-edge
/// * `node2coeff` - coefficients of the nearest points for `node2xyz`
///   (see [`node2coeff_point_tri`] and [`node2coeff_edge_edge`])
/// * `dhat` - distance where the contact force starts
/// * `stiff` - stiffness of the barrier
/// * `is_spd_projection` - if `true`, the negative eigenvalues of the hessian are clamped to zero
///
/// # return
/// `(w, dw, ddw)` where `ddw[i_node][j_node]` is a column-major 3x3 matrix.
/// `None` if the pair is farther than `dhat`, where the energy is zero.
/// The energy is infinite if the distance is zero.
///
/// The gradient is discontinuous where two edges are parallel, because the mollifier in the
/// original paper is not included. The change of the nearest points is ignored in the hessian for
/// almost parallel edges.
#[allow(clippy::type_complexity)]
pub fn wdwddw_barrier<T, const SPLIT: usize>(
    node2xyz: &[[T; 3]; 4],
    node2coeff: &[T; 4],
    dhat: T,
    stiff: T,
    is_spd_projection: bool,
) -> Option<(T, [[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let v = relative_vector(node2xyz, node2coeff);
    let d = v.norm();
    if d >= dhat {
        return None;
    }
    if d <= zero {
        return Some((T::infinity(), [[zero; 3]; 4], [[[zero; 9]; 4]; 4]));
    }
    let n = v.scale(one / d);
    let (s, ln) = (d - dhat, (d / dhat).ln());
    let w = -stiff * s * s * ln;
    let dw = -stiff * s * (two * ln + s / d);
    let ddw = -stiff * (two * ln + two * two * s / d - s * s / (d * d));
    // Hessian of `0.5 * d^2` is `I * c * c^T - sum_a m_a * m_a^T`, where the second term is for the
    // change of the nearest points. A nearest point moves between the nodes with non-zero
    // coefficients in the same side. `dcoeff` is the change of the coefficients for the motion.
    let mut dcoeffs = [[zero; 4]; 2];
    let mut num_dcoeff = 0;
    for side in [0..SPLIT, SPLIT..4] {
        let mut actives = side.filter(|&i| node2coeff[i] != zero);
        let Some(i0) = actives.next() else { continue };
        for i1 in actives {
            dcoeffs[num_dcoeff][i0] = -one;
            dcoeffs[num_dcoeff][i1] = one;
            num_dcoeff += 1;
        }
    }
    // make the motions of the nearest points orthonormal
    let mut modes = [[[zero; 3]; 4]; 2];
    let mut tangents = [[zero; 3]; 2];
    let mut num_mode = 0;
    for mut dcoeff in dcoeffs.into_iter().take(num_dcoeff) {
        let mut t = relative_vector(node2xyz, &dcoeff);
        let len0 = t.norm();
        if num_mode == 1 {
            let dot = t.dot(&tangents[0]);
            t = t.sub(&tangents[0].scale(dot));
            dcoeff = std::array::from_fn(|i| dcoeff[i] - dcoeffs[0][i] * dot);
        }
        let len = t.norm();
        if len <= len0 * T::from(1.0e-3).unwrap() {
            continue; // almost parallel edges
        }
        let t = t.scale(one / len);
        let dcoeff = dcoeff.map(|c| c / len);
        modes[num_mode] = std::array::from_fn(|i| t.scale(node2coeff[i]).add(&v.scale(dcoeff[i])));
        tangents[num_mode] = t;
        dcoeffs[num_mode] = dcoeff;
        num_mode += 1;
    }
    let mut hess = [zero; 144];
    for (j_node, j_dim, i_node, i_dim) in itertools::iproduct!(0..4, 0..3, 0..4, 0..3) {
        let cc = node2coeff[i_node] * node2coeff[j_node];
        let nn = n[i_dim] * n[j_dim];
        let id = if i_dim == j_dim { one } else { zero };
        let mm = modes[..num_mode]
            .iter()
            .fold(zero, |sum, m| sum + m[i_node][i_dim] * m[j_node][j_dim]);
        hess[(i_node * 3 + i_dim) + 12 * (j_node * 3 + j_dim)] =
            ddw * cc * nn + dw / d * (cc * (id - nn) - mm);
    }
    if is_spd_projection {
        hess = crate::matn_col_major::spd_projection::<T, 12, 144>(&hess);
    }
    let ddw = std::array::from_fn(|i_node| {
        std::array::from_fn(|j_node| {
            std::array::from_fn(|ij| hess[(i_node * 3 + ij % 3) + 12 * (j_node * 3 + ij / 3)])
        })
    });
    Some((w, node2coeff.map(|c| n.scale(dw * c)), ddw))
}

/// smoothed Coulomb friction potential for the displacement in a time step
///
/// The friction force is `friction * force_normal` against the sliding direction if the tangential
/// displacement is larger than `eps`. It decreases smoothly to zero below `eps`.
/// See [`crate::point2_contact::wdwddw_friction`] for the 2D version.
///
/// * `disp` - relative displacement at the contact point in the time step
/// * `normal` - unit normal of the contact (fixed during the minimization)
/// * `force_normal` - magnitude of the contact force (fixed during the minimization)
/// * `friction` - friction coefficient
/// * `eps` - tangential displacement where the friction reaches the Coulomb limit
///
/// # return
/// `(w, dw, ddw)` where `ddw` is a column-major 3x3 matrix, which is always positive semi-definite
pub fn wdwddw_friction<T>(
    disp: &[T; 3],
    normal: &[T; 3],
    force_normal: T,
    friction: T,
    eps: T,
) -> (T, [T; 3], [T; 9])
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let three = two + one;
    let u = disp.sub(&normal.scale(disp.dot(normal)));
    let l = u.norm();
    let y = l / eps;
    // `f` is the function of `l`, and `df_l` is `df / l`
    let (f, df_l, ddf) = if y < one {
        (
            eps * (y * y - y * y * y / three + one / three),
            (two - y) / eps,
            two * (one - y) / eps,
        )
    } else {
        (l, one / l, zero)
    };
    let c = friction * force_normal;
    let t = if l > zero {
        u.scale(one / l)
    } else {
        [zero; 3]
    };
    let ddw = std::array::from_fn(|ij| {
        let (i, j) = (ij % 3, ij / 3);
        let id = if i == j { one } else { zero };
        c * (df_l * (id - normal[i] * normal[j]) + (ddf - df_l) * t[i] * t[j])
    });
    (c * f, u.scale(c * df_l), ddw)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::Vec3;
    use rand::RngExt;
    use rand::SeedableRng;

    fn check_barrier<const SPLIT: usize>(nearest: fn(&[[f64; 3]; 4]) -> [f64; 4]) {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let (dhat, stiff, eps) = (0.6f64, 2.0, 1.0e-6);
        let eval = |x: &[[f64; 3]; 4], is_spd: bool| {
            wdwddw_barrier::<f64, SPLIT>(x, &nearest(x), dhat, stiff, is_spd)
        };
        let (mut num_near, mut num_far, mut num_indefinite) = (0, 0, 0);
        for _ in 0..300 {
            let x: [[f64; 3]; 4] = std::array::from_fn(|_| std::array::from_fn(|_| rng.random()));
            let coeff = nearest(&x);
            assert!(coeff.iter().sum::<f64>().abs() < 1.0e-10);
            let dist = relative_vector(&x, &coeff).norm();
            let sin = {
                let (a, b) = (x[1].sub(&x[0]), x[3].sub(&x[2]));
                a.cross(&b).norm() / (a.norm() * b.norm())
            };
            // the hessian is not continuous where the nearest points switch
            let is_switching = coeff.iter().any(|&c| c != 0. && c.abs() < 1.0e-3);
            let is_parallel = SPLIT == 2 && sin < 0.1;
            if dist < 0.1 || (dist - dhat).abs() < 1.0e-3 || is_switching || is_parallel {
                continue;
            }
            let Some((w, dw, ddw)) = eval(&x, false) else {
                assert!(dist > dhat);
                num_far += 1;
                continue;
            };
            num_near += 1;
            assert!(w > 0.);
            for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
                let (mut xp, mut xm) = (x, x);
                xp[j_node][j_dim] += eps;
                xm[j_node][j_dim] -= eps;
                let (wp, dwp, _) = eval(&xp, false).unwrap();
                let (wm, dwm, _) = eval(&xm, false).unwrap();
                let (num, ana) = ((wp - wm) / (2. * eps), dw[j_node][j_dim]);
                assert!((num - ana).abs() < 1.0e-5 * (1. + ana.abs()), "{num} {ana}");
                for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                    let ana = ddw[i_node][j_node][i_dim + 3 * j_dim];
                    assert!((num - ana).abs() < 1.0e-3 * (1. + ana.abs()), "{num} {ana}");
                }
            }
            let (_, _, ddw_spd) = eval(&x, true).unwrap();
            for _ in 0..50 {
                let y: [[f64; 3]; 4] =
                    std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1.0..1.)));
                let yay = |a: &[[[f64; 9]; 4]; 4]| -> f64 {
                    itertools::iproduct!(0..4, 0..4)
                        .map(|(i, j)| y[i].dot(&crate::mat3_col_major::mult_vec(&a[i][j], &y[j])))
                        .sum()
                };
                assert!(yay(&ddw_spd) > -1.0e-8);
                assert!(yay(&ddw_spd) > yay(&ddw) - 1.0e-8);
                num_indefinite += (yay(&ddw) < 0.) as usize;
            }
        }
        assert!(num_near > 50 && num_far > 5, "{num_near} {num_far}");
        assert!(num_indefinite > 0);
    }

    #[test]
    fn test_wdwddw_barrier() {
        check_barrier::<1>(node2coeff_point_tri);
        check_barrier::<2>(node2coeff_edge_edge);
        // parallel edges
        let x = [[0., 0., 0.], [1., 0., 0.], [0.2, 0.1, 0.], [0.8, 0.1, 0.]];
        let coeff = node2coeff_edge_edge(&x);
        let (_, _, ddw) = wdwddw_barrier::<f64, 2>(&x, &coeff, 0.6, 2., true).unwrap();
        assert!(
            ddw.as_flattened()
                .as_flattened()
                .iter()
                .all(|v| v.is_finite())
        );
    }

    #[test]
    fn test_wdwddw_friction() {
        let normal = [0.6f64, 0., 0.8];
        let (force, friction, step, eps) = (3.0, 0.5, 0.1, 1.0e-6);
        let eval = |u: &[f64; 3]| wdwddw_friction(u, &normal, force, friction, step);
        for disp in [
            [0.03, 0.01, 0.02],
            [0., 0., 0.05],
            [0.3, -0.1, 0.2],
            [-0.2, 0.5, 0.],
        ] {
            let (_, dw, ddw) = eval(&disp);
            assert!(dw.dot(&normal).abs() < 1.0e-10);
            assert!(dw.dot(&disp) > 0.);
            assert!(dw.norm() < force * friction + 1.0e-10);
            for j in 0..3 {
                let (mut up, mut um) = (disp, disp);
                up[j] += eps;
                um[j] -= eps;
                let ((wp, dwp, _), (wm, dwm, _)) = (eval(&up), eval(&um));
                assert!(((wp - wm) / (2. * eps) - dw[j]).abs() < 1.0e-6);
                for i in 0..3 {
                    let num = (dwp[i] - dwm[i]) / (2. * eps);
                    assert!((num - ddw[i + 3 * j]).abs() < 1.0e-5);
                }
            }
        }
        // no displacement
        let (_, dw, ddw) = eval(&[0.; 3]);
        assert_eq!(dw, [0.; 3]);
        assert!(ddw.iter().all(|v| v.is_finite()));
        // Coulomb limit
        let (_, dw, _) = eval(&[0., 1., 0.]);
        assert!((dw.norm() - force * friction).abs() < 1.0e-10);
    }
}

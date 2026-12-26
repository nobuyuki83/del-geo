//! Contact and friction potentials of a 2D point against a rigid floor.
//!
//! These are the barrier and the lagged friction potentials of the Incremental Potential Contact
//! [Li et al. 2020].
//!
//! Test: cargo test -p del-geo-core point2_contact

/// distance from a point inside a circle to the circle, and the unit normal pointing to the center
///
/// The distance is negative if the point is outside the circle.
/// The point must not coincide with the center.
pub fn distance_normal_inside_circle<T>(p: &[T; 2], center: &[T; 2], rad: T) -> (T, [T; 2])
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let d = center.sub(p);
    let r = d.norm();
    (rad - r, d.scale(T::one() / r))
}

/// barrier potential that keeps a point inside a circle, i.e., on a concave circular floor
///
/// The energy is `-stiff * (d - dhat)^2 * ln(d / dhat)` if `d < dhat` and zero otherwise,
/// where `d` is the distance to the circle. The magnitude of the contact force is `|dw|`.
///
/// * `dhat` - distance where the contact force starts. It needs to be smaller than `rad`
/// * `stiff` - stiffness of the barrier
///
/// # return
/// `(w, dw, ddw)` where `ddw` is a column-major 2x2 matrix, which is always positive semi-definite.
/// `None` if the point is not inside the circle, where the energy is infinite
#[allow(clippy::type_complexity)]
pub fn wdwddw_barrier_inside_circle<T>(
    p: &[T; 2],
    center: &[T; 2],
    rad: T,
    dhat: T,
    stiff: T,
) -> Option<(T, [T; 2], [T; 4])>
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let two = T::one() + T::one();
    let (d, n) = distance_normal_inside_circle(p, center, rad);
    if d >= dhat {
        return Some((zero, [zero; 2], [zero; 4]));
    }
    if d.is_nan() || d <= zero {
        return None;
    }
    let (s, ln) = (d - dhat, (d / dhat).ln());
    let b = -stiff * s * s * ln;
    let db = -stiff * s * (two * ln + s / d);
    let ddb = -stiff * (two * ln + two * two * s / d - s * s / (d * d));
    // `grad d = n` and `hess d = -t * t^T / r` where `r` is the distance from the center
    let t = [-n[1], n[0]];
    let k = -db / (rad - d);
    let ddw = std::array::from_fn(|ij| {
        let (i, j) = (ij % 2, ij / 2);
        ddb * n[i] * n[j] + k * t[i] * t[j]
    });
    Some((b, [db * n[0], db * n[1]], ddw))
}

/// smoothed Coulomb friction potential for the displacement in a time step
///
/// The friction force is `friction * force_normal` against the sliding direction if the tangential
/// displacement is larger than `eps`. It decreases smoothly to zero below `eps`.
///
/// * `disp` - displacement of the point relative to the floor in the time step
/// * `normal` - unit normal of the floor (fixed during the minimization)
/// * `force_normal` - magnitude of the contact force (fixed during the minimization)
/// * `friction` - friction coefficient
/// * `eps` - tangential displacement where the friction reaches the Coulomb limit
///
/// # return
/// `(w, dw, ddw)` where `ddw` is a column-major 2x2 matrix, which is always positive semi-definite
pub fn wdwddw_friction<T>(
    disp: &[T; 2],
    normal: &[T; 2],
    force_normal: T,
    friction: T,
    eps: T,
) -> (T, [T; 2], [T; 4])
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let three = two + one;
    let t = [-normal[1], normal[0]];
    let u = disp[0] * t[0] + disp[1] * t[1];
    let y = u.abs() / eps;
    let (f, df, ddf) = if y < one {
        (
            eps * (y * y - y * y * y / three + one / three),
            (two - y) * u / eps,
            two * (one - y) / eps,
        )
    } else {
        (u.abs(), u.signum(), zero)
    };
    let c = friction * force_normal;
    let ddw = std::array::from_fn(|ij| c * ddf * t[ij % 2] * t[ij / 2]);
    (c * f, [c * df * t[0], c * df * t[1]], ddw)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// compare the derivatives with the central difference
    fn check_derivatives(p: &[f64; 2], eval: impl Fn(&[f64; 2]) -> (f64, [f64; 2], [f64; 4])) {
        let eps = 1.0e-6;
        let (_, dw, ddw) = eval(p);
        for j in 0..2 {
            let (mut pp, mut pm) = (*p, *p);
            pp[j] += eps;
            pm[j] -= eps;
            let (wp, dwp, _) = eval(&pp);
            let (wm, dwm, _) = eval(&pm);
            let dw_num = (wp - wm) / (2. * eps);
            assert!((dw[j] - dw_num).abs() < 1.0e-6, "{} {dw_num}", dw[j]);
            for i in 0..2 {
                let ddw_num = (dwp[i] - dwm[i]) / (2. * eps);
                let ddw_ana = ddw[i + 2 * j];
                assert!((ddw_ana - ddw_num).abs() < 1.0e-5, "{ddw_ana} {ddw_num}");
            }
        }
    }

    #[test]
    fn test_wdwddw_barrier_inside_circle() {
        let (center, rad, dhat, stiff) = ([0.3, -0.2], 1.5, 0.4, 2.0);
        let eval = |p: &[f64; 2]| wdwddw_barrier_inside_circle(p, &center, rad, dhat, stiff);
        for (r, ang) in itertools::iproduct!([0.5, 1.15, 1.3, 1.45], [0.4f64, 2.0, 4.0]) {
            let p = [center[0] + r * ang.cos(), center[1] + r * ang.sin()];
            check_derivatives(&p, |p| eval(p).unwrap());
            let (w, dw, ddw) = eval(&p).unwrap();
            assert_eq!(w > 0., rad - r < dhat);
            // the force `-dw` pushes the point toward the center
            assert!(dw[0] * (p[0] - center[0]) + dw[1] * (p[1] - center[1]) >= 0.);
            assert!(ddw[0] + ddw[3] >= 0. && ddw[0] * ddw[3] - ddw[1] * ddw[2] >= -1.0e-10);
        }
        assert!(eval(&[center[0] + 1.6, center[1]]).is_none());
    }

    #[test]
    fn test_wdwddw_friction() {
        let normal = [0.6, 0.8];
        let (force_normal, friction, eps) = (3.0, 0.5, 0.1);
        let eval = |u: &[f64; 2]| wdwddw_friction(u, &normal, force_normal, friction, eps);
        for disp in [[0.03, 0.01], [-0.05, 0.02], [0.3, -0.1], [-0.2, 0.5]] {
            check_derivatives(&disp, eval);
            let (_, dw, _) = eval(&disp);
            assert!((dw[0] * normal[0] + dw[1] * normal[1]).abs() < 1.0e-10);
            assert!(dw[0] * disp[0] + dw[1] * disp[1] > 0.);
            let force = dw[0].hypot(dw[1]);
            assert!(force <= force_normal * friction + 1.0e-10);
        }
        // Coulomb limit
        let (_, dw, _) = eval(&[0.8, -0.6]);
        assert!((dw[0].hypot(dw[1]) - force_normal * friction).abs() < 1.0e-10);
    }
}

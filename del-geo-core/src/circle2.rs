//! Circle geometry and the Incremental Potential Contact barrier [Li et al. 2020].

/// distance from a point inside a circle to the circle, and the unit normal pointing to the center
///
/// The distance is negative if the point is outside the circle.
/// The point must not coincide with the center.
pub fn distance_normal_inside<T>(p: &[T; 2], center: &[T; 2], rad: T) -> (T, [T; 2])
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
pub fn wdwddw_barrier_inside<T>(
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
    let (d, n) = distance_normal_inside(p, center, rad);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::point2_contact::tests::check_derivatives;

    #[test]
    fn test_wdwddw_barrier_inside() {
        let (center, rad, dhat, stiff) = ([0.3, -0.2], 1.5, 0.4, 2.0);
        let eval = |p: &[f64; 2]| wdwddw_barrier_inside(p, &center, rad, dhat, stiff);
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
}

//! Methods for sphere.
//! The sphere is represented as `(radius: Real, center: &[Real;3])`

pub fn intersection_ray<T>(rad: T, center: &[T; 3], ray_src: &[T; 3], ray_dir: &[T; 3]) -> Option<T>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    // Solve t^2*d.d + 2*t*(o-p).d + (o-p).(o-p)-R^2 = 0
    let op = ray_src.sub(center);
    let a = ray_dir.dot(ray_dir);
    let b = op.dot(ray_dir);
    let c = op.dot(&op) - rad * rad;
    let det: T = b * b - c * a;
    if det < T::zero() {
        None
    } else {
        let det = det.sqrt();
        if -b - det >= T::zero() {
            return Some((-b - det) / a);
        } else if -b + det >= T::zero() {
            return Some((-b + det) / a);
        }
        None
    }
}

/// Returns whether the closed segment from `p0` to `p1` touches or lies partly
/// or entirely inside the sphere. A zero-length segment is treated as a point.
pub fn is_intersect_edge3<T>(rad: T, center: &[T; 3], p0: &[T; 3], p1: &[T; 3]) -> bool
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let dir = p1.sub(p0);
    let len2 = dir.squared_norm();
    let t = if len2 > T::zero() {
        (center.sub(p0).dot(&dir) / len2).clamp(T::zero(), T::one())
    } else {
        T::zero()
    };
    p0.add(&dir.scale(t)).sub(center).norm() <= rad
}

#[test]
fn test_is_intersect_edge3() {
    let hit = |p0, p1| is_intersect_edge3(1.0, &[0., 1., 0.], &p0, &p1);
    assert!(hit([-2., 1., 0.], [2., 1., 0.]));
    assert!(hit([-2., 2., 0.], [2., 2., 0.])); // tangent
    assert!(hit([1., 1., 0.], [2., 1., 0.])); // endpoint on the surface
    assert!(!hit([2., 1., 0.], [3., 1., 0.])); // only the extended line intersects
    assert!(hit([0., 1., 0.], [0., 1., 0.]));
    assert!(!hit([0., 1., 2.], [0., 1., 2.]));
}

pub fn area<T>(r: T) -> T
where
    T: num_traits::Float + num_traits::FloatConst,
{
    r * r * T::from(4).unwrap() * T::PI()
}

/// <https://corysimon.github.io/articles/uniformdistn-on-sphere/>
pub fn sample_surface_uniform<T>(rnd: &[T; 2]) -> [T; 3]
where
    T: num_traits::Float + num_traits::FloatConst,
{
    let one = T::one();
    let two = one + one;
    let phi = (one - two * rnd[0]).acos();
    let theta = two * T::PI() * rnd[1];
    [theta.cos() * phi.sin(), theta.sin() * phi.sin(), phi.cos()]
}

/// uniformly region on sample unit sphere (center is the origin) where the other sphere is visible
pub fn sample_where_another_sphere_is_visible<T>(
    rad_light: T,
    pos_light_center: &[T; 3],
    unirand: &[T; 2],
) -> ([T; 3], T)
where
    T: num_traits::Float + num_traits::FloatConst + std::fmt::Display,
{
    use crate::mat3_col_major::Mat3ColMajor;
    use crate::vec3::Vec3;
    let one = T::one();
    let zero = T::zero();
    let two = one + one;
    let sin_theta_max_squared = rad_light * rad_light / pos_light_center.squared_norm();
    assert!((zero..=one).contains(&sin_theta_max_squared));
    let cos_theta_max = (one - sin_theta_max_squared).max(zero).sqrt();
    let cos_theta = one - unirand[0] * (one - cos_theta_max);
    assert!(cos_theta >= zero);
    assert!(cos_theta >= cos_theta_max, "{cos_theta} {cos_theta_max}");
    assert!(cos_theta <= one);
    let sin_theta = (one - cos_theta * cos_theta).max(zero).sqrt();
    let phi = two * T::PI() * unirand[1];
    // sample unit sphere assuming that the other light is in the z-axis direction
    let dir_lcl = [sin_theta * phi.cos(), sin_theta * phi.sin(), cos_theta];
    let mat3 = crate::mat3_col_major::transform_lcl2world_given_local_z(pos_light_center);
    let dir_world = mat3.mult_vec(&dir_lcl);
    let pdf = one / (two * T::PI() * (one - cos_theta_max));
    (dir_world, pdf)
}
pub fn pdf_light_sample<Real>(light_center: &[Real; 3], light_rad: Real) -> Real
where
    Real: num_traits::Float + num_traits::FloatConst,
{
    use crate::vec3::Vec3;
    let zero = Real::zero();
    let one = Real::one();
    let two = one + one;
    let sin_theta_max_squared = light_rad * light_rad / light_center.squared_norm();
    assert!(sin_theta_max_squared > zero && sin_theta_max_squared < one);
    let cos_theta_max = (one - sin_theta_max_squared).max(zero).sqrt();
    one / (two * Real::PI() * (one - cos_theta_max))
}

/// Barrier potential that keeps a point `p` outside the sphere.
///
/// For a gap `0 < d < dhat`, the energy is `-stiff * (d - dhat)^2 * ln(d / dhat)`.
/// Returns zero energy and derivatives for `d >= dhat`, and `None` on or inside the sphere.
///
/// Returns the energy, its gradient with respect to `p`, and a column-major 3x3 Hessian.
///
/// * `is_spd_projection` - if `true`, the negative tangential curvature is omitted in the Hessian
///   to make it positive semidefinite for nonnegative `stiff`. If `false`, the Hessian is exact.
#[allow(clippy::type_complexity)]
pub fn wdwddw_barrier<T>(
    rad: T,
    center: &[T; 3],
    p: &[T; 3],
    dhat: T,
    stiff: T,
    is_spd_projection: bool,
) -> Option<(T, [T; 3], [T; 9])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let two = T::one() + T::one();
    let v = p.sub(center);
    let r = v.norm();
    let d = r - rad;
    if d >= dhat {
        return Some((zero, [zero; 3], [zero; 9]));
    }
    if d.is_nan() || d <= zero {
        return None;
    }
    let n = v.scale(T::one() / r);
    let (s, ln) = (d - dhat, (d / dhat).ln());
    let w = -stiff * s * s * ln;
    let dw = -stiff * s * (two * ln + s / d);
    let ddw = -stiff * (two * ln + two * two * s / d - s * s / (d * d));
    // The curvature in the tangential direction, which is negative because the force is repulsive
    let ddw_t = if is_spd_projection { zero } else { dw / r };
    let ddw = std::array::from_fn(|ij| {
        let (i, j) = (ij % 3, ij / 3);
        let diag = if i == j { ddw_t } else { zero };
        (ddw - ddw_t) * n[i] * n[j] + diag
    });
    Some((w, n.scale(dw), ddw))
}

#[test]
fn test_wdwddw_barrier() {
    let eval = |r: f64| wdwddw_barrier(1., &[0., 1., 0.], &[0., 1., r], 0.5, 2., true);
    assert!(eval(0.).is_none());
    assert!(eval(1.).is_none());
    assert_eq!(eval(1.5), Some((0., [0.; 3], [0.; 9])));
    let r = 1.25;
    let (w, dw, ddw) = eval(r).unwrap();
    assert!(w > 0. && dw[2] < 0. && ddw[8] > 0.);
    assert_eq!(&ddw[..8], &[0.; 8]);
    // The projection preserves the radial derivatives.
    let eps = 1.0e-6;
    let (wp, gp, _) = eval(r + eps).unwrap();
    let (wm, gm, _) = eval(r - eps).unwrap();
    assert!(((wp - wm) / (2. * eps) - dw[2]).abs() < 1.0e-7);
    assert!(((gp[2] - gm[2]) / (2. * eps) - ddw[8]).abs() < 1.0e-7);
}

#[test]
fn test_wdwddw_barrier_exact_hessian() {
    let eval = |p: &[f64; 3]| wdwddw_barrier(1., &[0., 1., 0.], p, 0.5, 2., false).unwrap();
    let p = [0.6, 1.7, -0.8];
    let (_, dw, ddw) = eval(&p);
    let eps = 1.0e-6;
    for j in 0..3 {
        let (mut pp, mut pm) = (p, p);
        pp[j] += eps;
        pm[j] -= eps;
        let ((wp, gp, _), (wm, gm, _)) = (eval(&pp), eval(&pm));
        assert!(((wp - wm) / (2. * eps) - dw[j]).abs() < 1.0e-7);
        for i in 0..3 {
            assert!(((gp[i] - gm[i]) / (2. * eps) - ddw[i + 3 * j]).abs() < 1.0e-7);
        }
    }
}

/// Barrier potential that keeps a point `p` inside the sphere, i.e., in a spherical container.
/// See [`crate::circle2::wdwddw_barrier_inside`] for the 2D version.
///
/// The energy is `-stiff * (d - dhat)^2 * ln(d / dhat)` if `d < dhat` and zero otherwise,
/// where `d` is the distance to the sphere. `dhat` needs to be smaller than `rad`.
///
/// # return
/// `(w, dw, ddw)` where `ddw` is a column-major 3x3 matrix, which is always positive semi-definite.
/// `None` if the point is not inside the sphere, where the energy is infinite
#[allow(clippy::type_complexity)]
pub fn wdwddw_barrier_inside<T>(
    rad: T,
    center: &[T; 3],
    p: &[T; 3],
    dhat: T,
    stiff: T,
) -> Option<(T, [T; 3], [T; 9])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let two = T::one() + T::one();
    let v = p.sub(center);
    let r = v.norm();
    let d = rad - r;
    if d >= dhat {
        return Some((zero, [zero; 3], [zero; 9]));
    }
    if d.is_nan() || d <= zero {
        return None;
    }
    let n = v.scale(T::one() / r); // the distance decreases in this direction
    let (s, ln) = (d - dhat, (d / dhat).ln());
    let w = -stiff * s * s * ln;
    let dw = stiff * s * (two * ln + s / d);
    let ddw = -stiff * (two * ln + two * two * s / d - s * s / (d * d));
    let ddw_t = dw / r;
    let ddw = std::array::from_fn(|ij| {
        let (i, j) = (ij % 3, ij / 3);
        let diag = if i == j { ddw_t } else { zero };
        (ddw - ddw_t) * n[i] * n[j] + diag
    });
    Some((w, n.scale(dw), ddw))
}

#[test]
fn test_wdwddw_barrier_inside() {
    let center = [0.1, 1., -0.2];
    let eval = |p: &[f64; 3]| wdwddw_barrier_inside(1.5, &center, p, 0.4, 2.);
    let dir = [2. / 3., -1. / 3., 2. / 3.];
    let pos = |r: f64| crate::vec3::axpy(r, &dir, &center);
    assert!(eval(&pos(1.51)).is_none());
    assert_eq!(eval(&pos(1.)), Some((0., [0.; 3], [0.; 9])));
    let eps = 1.0e-6;
    for r in [1.15, 1.3, 1.45] {
        let p = pos(r);
        let (w, dw, ddw) = eval(&p).unwrap();
        assert!(w > 0. && crate::vec3::dot(&dw, &dir) > 0.);
        for j in 0..3 {
            let (mut pp, mut pm) = (p, p);
            pp[j] += eps;
            pm[j] -= eps;
            let ((wp, gp, _), (wm, gm, _)) = (eval(&pp).unwrap(), eval(&pm).unwrap());
            assert!(((wp - wm) / (2. * eps) - dw[j]).abs() < 1.0e-6);
            for i in 0..3 {
                assert!(((gp[i] - gm[i]) / (2. * eps) - ddw[i + 3 * j]).abs() < 1.0e-5);
            }
        }
    }
}

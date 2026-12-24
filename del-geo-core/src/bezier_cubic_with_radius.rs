//! methods for 3D cubic Bezier curve with radius (e.g., hair and fur)
//!
//! The radius changes linearly from `r0` to `r1` with respect to the curve parameter.

/// Axis-aligned bounding box computed from the control points.
/// This is conservative (i.e., not the tightest) as the curve is inside their convex hull.
pub fn aabb3<Real>(cps: &[[Real; 3]; 4], r0: Real, r1: Real) -> [Real; 6]
where
    Real: num_traits::Float,
{
    let r = r0.max(r1);
    let min = |i: usize| cps.iter().fold(Real::infinity(), |a, p| a.min(p[i])) - r;
    let max = |i: usize| cps.iter().fold(Real::neg_infinity(), |a, p| a.max(p[i])) + r;
    [min(0), min(1), min(2), max(0), max(1), max(2)]
}

/// Intersection between a ray and a curve
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayHit<Real> {
    /// the hit position is `ray_org + t * ray_dir`
    pub t: Real,
    /// parameter along the curve \[0, 1\]
    pub u: Real,
    /// position across the width \[0, 1\]. The center is 0.5.
    /// It increases in the direction of `ray_dir x tangent`.
    /// The offset from the center normalized by the radius is `2 * v - 1`.
    pub v: Real,
}

/// First intersection between a ray and a curve.
///
/// The curve is a flat ribbon always facing to the ray, in the same way as pbrt-v4.
/// Hence, the hit position is not on the surface of the tube, but at the depth of the center line.
/// Both ends of the curve are cut perpendicular to the tangent (i.e., no caps).
/// * `ray_dir` - ray direction (does not need to be normalized)
pub fn intersection_ray<Real>(
    cps: &[[Real; 3]; 4],
    r0: Real,
    r1: Real,
    ray_org: &[Real; 3],
    ray_dir: &[Real; 3],
) -> Option<RayHit<Real>>
where
    Real: num_traits::Float,
{
    use crate::vec3::Vec3;
    let r_max = r0.max(r1);
    let dir_len = ray_dir.norm();
    if r_max <= Real::zero() || dir_len <= Real::zero() {
        return None;
    }
    // Coordinate system where the ray starts from the origin in the z-direction.
    // The y-axis is along the curve so that its bounding box gets tight.
    let ez = ray_dir.scale(Real::one() / dir_len);
    let ex = ez.cross(&cps[3].sub(&cps[0]));
    let ex_len = ex.norm();
    let (ex, ey) = if ex_len > Real::zero() {
        let ex = ex.scale(Real::one() / ex_len);
        (ex, ez.cross(&ex))
    } else {
        crate::vec3::basis_xy_from_basis_z(&ez)
    };
    let cps_ray = cps.map(|p| {
        let d = p.sub(ray_org);
        [d.dot(&ex), d.dot(&ey), d.dot(&ez)]
    });
    let depth = {
        let [p0, p1, p2, p3] = cps;
        let tolerance = r_max * Real::from(0.1).unwrap();
        crate::bezier_cubic::subdivision_depth(p0, p1, p2, p3, tolerance)
    };
    let mut hit = None;
    intersection_ray_recursive(
        &cps_ray,
        (r0, r1),
        (Real::zero(), Real::one()),
        depth,
        &mut hit,
    );
    hit.map(|h| RayHit {
        t: h.t / dir_len,
        ..h
    })
}

/// * `cps` - control points of the piece of the curve in the ray coordinate
/// * `(r0, r1)` - radii at the ends of the entire curve
/// * `(u0, u1)` - range of the parameter of the piece
/// * `hit` - updated if there is a closer hit
fn intersection_ray_recursive<Real>(
    cps: &[[Real; 3]; 4],
    (r0, r1): (Real, Real),
    (u0, u1): (Real, Real),
    depth: usize,
    hit: &mut Option<RayHit<Real>>,
) where
    Real: num_traits::Float,
{
    let zero = Real::zero();
    let one = Real::one();
    let half = one / two();
    let lerp = |a: Real, b: Real, t: Real| a + (b - a) * t;
    let t_max = hit.map_or(Real::infinity(), |h| h.t);
    {
        let aabb = aabb3(cps, lerp(r0, r1, u0), lerp(r0, r1, u1));
        let is_ray_outside = aabb[0] > zero || aabb[3] < zero || aabb[1] > zero || aabb[4] < zero;
        if is_ray_outside || aabb[5] < zero || aabb[2] > t_max {
            return;
        }
    }
    let [p0, p1, p2, p3] = cps;
    if depth > 0 {
        let (cps0, cps1) = crate::bezier_cubic::split(p0, p1, p2, p3, half);
        let um = (u0 + u1) * half;
        intersection_ray_recursive(&cps0, (r0, r1), (u0, um), depth - 1, hit);
        intersection_ray_recursive(&cps1, (r0, r1), (um, u1), depth - 1, hit);
        return;
    }
    // the ray is at the origin of the xy-plane
    let dot_xy = |a: &[Real; 3], b: &[Real; 3]| a[0] * b[0] + a[1] * b[1];
    let sub = crate::vec3::sub::<Real>;
    // the ray should be between the lines perpendicular to the curve at both ends
    if dot_xy(&sub(p1, p0), p0) > zero || dot_xy(&sub(p2, p3), p3) > zero {
        return;
    }
    let chord = sub(p3, p0);
    let chord_sqlen = dot_xy(&chord, &chord);
    if chord_sqlen <= zero {
        return;
    }
    // the parameter of the nearest point is approximated by the one on the chord
    let w = (-dot_xy(p0, &chord) / chord_sqlen).max(zero).min(one);
    let u = lerp(u0, u1, w);
    let r = lerp(r0, r1, u);
    let pos = crate::bezier_cubic::eval(p0, p1, p2, p3, w);
    let dist = dot_xy(&pos, &pos).sqrt();
    if r <= zero || dist > r || pos[2] < zero || pos[2] >= t_max {
        return;
    }
    let tangent = crate::bezier_cubic::eval_derivative(p0, p1, p2, p3, w);
    let offset = half * dist / r;
    let is_left = tangent[1] * pos[0] - tangent[0] * pos[1] > zero;
    *hit = Some(RayHit {
        t: pos[2],
        u,
        v: if is_left {
            half + offset
        } else {
            half - offset
        },
    });
}

/// Unit normal of the tube at the hit position, facing to the origin of the ray.
/// The change of the radius along the curve is ignored.
/// * `tangent` - tangent of the curve, see [`crate::bezier_cubic::eval_derivative`]
/// * `ray_dir` - ray direction
/// * `v` - position across the width [`RayHit::v`]
///
/// `tangent` and `ray_dir` do not need to be normalized
pub fn normal<Real>(tangent: &[Real; 3], ray_dir: &[Real; 3], v: Real) -> [Real; 3]
where
    Real: num_traits::Float,
{
    use crate::vec3::Vec3;
    let side = ray_dir.cross(tangent);
    if side.norm() <= Real::zero() {
        return ray_dir.scale(-Real::one()).normalize();
    }
    let side = side.normalize();
    let front = side.cross(tangent).normalize();
    let h = two::<Real>() * v - Real::one();
    let c = (Real::one() - h * h).max(Real::zero()).sqrt();
    side.scale(h).add(&front.scale(c))
}

fn two<Real>() -> Real
where
    Real: num_traits::Float,
{
    Real::one() + Real::one()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::Vec3;

    #[test]
    fn test_straight() {
        let cps = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.], [3., 0., 0f64]];
        let (r0, r1) = (0.1, 0.2);
        let dir = [0., 0., -2.];
        let cast = |x: f64, y: f64| intersection_ray(&cps, r0, r1, &[x, y, 5.], &dir);
        let hit = cast(1.2, 0.07).unwrap();
        assert!((hit.t - 2.5).abs() < 1.0e-10);
        assert!((hit.u - 0.4).abs() < 1.0e-10);
        // `ray_dir x tangent` is in the -y direction, and the radius is 0.14
        assert!((hit.v - 0.25).abs() < 1.0e-10);
        let nrm = normal(&[3., 0., 0.], &dir, hit.v);
        assert!(nrm.sub(&[0., 0.5, 0.75f64.sqrt()]).norm() < 1.0e-10);
        // outside of the radius
        assert!(cast(1.2, 0.139).is_some());
        assert!(cast(1.2, 0.141).is_none());
        // outside of the ends
        assert!(cast(-0.01, 0.).is_none());
        assert!(cast(0.01, 0.).is_some());
        assert!(cast(2.99, 0.).is_some());
        assert!(cast(3.01, 0.).is_none());
        // the curve is behind the ray
        assert!(intersection_ray(&cps, r0, r1, &[1.2, 0., 5.], &[0., 0., 1.]).is_none());
        // the ray is parallel to the curve
        assert!(intersection_ray(&cps, r0, r1, &[-1., 0., 0.], &[1., 0., 0.]).is_none());
    }

    #[test]
    fn test_first_hit() {
        // U-shaped curve in the xz-plane which intersects twice with the ray
        let cps = [[0., 0., 0.], [4., 0., 0.], [4., 0., 1.], [0., 0., 1f64]];
        let up = intersection_ray(&cps, 0.05, 0.05, &[1., 0., -3.], &[0., 0., 1.]).unwrap();
        let down = intersection_ray(&cps, 0.05, 0.05, &[1., 0., 4.], &[0., 0., -1.]).unwrap();
        assert!(up.u < 0.5 && down.u > 0.5);
        assert!((up.t - down.t).abs() < 1.0e-10);
    }

    /// compare against the densely sampled points on the curve
    #[test]
    fn test_random_against_brute_force() {
        use rand::{RngExt, SeedableRng};
        const NDIV: usize = 1000;
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let (mut num_hit, mut num_miss) = (0, 0);
        for _ in 0..2000 {
            let mut point = || [0; 3].map(|_| rng.random::<f64>());
            let cps = [point(), point(), point(), point()];
            let eval = |u: f64| crate::bezier_cubic::eval(&cps[0], &cps[1], &cps[2], &cps[3], u);
            let ray_org = point().add(&[0., 0., -3.]);
            let (r0, r1) = (0.02, 0.05);
            let radius = |u: f64| r0 + (r1 - r0) * u;
            // aim the ray around the curve
            let trg = eval(rng.random::<f64>());
            let trg = trg.add(&[0; 3].map(|_| 0.1 * (rng.random::<f64>() - 0.5)));
            let ray_dir = trg.sub(&ray_org);
            let dist_from_ray = |p: &[f64; 3]| {
                let d = p.sub(&ray_org);
                d.cross(&ray_dir).norm() / ray_dir.norm()
            };
            let hit = intersection_ray(&cps, r0, r1, &ray_org, &ray_dir);
            // ratio of the distance to the radius
            let ratios: Vec<f64> = (0..=NDIV)
                .map(|i| i as f64 / NDIV as f64)
                .map(|u| dist_from_ray(&eval(u)) / radius(u))
                .collect();
            let i_min = (0..=NDIV)
                .min_by(|&i, &j| ratios[i].total_cmp(&ratios[j]))
                .unwrap();
            if ratios[i_min] > 1.05 {
                assert!(hit.is_none());
                num_miss += 1;
            }
            // the ends are excluded because the curve does not have caps
            if ratios[i_min] < 0.95 && (20..NDIV - 20).contains(&i_min) {
                assert!(hit.is_some(), "{} {}", ratios[i_min], i_min);
                num_hit += 1;
            }
            let Some(hit) = hit else { continue };
            // the hit position is on the ribbon
            let pos_hit = ray_org.add(&ray_dir.scale(hit.t));
            let offset = pos_hit.sub(&eval(hit.u));
            let h = 2. * hit.v - 1.;
            assert!((offset.norm() - h.abs() * radius(hit.u)).abs() < 1.0e-8);
            // `v` and the normal are consistent with the offset
            let tangent =
                crate::bezier_cubic::eval_derivative(&cps[0], &cps[1], &cps[2], &cps[3], hit.u);
            assert!(offset.dot(&ray_dir.cross(&tangent)) * h >= 0.);
            let nrm = normal(&tangent, &ray_dir, hit.v);
            assert!((nrm.norm() - 1.).abs() < 1.0e-8);
            assert!(nrm.dot(&tangent).abs() < 1.0e-8);
            assert!(nrm.dot(&ray_dir) <= 1.0e-8);
            // the bounding box contains the hit position
            assert!(crate::aabb3::is_contain(&aabb3(&cps, r0, r1), &pos_hit));
        }
        assert!(num_hit > 300 && num_miss > 300, "{num_hit} {num_miss}");
    }
}

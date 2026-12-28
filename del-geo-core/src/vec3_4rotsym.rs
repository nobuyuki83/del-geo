//! 4-way rotationally symmetric directions (4-RoSy) on tangent planes in 3D
//!
//! A cross is represented by a unit direction `o` in the tangent plane with the unit normal `n`.
//! The four directions `o`, `n x o`, `-o` and `-n x o` represent the same cross.
//!
//! Wenzel Jakob, Marco Tarini, Daniele Panozzo, and Olga Sorkine-Hornung.
//! "Instant field-aligned meshes". SIGGRAPH Asia 2015

use crate::vec3::Vec3;

/// Find the best aligned pair of directions between two crosses.
///
/// Returns `(i0, i1)` where the `i0`-th direction of the cross 0 (`i0` is 0 or 1) is the closest to
/// the `i1`-th direction of the cross 1 (`i1` is 0, 1, 2, or 3). The `i`-th direction of a cross is
/// `o` rotated by `i * 90` degrees around `n`.
pub fn nearest_pair<Real>(
    o0: &[Real; 3],
    n0: &[Real; 3],
    o1: &[Real; 3],
    n1: &[Real; 3],
) -> (usize, usize)
where
    Real: num_traits::Float,
{
    let dirs0 = [*o0, n0.cross(o0)];
    let dirs1 = [*o1, n1.cross(o1)];
    let mut dot_max = -Real::one();
    let mut pair = (0, 0);
    for (i0, d0) in dirs0.iter().enumerate() {
        for (i1, d1) in dirs1.iter().enumerate() {
            let dot = d0.dot(d1);
            if dot.abs() > dot_max {
                dot_max = dot.abs();
                pair = (i0, if dot < Real::zero() { i1 + 2 } else { i1 });
            }
        }
    }
    pair
}

/// Weighted average of two crosses on the tangent plane of the cross 0.
///
/// The cross 0 has the weight `weight0` and the cross 1 has the weight one.
/// The result is the unit direction that corresponds to `o0` (i.e., not to `n0 x o0`).
/// Returns `o0` if the averaged direction is perpendicular to the tangent plane.
pub fn average<Real>(
    o0: &[Real; 3],
    n0: &[Real; 3],
    weight0: Real,
    o1: &[Real; 3],
    n1: &[Real; 3],
) -> [Real; 3]
where
    Real: num_traits::Float,
{
    let (i0, i1) = nearest_pair(o0, n0, o1, n1);
    let d0 = if i0 == 0 { *o0 } else { n0.cross(o0) };
    let d1 = if i1 % 2 == 0 { *o1 } else { n1.cross(o1) };
    let d1 = if i1 >= 2 { d1.scale(-Real::one()) } else { d1 };
    let d = d0.scale(weight0).add(&d1);
    let d = d.sub(&n0.scale(d.dot(n0)));
    let len = d.norm();
    if len <= Real::epsilon() {
        return *o0;
    }
    let d = d.scale(Real::one() / len);
    if i0 == 0 {
        d
    } else {
        d.cross(n0) // rotate back by -90 degrees
    }
}

/// Signed angle to rotate the cross 0 to the nearest direction of the cross 1 around `n0`.
///
/// The cross 1 is brought to the tangent plane of the cross 0 with the minimum rotation
/// that moves `n1` to `n0`. The result is in the range of [-45, 45] degrees (in radian).
pub fn angle<Real>(o0: &[Real; 3], n0: &[Real; 3], o1: &[Real; 3], n1: &[Real; 3]) -> Real
where
    Real: num_traits::Float + num_traits::FloatConst,
{
    let w = Real::one() + n0.dot(n1);
    let o1 = if w > Real::epsilon() {
        o1.sub(&n0.add(n1).scale(o1.dot(n0) / w))
    } else {
        *o1 // the normals are opposite. The two tangent planes are parallel
    };
    let angle = o1.dot(&n0.cross(o0)).atan2(o1.dot(o0));
    angle - (angle / Real::FRAC_PI_2()).round() * Real::FRAC_PI_2()
}

#[test]
fn test_angle() {
    let (n0, o0) = ([0f64, 0., 1.], [1f64, 0., 0.]);
    // rotate the plane around the y-axis by 50 degrees
    let (s, c) = 50f64.to_radians().sin_cos();
    let (n1, ex, ey) = ([s, 0., c], [c, 0., -s], [0., 1., 0.]);
    for i_rot in 0..4 {
        for deg in [-40f64, -10., 0., 30.] {
            let t = (deg + 90. * i_rot as f64).to_radians();
            let o1 = ex.scale(t.cos()).add(&ey.scale(t.sin()));
            assert!((angle(&o0, &n0, &o1, &n1) - deg.to_radians()).abs() < 1.0e-10);
            assert!((angle(&o1, &n1, &o0, &n0) + deg.to_radians()).abs() < 1.0e-10);
        }
    }
}

#[test]
fn test_average() {
    let n = [0f64, 0., 1.];
    let dir = |deg: f64| [deg.to_radians().cos(), deg.to_radians().sin(), 0.];
    for i_rot in 0..4 {
        // crosses at 10 degrees and 30 degrees. The result should not depend on the representative
        let o1 = dir(30. + 90. * i_rot as f64);
        let (i0, i1) = nearest_pair(&dir(10.), &n, &o1, &n);
        assert_eq!((i0 + 4 - i1) % 4, i_rot);
        let o = average(&dir(10.), &n, 1., &o1, &n);
        assert!(crate::vec3::distance(&o, &dir(20.)) < 1.0e-10);
        let o = average(&dir(10.), &n, 0., &o1, &n);
        assert!(crate::vec3::distance(&o, &dir(30.)) < 1.0e-10);
    }
    {
        // different tangent planes: the result is unit and on the tangent plane of the cross 0
        let n1 = [0.6, 0., 0.8];
        let o1 = [0.8, 0., -0.6];
        let o = average(&dir(100.), &n, 1., &o1, &n1);
        assert!((o.norm() - 1.).abs() < 1.0e-10);
        assert!(o.dot(&n).abs() < 1.0e-10);
        assert!(o.dot(&dir(100.)) > 0.9);
    }
    // the direction of the cross 1 is perpendicular to the tangent plane
    let o = average(&[1., 0., 0.], &n, 0., &[0., 0., 1.], &[0., 0., 1.]);
    assert_eq!(o, [1., 0., 0.]);
}

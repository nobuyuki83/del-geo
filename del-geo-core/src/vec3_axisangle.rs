//! Axis-angle rotations of 3D vectors.

use crate::vec3::Vec3;

/// From axis-angle vector returns a rotation matrix
pub fn to_mat3<T>(w: &[T; 3]) -> [T; 9]
where
    T: num_traits::Float + std::fmt::Debug,
{
    let one = T::one();
    let half = one / (one + one);
    let sqt = w.squared_norm();
    if sqt <= T::epsilon() {
        // infinitesimal rotation approximation I + skew(w) + 1/2skew(w)^2
        return [
            one + half * (w[0] * w[0] - sqt),
            w[2] + half * w[1] * w[0],
            -w[1] + half * w[2] * w[0],
            -w[2] + half * w[0] * w[1],
            one + half * (w[1] * w[1] - sqt),
            w[0] + half * w[2] * w[1],
            w[1] + half * w[0] * w[2],
            -w[0] + half * w[1] * w[2],
            one + half * (w[2] * w[2] - sqt),
        ];
        /*
        return [
            one,
            w[2],
            -w[1],
            -w[2],
            one,
            w[0],
            w[1],
            -w[0],
            one,
        ];
         */
    }
    let t = sqt.sqrt();
    let invt = one / t;
    let n = [w[0] * invt, w[1] * invt, w[2] * invt];
    let c0 = t.cos();
    let s0 = t.sin();
    [
        c0 + (one - c0) * n[0] * n[0],
        n[2] * s0 + (one - c0) * n[1] * n[0],
        -n[1] * s0 + (one - c0) * n[2] * n[0],
        -n[2] * s0 + (one - c0) * n[0] * n[1],
        c0 + (one - c0) * n[1] * n[1],
        n[0] * s0 + (one - c0) * n[2] * n[1],
        n[1] * s0 + (one - c0) * n[0] * n[2],
        -n[0] * s0 + (one - c0) * n[1] * n[2],
        c0 + (one - c0) * n[2] * n[2],
    ]
}

#[test]
fn test_to_mat3() {
    {
        // vec3 to Rotation matrix and then back to vec3
        let aa0 = [1.0, 0.3, -0.5f64];
        let rmat = to_mat3(&aa0);
        let aa1 = crate::mat3_col_major::to_vec3_axisangle_from_rot_mat(&rmat);
        assert!(crate::vec3::distance(&aa0, &aa1) < 1.0e-5);
    }
    {
        // test small angle rotation
        let org = [1.0, 0.3, -0.5f64].normalize().scale(f64::EPSILON.sqrt());
        let a0 = org.scale(1.6);
        let a1 = org.scale(0.8);
        let r0 = to_mat3(&a0);
        let r1 = to_mat3(&a1);
        use crate::mat3_col_major::Mat3ColMajor;
        let r0a = r1.mult_mat_col_major(&r1);
        for i in 0..9 {
            let err = (r0[i] - r0a[i]).abs();
            assert!(err < f64::EPSILON);
        }
    }
}

/// From axis-angle vector returns a quaternion `[x, y, z, w]`
pub fn to_quaternion_from_axis_angle_vector<Real>(a: &[Real; 3]) -> [Real; 4]
where
    Real: num_traits::Float,
{
    let one = Real::one();
    let two = one + one;
    let half = one / two;
    let one8th = one / (two * two * two);
    let sqlen = a.squared_norm();
    if sqlen <= Real::epsilon() {
        return [half * a[0], half * a[1], half * a[2], one - one8th * sqlen];
    }
    let lena = sqlen.sqrt();
    [
        (lena * half).sin() * a[0] / lena,
        (lena * half).sin() * a[1] / lena,
        (lena * half).sin() * a[2] / lena,
        (lena * half).cos(),
    ]
}

/// Signed angle from `d_ref` to `d` around `axis` and its rotation derivatives.
///
/// All inputs must be unit vectors. Neither direction may be parallel to `axis`.
/// The angle is measured in radians after projecting both directions onto the
/// plane perpendicular to `axis`.
///
/// Returns `(phi, dphi, ddphi)`, where `dphi` and `ddphi` are the gradient and
/// Hessian of the angle for `R(omega) * d` with respect to the axis-angle vector
/// `omega` at zero. The derivatives assume a locally continuous angle.
pub fn rotation_angle_around_axis<T>(
    axis: &[T; 3],
    d_ref: &[T; 3],
    d: &[T; 3],
) -> (T, [T; 3], [[T; 3]; 3])
where
    T: num_traits::Float,
{
    let two = T::one() + T::one();
    let ex = crate::vec3::orthogonalize(axis, d_ref).normalize();
    let ey = axis.cross(&ex);
    let phi = d.dot(&ey).atan2(d.dot(&ex));
    let c = axis.dot(d);
    let sq_inv = T::one() / (T::one() - c * c);
    let g = axis.sub(&d.scale(c)).scale(sq_inv);
    // The hessian is the symmetric part of the derivative of `g`.
    // `b` is the derivative of `c`
    let b = d.cross(axis);
    let h = g.scale(two * c).sub(d).scale(sq_inv);
    let ddphi = std::array::from_fn(|i| std::array::from_fn(|j| (h[i] * b[j] + b[i] * h[j]) / two));
    (phi, g, ddphi)
}

#[test]
fn test_rotation_angle_around_axis() {
    let axis = [0.3, -0.8, 0.4].normalize();
    let d_ref = [0.5, 0.2, 0.7].normalize();
    let eps = 1.0e-4;
    for i in 0..12 {
        let angle = 0.5 * (i as f64 - 5.5);
        let rot = to_mat3(&axis.scale(angle));
        let d = crate::mat3_col_major::mult_vec(&rot, &d_ref);
        let (phi, dphi, ddphi) = rotation_angle_around_axis(&axis, &d_ref, &d);
        assert!((phi - angle).abs() < 1.0e-12);
        assert!((dphi.dot(&axis) - 1.).abs() < 1.0e-12);
        let eval = |omega: [f64; 3]| {
            let rot = to_mat3(&omega);
            let d = crate::mat3_col_major::mult_vec(&rot, &d);
            rotation_angle_around_axis(&axis, &d_ref, &d).0
        };
        let unit = |i: usize| crate::vec3::basis(i, eps);
        for i in 0..3 {
            let num = (eval(unit(i)) - eval(unit(i).scale(-1.))) / (2. * eps);
            assert!((num - dphi[i]).abs() < 1.0e-6);
            for (j, ddphi_j) in ddphi.iter().enumerate() {
                let (p, m) = (unit(i).add(&unit(j)), unit(i).sub(&unit(j)));
                let num = (eval(p) - eval(m) - eval(m.scale(-1.)) + eval(p.scale(-1.)))
                    / (4. * eps * eps);
                assert!((num - ddphi_j[i]).abs() < 1.0e-5, "{num} {}", ddphi_j[i]);
            }
        }
    }
}

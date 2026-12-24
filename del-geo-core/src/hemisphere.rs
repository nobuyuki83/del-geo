//! Methods for sampling directions on the unit hemisphere.

use num_traits::AsPrimitive;

/// cosine-weighted sampling of the unit hemisphere around the z-axis
/// * `r2` - uniform random numbers in [0, 1)
pub fn sample_zup_cos_weighted<T>(r2: &[T; 2]) -> [T; 3]
where
    T: num_traits::Float + 'static + Copy,
    f64: AsPrimitive<T>,
{
    let z = (r2[0]).sqrt();
    let r = (T::one() - z * z).sqrt();
    let phi: T = 2_f64.as_() * std::f64::consts::PI.as_() * r2[1];
    [r * phi.cos(), r * phi.sin(), z]
}

/// cosine-weighted sampling of the unit hemisphere around `n`
/// * `n` - unit normal vector
/// * `r2` - uniform random numbers in [0, 1)
pub fn sample_cos_weighted<T>(n: &[T; 3], r2: &[T; 2]) -> [T; 3]
where
    T: num_traits::Float + Copy + 'static,
    f64: AsPrimitive<T>,
{
    use crate::vec3::Vec3;
    let h0 = sample_zup_cos_weighted(r2);
    let t = if num_traits::Float::abs(n[0]) > 0.1.as_() {
        [T::zero(), T::one(), T::zero()]
    } else {
        [T::one(), T::zero(), T::zero()]
    };
    let u = t.cross(n).normalize(); // orthogonal to w
    let v = n.cross(&u); // orthogonal to w and u
    crate::vec3::add_three(&u.scale(h0[0]), &v.scale(h0[1]), &n.scale(h0[2])).normalize()
}

/// probability density of the cosine-weighted sampling with respect to the solid angle
/// * `cos_theta` - cosine of the angle between the sampled direction and the normal
pub fn pdf_cos_weighted<T>(cos_theta: T) -> T
where
    T: num_traits::Float + 'static + Copy,
    f64: AsPrimitive<T>,
{
    cos_theta * std::f64::consts::FRAC_1_PI.as_()
}

#[cfg(test)]
mod tests {
    use crate::vec3::Vec3;

    #[test]
    fn test_sample_cos_weighted() {
        const N: usize = 200;
        // the first one and the others use different tangent frames
        for n in [[0.0, 0.6, 0.8], [0.6, 0.0, -0.8], [-1.0, 0.0, 0.0f64]] {
            let mut sum_dir = [0f64; 3];
            let mut sum_solid_angle = 0f64;
            for i in 0..N * N {
                let r2 = [
                    ((i / N) as f64 + 0.5) / N as f64,
                    ((i % N) as f64 + 0.5) / N as f64,
                ];
                let dir = super::sample_cos_weighted(&n, &r2);
                let cos_theta = dir.dot(&n);
                assert!((dir.norm() - 1.).abs() < 1.0e-10);
                // cos(theta)^2 is uniformly distributed
                assert!((cos_theta * cos_theta - r2[0]).abs() < 1.0e-10);
                sum_dir = sum_dir.add(&dir);
                // the integral of cos(theta) over the hemisphere is pi
                sum_solid_angle += cos_theta / super::pdf_cos_weighted(cos_theta);
            }
            let scale = 1. / (N * N) as f64;
            // the mean direction is 2/3 * n
            let mean = sum_dir.scale(scale);
            assert!(mean.sub(&n.scale(2. / 3.)).norm() < 1.0e-3, "{mean:?}");
            assert!((sum_solid_angle * scale - std::f64::consts::PI).abs() < 1.0e-10);
        }
    }
}

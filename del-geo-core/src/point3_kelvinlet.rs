//! Unregularized 3D Kelvinlet of a point force, with an optional dipole correction.
//!
//! Kernel: `K(r) = 1 / (16 pi mu (1 - nu)) ((3 - 4 nu) I / |r| + r r^T / |r|^3)`.
//! This is the point-source counterpart of `tri3_kelvinlet`, e.g., for the far field of
//! a cluster of sources in the Barnes-Hut method.
//!
//! Test: cargo test -p del-geo-core point3_kelvinlet

/// Displacement at `xyz` from a force distribution summarized at `center` by
/// its zeroth moment `force = \int f(y) dA` and
/// its first moment `dipole[j][l] = \int f_j(y) (y - center)_l dA`.
///
/// `u_i = K_ij(r) F_j - d K_ij(r) / d r_l D_jl` where `r = xyz - center`.
/// Set `dipole` to zero for a single point force.
///
/// `mu` is the shear modulus (> 0); `nu` is Poisson's ratio (-1 < nu <= 0.5).
/// `xyz` must not coincide with `center`.
pub fn eval_lhs_point_kelvinlet_with_dipole<T>(
    center: &[T; 3],
    force: &[T; 3],
    dipole: &[[T; 3]; 3],
    xyz: &[T; 3],
    mu: T,
    nu: T,
) -> [T; 3]
where
    T: num_traits::Float + num_traits::FloatConst,
{
    use crate::vec3;
    let one = T::one();
    let three = one + one + one;
    let four = three + one;
    let sixteen = four * four;
    let coeff = one / (sixteen * T::PI() * mu * (one - nu));
    let c34 = three - four * nu;
    let r = vec3::sub(xyz, center);
    let r2 = vec3::dot(&r, &r);
    let r1 = r2.sqrt();
    let r3 = r2 * r1;
    // monopole: K(r) F = C ((3 - 4 nu) F / |r| + r (r.F) / |r|^3)
    let rf = vec3::dot(&r, force);
    // dipole: C / |r|^3 ((3 - 4 nu) D r - D^T r - tr(D) r + 3 r (r.D r) / |r|^2)
    let d = dipole;
    let dr: [T; 3] = std::array::from_fn(|j| d[j][0] * r[0] + d[j][1] * r[1] + d[j][2] * r[2]);
    let dtr: [T; 3] = std::array::from_fn(|l| d[0][l] * r[0] + d[1][l] * r[1] + d[2][l] * r[2]);
    let trd = d[0][0] + d[1][1] + d[2][2];
    let rdr = vec3::dot(&r, &dr);
    std::array::from_fn(|i| {
        let mono = c34 * force[i] / r1 + r[i] * rf / r3;
        let dipo = (c34 * dr[i] - dtr[i] - trd * r[i] + three * r[i] * rdr / r2) / r3;
        coeff * (mono + dipo)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dipole_is_second_order_accurate() {
        let (mu, nu) = (1.3, 0.3);
        let center = [0.1, -0.2, 0.3];
        let x = [1.7, 0.9, -1.1];
        let f = [0.4, -1.2, 0.7];
        let zero = [[0f64; 3]; 3];
        let err = |h: f64| {
            // point force `f` at `center + delta`
            let delta = [0.3 * h, -0.5 * h, 0.2 * h];
            let y = crate::vec3::add(&center, &delta);
            let exact = eval_lhs_point_kelvinlet_with_dipole(&y, &f, &zero, &x, mu, nu);
            let dipole = std::array::from_fn(|j| std::array::from_fn(|l| f[j] * delta[l]));
            let mono = eval_lhs_point_kelvinlet_with_dipole(&center, &f, &zero, &x, mu, nu);
            let dipo = eval_lhs_point_kelvinlet_with_dipole(&center, &f, &dipole, &x, mu, nu);
            (
                crate::edge3::length(&exact, &mono),
                crate::edge3::length(&exact, &dipo),
            )
        };
        let (mono0, dipo0) = err(1.0e-2);
        let (mono1, dipo1) = err(0.5e-2);
        // monopole error is first order, dipole-corrected error is second order
        assert!((mono0 / mono1 - 2.0).abs() < 0.05, "{}", mono0 / mono1);
        assert!((dipo0 / dipo1 - 4.0).abs() < 0.1, "{}", dipo0 / dipo1);
    }
}

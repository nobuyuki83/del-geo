//! Navier-Stokes equation of the incompressible viscous flow shared by the 2D and 3D elements.
//!
//! This is a port of the element-independent part of `fem_navierstokes.cpp` in delfem2.
//!
//! The velocity `u` and the pressure `p` are both linear in the simplex (P1-P1 element)
//! with the SUPG and PSPG stabilizations. The equations are
//! * `rho * (du/dt + (u * grad) u) - div(myu * (grad(u) + grad(u)^T)) + grad(p) = rho * gravity`
//! * `div(u) = 0`
//!
//! Unlike [`crate::eqn_stokes`], `p` is the physical pressure and the matrix is not symmetric.
//!
//! The degrees of freedom of a node are `[u_x, u_y, p]` in 2D and `[u_x, u_y, u_z, p]` in 3D.
//! In the functions below, `N` is the dimension of the space, `M = N + 1` is the number of the nodes
//! and also the number of the degrees of freedom in a node, and `MM = M * M`.
//!
//! The stabilization terms are different from delfem2 in the following points, such that they vanish if
//! the momentum equation is satisfied:
//! * the sign of the inertia term in PSPG is flipped to be the same as the other terms
//! * the gravity is included in SUPG and PSPG
//! * the integral of `u_a * u_b` in SUPG includes `sum_i u_ia * u_ib` for `a != b`

/// average of the velocity in the element
pub(crate) fn average_velocity<T, const N: usize, const M: usize>(
    velo_press: &[[T; M]; M],
) -> [T; N]
where
    T: num_traits::Float,
{
    std::array::from_fn(|k| {
        velo_press.iter().fold(T::zero(), |sum, v| sum + v[k]) / T::from(M).unwrap()
    })
}

/// matrices `(C, Q)` of the semi-discretized equation `Q * dx/dt + C * x = f`.
/// The advection velocity is fixed to the one in `velo_press`
#[allow(clippy::type_complexity)]
fn matrices<T, const N: usize, const M: usize, const MM: usize>(
    dndx: &[[T; N]; M],
    volume: T,
    velo_press: &[[T; M]; M],
    myu: T,
    rho: T,
    tau: T,
) -> ([[[T; MM]; M]; M], [[[T; MM]; M]; M])
where
    T: num_traits::Float,
{
    const { assert!((N == 2 || N == 3) && M == N + 1 && MM == M * M) };
    let zero = T::zero();
    let dot = |a: &[T; N], b: &[T; N]| (0..N).fold(zero, |sum, k| sum + a[k] * b[k]);
    let velo: [[T; N]; M] = std::array::from_fn(|i| std::array::from_fn(|k| velo_press[i][k]));
    let velo_ave: [T; N] = average_velocity(velo_press);
    let velo_sum: [T; N] = std::array::from_fn(|k| velo.iter().fold(zero, |sum, v| sum + v[k]));
    let vol_node = volume / T::from(M).unwrap();
    // integral of the product of the shape functions `N_i * N_j` for `i != j`
    let vol_mass = volume / T::from(M * (M + 1)).unwrap();
    // integral of `u_a * u_b` divided by `vol_mass`
    let uu: [[T; N]; N] = std::array::from_fn(|a| {
        std::array::from_fn(|b| {
            velo.iter()
                .fold(velo_sum[a] * velo_sum[b], |sum, v| sum + v[a] * v[b])
        })
    });
    let mut c = [[[zero; MM]; M]; M];
    let mut q = [[[zero; MM]; M]; M];
    for (i_node, j_node) in itertools::iproduct!(0..M, 0..M) {
        let (gi, gj) = (&dndx[i_node], &dndx[j_node]);
        let gg = dot(gi, gj);
        let uu_gj: [T; N] = std::array::from_fn(|a| dot(&uu[a], gj));
        let advection = rho * vol_mass * (dot(gj, &velo_sum) + dot(gj, &velo[i_node]));
        let advection_supg = tau * rho * vol_mass * dot(gi, &uu_gj);
        let mass = rho
            * vol_mass
            * if i_node == j_node {
                T::one() + T::one()
            } else {
                T::one()
            };
        let mass_supg = tau * rho * vol_mass * (dot(gi, &velo_sum) + dot(gi, &velo[j_node]));
        let c = &mut c[i_node][j_node];
        let q = &mut q[i_node][j_node];
        for a in 0..N {
            for b in 0..N {
                c[a + M * b] = volume * myu * gj[a] * gi[b];
            }
            c[a + M * a] = c[a + M * a] + volume * myu * gg + advection + advection_supg;
            // pressure gradient and SUPG
            c[a + M * N] = -vol_node * gi[a] + tau * volume * dot(gi, &velo_ave) * gj[a];
            // incompressibility and PSPG for the advection
            c[N + M * a] = vol_node * gj[a] + tau * volume * dot(gj, &velo_ave) * gi[a];
            q[a + M * a] = mass + mass_supg;
            // PSPG for the inertia
            q[N + M * a] = tau * vol_node * gi[a];
        }
        c[N + M * N] = tau * volume / rho * gg;
    }
    (c, q)
}

/// See [`crate::tri2::navierstokes_newmark`]
///
/// * `tau` - stabilization parameter
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn newmark_simplex<T, const N: usize, const M: usize, const MM: usize>(
    dndx: &[[T; N]; M],
    volume: T,
    velo_press: &[[T; M]; M],
    acc_apress: &[[T; M]; M],
    myu: T,
    rho: T,
    gravity: &[T; N],
    dt: T,
    gamma: T,
    tau: T,
) -> ([[T; M]; M], [[[T; MM]; M]; M])
where
    T: num_traits::Float,
{
    use crate::eqn_solidlinear::mult_vec;
    let (c, q) = matrices::<T, N, M, MM>(dndx, volume, velo_press, myu, rho, tau);
    let predicted: [[T; M]; M] =
        std::array::from_fn(|i| std::array::from_fn(|k| velo_press[i][k] + dt * acc_apress[i][k]));
    let cx = mult_vec(&c, &predicted);
    let qa = mult_vec(&q, acc_apress);
    let velo_ave: [T; N] = average_velocity(velo_press);
    let dot = |a: &[T; N], b: &[T; N]| (0..N).fold(T::zero(), |sum, k| sum + a[k] * b[k]);
    let res = std::array::from_fn(|i| {
        // integral of the weight function for the momentum equation including SUPG
        let weight = volume / T::from(M).unwrap() + tau * volume * dot(&dndx[i], &velo_ave);
        std::array::from_fn(|k| {
            let force = if k < N {
                rho * weight * gravity[k]
            } else {
                tau * volume * dot(&dndx[i], gravity) // PSPG
            };
            force - cx[i][k] - qa[i][k]
        })
    });
    let emat = std::array::from_fn(|i| {
        std::array::from_fn(|j| std::array::from_fn(|k| q[i][j][k] + gamma * dt * c[i][j][k]))
    });
    (res, emat)
}

#[cfg(test)]
pub(crate) mod tests {
    use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};

    pub(crate) const MYU: f64 = 1.3;
    pub(crate) const RHO: f64 = 1.9;

    /// * `eval` - `(velo_press, acc_apress, gravity, dt, gamma) -> (res, emat)`
    ///   where the viscosity is [`MYU`] and the density is [`RHO`]
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_newmark<const N: usize, const M: usize, const MM: usize>(
        node2xyz: &[[f64; N]; M],
        volume: f64,
        eval: impl Fn(
            &[[f64; M]; M],
            &[[f64; M]; M],
            &[f64; N],
            f64,
            f64,
        ) -> ([[f64; M]; M], [[[f64; MM]; M]; M]),
    ) {
        let gravity: [f64; N] = std::array::from_fn(|i| 0.3 - 0.8 * i as f64);
        let (dt, zero) = (0.3, [[0.; M]; M]);
        for seed in 0..5 {
            let [x, a, da]: [[[f64; M]; M]; 3] = perturb_nodes(&[[0.; MM]; 3], 0.5, seed)
                .map(|v| std::array::from_fn(|i| std::array::from_fn(|k| v[i * M + k])));
            // change of the residual by the acceleration. This is exact for the backward Euler method
            let a1 = std::array::from_fn(|i| std::array::from_fn(|k| a[i][k] + da[i][k]));
            let (res0, emat) = eval(&x, &a, &gravity, dt, 1.);
            let (res1, _) = eval(&x, &a1, &gravity, dt, 1.);
            let dres = crate::eqn_solidlinear::mult_vec(&emat, &da);
            for (i, k) in itertools::iproduct!(0..M, 0..M) {
                assert_close(res0[i][k] - res1[i][k], dres[i][k], 1.0e-10);
            }
            // the matrix is linear for `gamma`, while the residual does not depend on it
            let (res2, emat2) = eval(&x, &a, &gravity, dt, 0.6);
            let (_, emat0) = eval(&x, &a, &gravity, dt, 0.);
            assert_eq!(res0, res2);
            for (i, j, k) in itertools::iproduct!(0..M, 0..M, 0..MM) {
                let v = 0.6 * emat[i][j][k] + 0.4 * emat0[i][j][k];
                assert_close(emat2[i][j][k], v, 1.0e-10);
            }
            // linear velocity `u = g * x + b` and constant pressure without acceleration
            let g = perturb_nodes(&[[0.; N]; N], 0.5, 100 + seed);
            let x = node2xyz.map(|p| {
                std::array::from_fn(|k| match k < N {
                    true => 0.2 + (0..N).map(|l| g[k][l] * p[l]).sum::<f64>(),
                    false => 0.7,
                })
            });
            let (res, _) = eval(&x, &zero, &gravity, dt, 1.);
            let ave: [f64; N] = super::average_velocity(&x);
            // the total force is the gravity and the advection `-rho * (u * grad) u`
            for k in 0..N {
                let sum: f64 = res.iter().map(|r| r[k]).sum();
                let advection: f64 = (0..N).map(|l| g[k][l] * ave[l]).sum();
                assert_close(sum, volume * RHO * (gravity[k] - advection), 1.0e-10);
            }
            // the violation of the incompressibility
            let sum: f64 = res.iter().map(|r| r[N]).sum();
            let div: f64 = (0..N).map(|k| g[k][k]).sum();
            assert_close(sum, -volume * div, 1.0e-10);
            // free fall
            let x = [std::array::from_fn(|k| if k < N { 0.4 } else { 0. }); M];
            let a = [std::array::from_fn(|k| if k < N { gravity[k] } else { 0. }); M];
            let (res, _) = eval(&x, &a, &gravity, dt, 1.);
            assert!(res.as_flattened().iter().all(|v| v.abs() < 1.0e-10));
            // uniform flow
            let x = [std::array::from_fn(|k| if k < N { 0.4 } else { 0. }); M];
            let (res, _) = eval(&x, &zero, &[0.; N], dt, 1.);
            assert!(res.as_flattened().iter().all(|v| v.abs() < 1.0e-10));
        }
    }

    /// The stabilization terms vanish if the momentum equation is satisfied
    fn check_consistency<const N: usize, const M: usize, const MM: usize>(
        dndx: &[[f64; N]; M],
        node2xyz: &[[f64; N]; M],
        volume: f64,
    ) {
        let gravity: [f64; N] = std::array::from_fn(|i| 0.3 - 0.8 * i as f64);
        for seed in 0..5 {
            // linear velocity `u = g * x + b` and pressure `p = dp * x`
            let g = perturb_nodes(&[[0.; N]; N], 0.5, 2 * seed);
            let [b, dp] = perturb_nodes(&[[0.; N]; 2], 0.5, 2 * seed + 1);
            let dot = |a: &[f64; N], b: &[f64; N]| -> f64 { (0..N).map(|k| a[k] * b[k]).sum() };
            let x: [[f64; M]; M] = node2xyz.map(|p| {
                std::array::from_fn(|k| {
                    if k < N {
                        dot(&g[k], &p) + b[k]
                    } else {
                        dot(&dp, &p)
                    }
                })
            });
            // `du/dt = gravity - (u * grad) u - grad(p) / rho`
            let a: [[f64; M]; M] = x.map(|x| {
                let u: [f64; N] = std::array::from_fn(|k| x[k]);
                std::array::from_fn(|k| {
                    if k < N {
                        gravity[k] - dot(&g[k], &u) - dp[k] / RHO
                    } else {
                        0.
                    }
                })
            });
            // `dt = 0` to evaluate the equation at the current time
            let eval = |tau: f64| {
                super::newmark_simplex::<f64, N, M, MM>(
                    dndx, volume, &x, &a, MYU, RHO, &gravity, 0., 1., tau,
                )
                .0
            };
            let (res0, res1) = (eval(0.), eval(0.7));
            for (i, k) in itertools::iproduct!(0..M, 0..M) {
                assert_close(res1[i][k], res0[i][k], 1.0e-10);
            }
        }
    }

    #[test]
    fn test_consistency() {
        let p = [[0.1, -0.2], [1.3, 0.1], [0.4, 0.9]];
        let (dldx, _) = crate::tri2::dldx(&p[0], &p[1], &p[2]);
        let dndx = std::array::from_fn(|i| [dldx[0][i], dldx[1][i]]);
        check_consistency::<2, 3, 9>(&dndx, &p, crate::tri2::area(&p[0], &p[1], &p[2]));
        let p = [
            [0.1, -0.2, 0.1],
            [1.3, 0.1, -0.1],
            [0.4, 0.9, 0.2],
            [0.3, 0.2, 1.1],
        ];
        let vol = crate::tet::volume(&p[0], &p[1], &p[2], &p[3]);
        check_consistency::<3, 4, 16>(&crate::tet::dndx(&p).unwrap(), &p, vol);
    }
}

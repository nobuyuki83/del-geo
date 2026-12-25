//! Stokes equation of the incompressible viscous flow shared by the 2D and 3D elements.
//!
//! This is a port of the element-independent part of `fem_stokes.cpp` in delfem2.
//!
//! The velocity `u` and the pressure `p` are both linear in the simplex (P1-P1 element)
//! with the pressure stabilization. The equations are
//! * `rho * du/dt - alpha * laplacian(u) - grad(p) = force`
//! * `div(u) = 0`
//!
//! Note that the sign of `p` is **opposite** to the physical pressure, which makes the matrix symmetric.
//!
//! The degrees of freedom of a node are `[u_x, u_y, p]` in 2D and `[u_x, u_y, u_z, p]` in 3D.
//! In the functions below, `N` is the dimension of the space, `M = N + 1` is the number of the nodes
//! and also the number of the degrees of freedom in a node, and `MM = M * M`.

/// coefficient matrix of the static Stokes equation
fn emat_simplex<T, const N: usize, const M: usize, const MM: usize>(
    dndx: &[[T; N]; M],
    volume: T,
    alpha: T,
) -> [[[T; MM]; M]; M]
where
    T: num_traits::Float,
{
    const { assert!((N == 2 || N == 3) && M == N + 1 && MM == M * M) };
    let real = |v: i32| T::from(v).unwrap();
    // coefficient of the pressure stabilization
    let tau = {
        // Diameter of the circle or the sphere (up to a constant) with the same volume.
        // `pi` is approximated as 3.14 in the same way as delfem2
        let v = volume / (real(314) / real(100));
        let h = real(2) * if N == 2 { v.sqrt() } else { v.cbrt() };
        -h * h / (alpha * real(10))
    };
    let coupling = volume / T::from(M).unwrap();
    let mut emat = [[[T::zero(); MM]; M]; M];
    for (i_node, j_node) in itertools::iproduct!(0..M, 0..M) {
        let (gi, gj) = (&dndx[i_node], &dndx[j_node]);
        let laplace = volume * (0..N).fold(T::zero(), |sum, k| sum + gi[k] * gj[k]);
        let e = &mut emat[i_node][j_node];
        for k in 0..N {
            e[k + M * k] = alpha * laplace;
            e[k + M * N] = coupling * gi[k];
            e[N + M * k] = coupling * gj[k];
        }
        e[N + M * N] = tau * laplace;
    }
    emat
}

/// residual of the static Stokes equation
fn residual<T, const N: usize, const M: usize, const MM: usize>(
    emat: &[[[T; MM]; M]; M],
    volume: T,
    velo_press: &[[T; M]; M],
    force: &[T; N],
) -> [[T; M]; M]
where
    T: num_traits::Float,
{
    let node_volume = volume / T::from(M).unwrap();
    crate::eqn_solidlinear::mult_vec(emat, velo_press).map(|r| {
        std::array::from_fn(|k| {
            if k < N {
                node_volume * force[k] - r[k]
            } else {
                -r[k]
            }
        })
    })
}

/// See [`crate::tri2::stokes_static`]
#[allow(clippy::type_complexity)]
pub(crate) fn static_simplex<T, const N: usize, const M: usize, const MM: usize>(
    dndx: &[[T; N]; M],
    volume: T,
    velo_press: &[[T; M]; M],
    alpha: T,
    force: &[T; N],
) -> ([[T; M]; M], [[[T; MM]; M]; M])
where
    T: num_traits::Float,
{
    let emat = emat_simplex(dndx, volume, alpha);
    (residual(&emat, volume, velo_press, force), emat)
}

/// See [`crate::tri2::stokes_newmark`]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn newmark_simplex<T, const N: usize, const M: usize, const MM: usize>(
    dndx: &[[T; N]; M],
    volume: T,
    velo_press: &[[T; M]; M],
    acc_apress: &[[T; M]; M],
    alpha: T,
    rho: T,
    force: &[T; N],
    dt: T,
    gamma: T,
) -> ([[T; M]; M], [[[T; MM]; M]; M])
where
    T: num_traits::Float,
{
    let predicted: [[T; M]; M] =
        std::array::from_fn(|i| std::array::from_fn(|k| velo_press[i][k] + dt * acc_apress[i][k]));
    let (mut res, emat) = static_simplex(dndx, volume, &predicted, alpha, force);
    let mut emat = emat.map(|row| row.map(|e| e.map(|v| gamma * dt * v)));
    let mass = crate::eqn_solidlinear::consistent_mass_simplex::<T, M>(rho * volume);
    // there is no mass for the pressure
    for (i_node, j_node, k) in itertools::iproduct!(0..M, 0..M, 0..N) {
        let m = mass[i_node][j_node];
        res[i_node][k] = res[i_node][k] - m * acc_apress[j_node][k];
        let v = &mut emat[i_node][j_node][k + M * k];
        *v = *v + m;
    }
    (res, emat)
}

#[cfg(test)]
pub(crate) mod tests {
    use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};

    pub(crate) const ALPHA: f64 = 1.3;
    pub(crate) const RHO: f64 = 1.9;

    fn force<const N: usize>() -> [f64; N] {
        std::array::from_fn(|i| 0.3 - 0.8 * i as f64)
    }

    /// `a + s * b`
    fn add_scaled<const M: usize>(a: &[[f64; M]; M], s: f64, b: &[[f64; M]; M]) -> [[f64; M]; M] {
        std::array::from_fn(|i| std::array::from_fn(|k| a[i][k] + s * b[i][k]))
    }

    /// check `res0 - res1 = emat * d`
    fn check_linear<const M: usize, const MM: usize>(
        (res0, emat): &([[f64; M]; M], [[[f64; MM]; M]; M]),
        res1: &[[f64; M]; M],
        d: &[[f64; M]; M],
    ) {
        let dres = crate::eqn_solidlinear::mult_vec(emat, d);
        for (i, k) in itertools::iproduct!(0..M, 0..M) {
            assert_close(res0[i][k] - res1[i][k], dres[i][k], 1.0e-10);
        }
    }

    /// * `eval` - `(velo_press, force) -> (res, emat)` where the viscosity is [`ALPHA`]
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_static<const N: usize, const M: usize, const MM: usize>(
        node2xyz: &[[f64; N]; M],
        volume: f64,
        eval: impl Fn(&[[f64; M]; M], &[f64; N]) -> ([[f64; M]; M], [[[f64; MM]; M]; M]),
    ) {
        let force = force::<N>();
        for seed in 0..5 {
            let [x, d] = perturb_nodes(&[[0.; MM]; 2], 0.5, seed)
                .map(|v| std::array::from_fn(|i| std::array::from_fn(|k| v[i * M + k])));
            let out = eval(&x, &force);
            check_linear(&out, &eval(&add_scaled(&x, 1., &d), &force).0, &d);
            for (i, j, k, l) in itertools::iproduct!(0..M, 0..M, 0..M, 0..M) {
                assert_close(out.1[i][j][k + M * l], out.1[j][i][l + M * k], 1.0e-12);
            }
            // the viscous and the pressure forces are balanced in the element
            for k in 0..N {
                let sum: f64 = out.0.iter().map(|r| r[k]).sum();
                assert_close(sum, volume * force[k], 1.0e-10);
            }
            // linear velocity `u = a * x` and constant pressure
            let a = perturb_nodes(&[[0.; N]; N], 0.5, 100 + seed);
            let press = 0.7;
            let x = node2xyz.map(|p| {
                std::array::from_fn(|k| match k < N {
                    true => (0..N).map(|l| a[k][l] * p[l]).sum(),
                    false => press,
                })
            });
            let (res, _) = eval(&x, &[0.; N]);
            let div: f64 = (0..N).map(|k| a[k][k]).sum();
            for r in &res {
                assert_close(r[N], -volume * div / M as f64, 1.0e-10);
            }
            // virtual work for the velocity `x` is `-(alpha * |a|^2 + press * div) * volume`
            let work: f64 = itertools::iproduct!(0..M, 0..N)
                .map(|(i, k)| res[i][k] * x[i][k])
                .sum();
            let sqnorm: f64 = a.as_flattened().iter().map(|v| v * v).sum();
            assert_close(work, -volume * (ALPHA * sqnorm + press * div), 1.0e-10);
        }
    }

    /// * `eval_static` - `(velo_press, force) -> res`
    /// * `eval` - `(velo_press, acc_apress, force, dt, gamma) -> (res, emat)`
    ///
    /// where the viscosity is [`ALPHA`] and the density is [`RHO`]
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_newmark<const N: usize, const M: usize, const MM: usize>(
        volume: f64,
        eval_static: impl Fn(&[[f64; M]; M], &[f64; N]) -> [[f64; M]; M],
        eval: impl Fn(
            &[[f64; M]; M],
            &[[f64; M]; M],
            &[f64; N],
            f64,
            f64,
        ) -> ([[f64; M]; M], [[[f64; MM]; M]; M]),
    ) {
        let (force, dt, gamma) = (force::<N>(), 0.3, 0.6);
        let zero = [[0.; M]; M];
        for seed in 0..5 {
            let [x, a, da] = perturb_nodes(&[[0.; MM]; 3], 0.5, seed)
                .map(|v| std::array::from_fn(|i| std::array::from_fn(|k| v[i * M + k])));
            // the residual is the static one if there is no acceleration
            let (res0, _) = eval(&x, &zero, &force, dt, gamma);
            let res1 = eval_static(&x, &force);
            for (i, k) in itertools::iproduct!(0..M, 0..M) {
                assert_close(res0[i][k], res1[i][k], 1.0e-10);
            }
            // The value at the end of the time step changes by `gamma * dt * da`.
            // `dt * da` in the prediction is cancelled
            let x1 = add_scaled(&x, (gamma - 1.) * dt, &da);
            let (res1, _) = eval(&x1, &add_scaled(&a, 1., &da), &force, dt, gamma);
            check_linear(&eval(&x, &a, &force, dt, gamma), &res1, &da);
        }
        // uniform acceleration by the force
        let acc = [std::array::from_fn(|k| if k < N { force[k] / RHO } else { 0. }); M];
        let (res, emat) = eval(&zero, &acc, &force, dt, gamma);
        assert!(res.as_flattened().iter().all(|v| v.abs() < 1.0e-10));
        let sum: f64 = emat.as_flattened().iter().map(|e| e[0]).sum();
        assert_close(sum, RHO * volume, 1.0e-10);
    }
}

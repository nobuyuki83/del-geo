//! Linear elasticity of isotropic solids shared by the 2D and 3D elements.
//!
//! This is a port of the element-independent part of `fem_solidlinear.cpp` in delfem2.
//!
//! `N` is the dimension of the space (2 or 3). The 2D solid is in the plane strain condition.
//! `lambda` and `myu` are the Lamé parameters. Note that many functions in delfem2 take them in the
//! opposite order.

/// Cauchy stress `lambda * tr(e) * I + 2 * myu * e` where `e` is the infinitesimal strain
///
/// * `dudx[i_dim][j_dim]` - gradient of the displacement `d u[i_dim] / d x[j_dim]`
pub fn stress<T, const N: usize>(dudx: &[[T; N]; N], lambda: T, myu: T) -> [[T; N]; N]
where
    T: num_traits::Float,
{
    let tr = (0..N).fold(T::zero(), |sum, i| sum + dudx[i][i]);
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let s = myu * (dudx[i][j] + dudx[j][i]);
            if i == j { s + lambda * tr } else { s }
        })
    })
}

/// add the stiffness matrix at a quadrature point
///
/// * `ddw[i_node][j_node]` - stiffness matrix (column-major matrix)
/// * `dndx[i_node][i_dim]` - gradient of the shape functions
/// * `weight` - volume of the quadrature point
pub fn add_ddw<T, const N: usize, const NN: usize, const NNODE: usize>(
    ddw: &mut [[[T; NN]; NNODE]; NNODE],
    dndx: &[[T; N]; NNODE],
    lambda: T,
    myu: T,
    weight: T,
) where
    T: num_traits::Float,
{
    const { assert!(NN == N * N) };
    for (i_node, j_node) in itertools::iproduct!(0..NNODE, 0..NNODE) {
        let (gi, gj) = (&dndx[i_node], &dndx[j_node]);
        let dot = (0..N).fold(T::zero(), |sum, k| sum + gi[k] * gj[k]);
        for (i_dim, j_dim) in itertools::iproduct!(0..N, 0..N) {
            let mut v = lambda * gi[i_dim] * gj[j_dim] + myu * gj[i_dim] * gi[j_dim];
            if i_dim == j_dim {
                v = v + myu * dot;
            }
            let k = &mut ddw[i_node][j_node][i_dim + N * j_dim];
            *k = *k + weight * v;
        }
    }
}

/// product of the element matrix and the nodal vectors
pub(crate) fn mult_vec<T, const N: usize, const NN: usize, const NNODE: usize>(
    emat: &[[[T; NN]; NNODE]; NNODE],
    v: &[[T; N]; NNODE],
) -> [[T; N]; NNODE]
where
    T: num_traits::Float,
{
    const { assert!(NN == N * N) };
    std::array::from_fn(|i_node| {
        std::array::from_fn(|i_dim| {
            itertools::iproduct!(0..NNODE, 0..N).fold(T::zero(), |sum, (j_node, j_dim)| {
                sum + emat[i_node][j_node][i_dim + N * j_dim] * v[j_node][j_dim]
            })
        })
    })
}

/// potential energy `0.5 * u^T * K * u - f^T * u` and its gradient `K * u - f`
///
/// * `ddw` - stiffness matrix `K`
/// * `force` - external force `f`
/// * `disp` - displacement `u`
pub(crate) fn wdw_from_ddw<T, const N: usize, const NN: usize, const NNODE: usize>(
    ddw: &[[[T; NN]; NNODE]; NNODE],
    force: &[[T; N]; NNODE],
    disp: &[[T; N]; NNODE],
) -> (T, [[T; N]; NNODE])
where
    T: num_traits::Float,
{
    let half = T::one() / (T::one() + T::one());
    let mut w = T::zero();
    let mut dw = mult_vec(ddw, disp);
    for (i_node, i_dim) in itertools::iproduct!(0..NNODE, 0..N) {
        let (ku, f) = (dw[i_node][i_dim], force[i_node][i_dim]);
        w = w + (half * ku - f) * disp[i_node][i_dim];
        dw[i_node][i_dim] = ku - f;
    }
    (w, dw)
}

/// residual and coefficient matrix of the Newmark-beta method whose unknown is
/// the increment of the acceleration
///
/// * `stiff` - stiffness matrix `K`
/// * `mass[i_node][j_node]` - mass matrix `M`, which is common for all the dimensions
/// * `force` - external force `f`
/// * `is_initial` - see [`crate::tri2::solidlinear_newmark_beta`]
///
/// # Return
/// `(f - K * u - M * a, M + beta * dt^2 * K)`
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn newmark_beta<T, const N: usize, const NN: usize, const NNODE: usize>(
    stiff: &[[[T; NN]; NNODE]; NNODE],
    mass: &[[T; NNODE]; NNODE],
    force: &[[T; N]; NNODE],
    disp: &[[T; N]; NNODE],
    velo: &[[T; N]; NNODE],
    acc: &[[T; N]; NNODE],
    dt: T,
    beta: T,
    is_initial: bool,
) -> ([[T; N]; NNODE], [[[T; NN]; NNODE]; NNODE])
where
    T: num_traits::Float,
{
    let half = T::one() / (T::one() + T::one());
    let disp = if is_initial {
        std::array::from_fn(|i_node| {
            std::array::from_fn(|i_dim| {
                disp[i_node][i_dim] + dt * velo[i_node][i_dim] + half * dt * dt * acc[i_node][i_dim]
            })
        })
    } else {
        *disp
    };
    let ku = mult_vec(stiff, &disp);
    let res = std::array::from_fn(|i_node| {
        std::array::from_fn(|i_dim| {
            let ma = (0..NNODE).fold(T::zero(), |sum, j_node| {
                sum + mass[i_node][j_node] * acc[j_node][i_dim]
            });
            force[i_node][i_dim] - ku[i_node][i_dim] - ma
        })
    });
    let mut emat = stiff.map(|row| row.map(|k| k.map(|v| beta * dt * dt * v)));
    for (i_node, j_node, i_dim) in itertools::iproduct!(0..NNODE, 0..NNODE, 0..N) {
        let v = &mut emat[i_node][j_node][i_dim + N * i_dim];
        *v = *v + mass[i_node][j_node];
    }
    (res, emat)
}

/// consistent mass matrix of the linear simplex (triangle for `NNODE = 3`, tetrahedron for `NNODE = 4`)
///
/// * `mass` - total mass of the element
pub(crate) fn consistent_mass_simplex<T, const NNODE: usize>(mass: T) -> [[T; NNODE]; NNODE]
where
    T: num_traits::Float,
{
    let off_diagonal = mass / T::from(NNODE * (NNODE + 1)).unwrap();
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                off_diagonal + off_diagonal
            } else {
                off_diagonal
            }
        })
    })
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};

    /// displacement `u = a * x + b`
    pub(crate) fn linear_disp<const N: usize, const NNODE: usize>(
        p: &[[f64; N]; NNODE],
        a: &[[f64; N]; N],
        b: &[f64; N],
    ) -> [[f64; N]; NNODE] {
        p.map(|x| std::array::from_fn(|i| b[i] + (0..N).map(|j| a[i][j] * x[j]).sum::<f64>()))
    }

    /// check the energy for a uniform strain, and the potential energy and the
    /// resultant force of the gravity
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_static<const N: usize, const NN: usize, const NNODE: usize>(
        p_ini: &[[f64; N]; NNODE],
        volume: f64,
        eval: impl Fn(
            &[[f64; N]; NNODE],
            f64,
            f64,
            f64,
            &[f64; N],
        ) -> (f64, [[f64; N]; NNODE], [[[f64; NN]; NNODE]; NNODE]),
    ) {
        let (lambda, myu, rho) = (1.3, 0.7, 1.9);
        let gravity: [f64; N] = std::array::from_fn(|i| 0.3 - 0.8 * i as f64);
        let zero = [0.; N];
        for seed in 0..5 {
            // derivatives
            let disp = perturb_nodes(&[[0.; N]; NNODE], 0.5, seed);
            crate::eqn_solidhyper::tests::check_wdwddw(&disp, |u| {
                eval(u, lambda, myu, rho, &gravity)
            });
            // uniform strain
            let a = perturb_nodes(&[[0.; N]; N], 0.5, 100 + seed);
            let s = stress(&a, lambda, myu);
            let density: f64 = itertools::iproduct!(0..N, 0..N)
                .map(|(i, j)| 0.5 * s[i][j] * a[i][j])
                .sum();
            let disp = linear_disp(p_ini, &a, &gravity);
            let (w, dw, _) = eval(&disp, lambda, myu, rho, &zero);
            assert_close(w, volume * density, 1.0e-10);
            for i in 0..N {
                assert!(dw.iter().map(|g| g[i]).sum::<f64>().abs() < 1.0e-10);
            }
            // infinitesimal rigid motion
            let skew = std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] - a[j][i]));
            let disp = linear_disp(p_ini, &skew, &gravity);
            let (w, dw, _) = eval(&disp, lambda, myu, rho, &zero);
            assert!(w.abs() < 1.0e-10);
            assert!(dw.as_flattened().iter().all(|v| v.abs() < 1.0e-10));
        }
        // gravity
        let disp = [[0.4; N]; NNODE];
        let (w, dw, _) = eval(&disp, lambda, myu, rho, &gravity);
        assert_close(
            w,
            -volume * rho * 0.4 * gravity.iter().sum::<f64>(),
            1.0e-10,
        );
        for i in 0..N {
            let sum: f64 = dw.iter().map(|g| g[i]).sum();
            assert_close(sum, -volume * rho * gravity[i], 1.0e-10);
        }
    }

    /// check the consistency of the residual and the coefficient matrix of the Newmark-beta method
    ///
    /// * `eval_static` - `(disp, rho, gravity) -> dw`
    /// * `eval` - `(disp, velo, acc, rho, gravity, dt, beta, is_initial) -> (res, emat)`
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_newmark_beta<const N: usize, const NN: usize, const NNODE: usize>(
        volume: f64,
        eval_static: impl Fn(&[[f64; N]; NNODE], f64, &[f64; N]) -> [[f64; N]; NNODE],
        eval: impl Fn(
            &[[f64; N]; NNODE],
            &[[f64; N]; NNODE],
            &[[f64; N]; NNODE],
            f64,
            &[f64; N],
            f64,
            f64,
            bool,
        ) -> ([[f64; N]; NNODE], [[[f64; NN]; NNODE]; NNODE]),
    ) {
        let (rho, dt, beta) = (1.9, 0.3, 0.25);
        let gravity: [f64; N] = std::array::from_fn(|i| 0.3 - 0.8 * i as f64);
        let zero = [[0.; N]; NNODE];
        for seed in 0..5 {
            let [disp, velo, acc]: [[[f64; N]; NNODE]; 3] =
                std::array::from_fn(|i| perturb_nodes(&zero, 0.5, seed * 3 + i as u64));
            let (res, emat) = eval(&disp, &velo, &acc, rho, &gravity, dt, beta, false);
            // the residual is the static one if there is no acceleration
            let (res0, _) = eval(&disp, &velo, &zero, rho, &gravity, dt, beta, false);
            let dw = eval_static(&disp, rho, &gravity);
            for (i_node, i_dim) in itertools::iproduct!(0..NNODE, 0..N) {
                assert_close(res0[i_node][i_dim], -dw[i_node][i_dim], 1.0e-10);
            }
            // the element matrix predicts the change of the residual when the acceleration is updated
            let da = perturb_nodes(&zero, 0.5, 100 + seed);
            let update = |x: &[[f64; N]; NNODE], s: f64| -> [[f64; N]; NNODE] {
                std::array::from_fn(|i| std::array::from_fn(|j| x[i][j] + s * da[i][j]))
            };
            let (disp1, acc1) = (update(&disp, beta * dt * dt), update(&acc, 1.));
            let (res1, _) = eval(&disp1, &velo, &acc1, rho, &gravity, dt, beta, false);
            let dres = mult_vec(&emat, &da);
            for (i, j) in itertools::iproduct!(0..NNODE, 0..N) {
                assert_close(res[i][j] - res1[i][j], dres[i][j], 1.0e-10);
            }
            // the initial iteration uses the displacement predicted from the previous time step
            let disp2 = std::array::from_fn(|i| {
                std::array::from_fn(|j| disp[i][j] + dt * velo[i][j] + 0.5 * dt * dt * acc[i][j])
            });
            let (res2, _) = eval(&disp2, &velo, &acc, rho, &gravity, dt, beta, false);
            let (res3, _) = eval(&disp, &velo, &acc, rho, &gravity, dt, beta, true);
            for (i, j) in itertools::iproduct!(0..NNODE, 0..N) {
                assert_close(res3[i][j], res2[i][j], 1.0e-10);
            }
        }
        // no internal and inertial force in the free fall
        let fall = [gravity; NNODE];
        let (res, emat) = eval(&zero, &zero, &fall, rho, &gravity, dt, beta, false);
        assert!(res.as_flattened().iter().all(|v| v.abs() < 1.0e-10));
        // sum of the mass
        let sum: f64 = emat.as_flattened().iter().map(|m| m[0]).sum();
        assert_close(sum, rho * volume, 1.0e-10);
    }

    /// the 2D solid is the 3D solid without the out-of-plane strain
    #[test]
    fn test_stress_plane_strain() {
        let a = [[0.3, -0.2], [0.5, 0.1]];
        let s2 = stress(&a, 1.3, 0.7);
        let s3 = stress(&[[0.3, -0.2, 0.], [0.5, 0.1, 0.], [0.; 3]], 1.3, 0.7);
        for (i, j) in itertools::iproduct!(0..2, 0..2) {
            assert_close(s2[i][j], s3[i][j], 1.0e-12);
        }
        assert_close(s2[0][0], 1.3 * 0.4 + 2. * 0.7 * 0.3, 1.0e-12);
        assert_close(s2[0][1], 0.7 * 0.3, 1.0e-12);
        assert_close(s3[2][2], 1.3 * 0.4, 1.0e-12);
    }
}

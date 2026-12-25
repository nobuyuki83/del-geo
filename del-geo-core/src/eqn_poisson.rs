//! Poisson and diffusion equations of a scalar field shared by the 2D and 3D elements.
//!
//! This is a port of the element-independent part of `fem_poisson.cpp` in delfem2.
//!
//! * Poisson equation: `-alpha * laplacian(value) = source`
//! * diffusion equation: `rho * d value / dt - alpha * laplacian(value) = source`

/// add the stiffness matrix at a quadrature point
///
/// * `ddw[i_node][j_node]` - stiffness matrix
/// * `dndx[i_node][i_dim]` - gradient of the shape functions
/// * `alpha` - diffusion coefficient
/// * `weight` - volume of the quadrature point
pub fn add_ddw<T, const N: usize, const NNODE: usize>(
    ddw: &mut [[[T; 1]; NNODE]; NNODE],
    dndx: &[[T; N]; NNODE],
    alpha: T,
    weight: T,
) where
    T: num_traits::Float,
{
    for (i_node, j_node) in itertools::iproduct!(0..NNODE, 0..NNODE) {
        let dot = (0..N).fold(T::zero(), |sum, k| sum + dndx[i_node][k] * dndx[j_node][k]);
        let v = &mut ddw[i_node][j_node][0];
        *v = *v + weight * alpha * dot;
    }
}

fn mult_vec<T, const NNODE: usize>(emat: &[[[T; 1]; NNODE]; NNODE], v: &[T; NNODE]) -> [T; NNODE]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| (0..NNODE).fold(T::zero(), |sum, j| sum + emat[i][j][0] * v[j]))
}

/// energy `0.5 * u^T * K * u - f^T * u`, its gradient and hessian for the linear simplex
/// (triangle for `NNODE = 3`, tetrahedron for `NNODE = 4`)
#[allow(clippy::type_complexity)]
pub(crate) fn wdwddw_simplex<T, const N: usize, const NNODE: usize>(
    dndx: &[[T; N]; NNODE],
    volume: T,
    value: &[T; NNODE],
    alpha: T,
    source: T,
) -> (T, [T; NNODE], [[[T; 1]; NNODE]; NNODE])
where
    T: num_traits::Float,
{
    let half = T::one() / (T::one() + T::one());
    let force = source * volume / T::from(NNODE).unwrap();
    let mut ddw = [[[T::zero(); 1]; NNODE]; NNODE];
    add_ddw(&mut ddw, dndx, alpha, volume);
    let ku = mult_vec(&ddw, value);
    let w = (0..NNODE).fold(T::zero(), |sum, i| sum + (half * ku[i] - force) * value[i]);
    (w, ku.map(|v| v - force), ddw)
}

/// residual and coefficient matrix of the Newmark method for the diffusion equation on the linear simplex.
/// See [`crate::tri2::diffusion_newmark`]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn diffusion_newmark_simplex<T, const N: usize, const NNODE: usize>(
    dndx: &[[T; N]; NNODE],
    volume: T,
    value: &[T; NNODE],
    velo: &[T; NNODE],
    alpha: T,
    rho: T,
    source: T,
    dt: T,
    gamma: T,
) -> ([T; NNODE], [[[T; 1]; NNODE]; NNODE])
where
    T: num_traits::Float,
{
    let value = std::array::from_fn(|i| value[i] + dt * velo[i]);
    let (_, dw, ddw) = wdwddw_simplex(dndx, volume, &value, alpha, source);
    let mass = crate::eqn_solidlinear::consistent_mass_simplex::<T, NNODE>(rho * volume);
    let res = std::array::from_fn(|i| (0..NNODE).fold(-dw[i], |sum, j| sum - mass[i][j] * velo[j]));
    let emat =
        std::array::from_fn(|i| std::array::from_fn(|j| [mass[i][j] + gamma * dt * ddw[i][j][0]]));
    (res, emat)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};

    pub(crate) const ALPHA: f64 = 1.3;
    pub(crate) const RHO: f64 = 1.9;

    /// * `eval` - `(value, source) -> (w, dw, ddw)` where the diffusion coefficient is [`ALPHA`]
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_poisson<const N: usize, const NNODE: usize>(
        node2xyz: &[[f64; N]; NNODE],
        volume: f64,
        eval: impl Fn(&[f64; NNODE], f64) -> (f64, [f64; NNODE], [[[f64; 1]; NNODE]; NNODE]),
    ) {
        for seed in 0..5 {
            let value = perturb_nodes(&[[0.]; NNODE], 0.5, seed);
            crate::eqn_solidhyper::tests::check_wdwddw(&value, |u| {
                let (w, dw, ddw) = eval(&u.map(|v| v[0]), 0.7);
                (w, dw.map(|v| [v]), ddw)
            });
            // linear field
            let [grad] = perturb_nodes(&[[0.; N]], 0.5, 100 + seed);
            let value = node2xyz.map(|p| 0.2 + (0..N).map(|k| grad[k] * p[k]).sum::<f64>());
            let (w, dw, _) = eval(&value, 0.);
            let sqnorm: f64 = grad.iter().map(|v| v * v).sum();
            assert_close(w, 0.5 * ALPHA * volume * sqnorm, 1.0e-10);
            assert!(dw.iter().sum::<f64>().abs() < 1.0e-10);
        }
        // constant field
        let (w, dw, _) = eval(&[0.4; NNODE], 0.7);
        assert_close(w, -0.4 * 0.7 * volume, 1.0e-10);
        assert_close(dw.iter().sum(), -0.7 * volume, 1.0e-10);
    }

    /// * `eval_static` - `(value, source) -> dw`
    /// * `eval` - `(value, velo, source, dt, gamma) -> (res, emat)`
    ///
    /// where the diffusion coefficient is [`ALPHA`] and the density is [`RHO`]
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_diffusion_newmark<const NNODE: usize>(
        volume: f64,
        eval_static: impl Fn(&[f64; NNODE], f64) -> [f64; NNODE],
        eval: impl Fn(
            &[f64; NNODE],
            &[f64; NNODE],
            f64,
            f64,
            f64,
        ) -> ([f64; NNODE], [[[f64; 1]; NNODE]; NNODE]),
    ) {
        let (source, dt, gamma) = (0.7, 0.3, 0.6);
        for seed in 0..5 {
            let [value, velo, dvelo]: [[f64; NNODE]; 3] =
                perturb_nodes(&[[0.; NNODE]; 3], 0.5, seed);
            let (res, emat) = eval(&value, &velo, source, dt, gamma);
            // the residual is the static one if there is no velocity
            let (res0, _) = eval(&value, &[0.; NNODE], source, dt, gamma);
            let dw = eval_static(&value, source);
            // residual after the update `velo += dvelo`, `value += gamma * dt * dvelo`
            let velo1 = std::array::from_fn(|i| velo[i] + dvelo[i]);
            // cancel `dt * dvelo` in the predictor
            let value1 = std::array::from_fn(|i| value[i] + (gamma - 1.) * dt * dvelo[i]);
            let (res1, _) = eval(&value1, &velo1, source, dt, gamma);
            let dres = mult_vec(&emat, &dvelo);
            for i in 0..NNODE {
                assert_close(res0[i], -dw[i], 1.0e-10);
                assert_close(res[i] - res1[i], dres[i], 1.0e-10);
            }
        }
        // uniform field changes at the rate of `source / rho`
        let (res, emat) = eval(&[0.4; NNODE], &[source / RHO; NNODE], source, dt, gamma);
        assert!(res.iter().all(|v| v.abs() < 1.0e-10));
        assert_close(
            emat.as_flattened().as_flattened().iter().sum(),
            RHO * volume,
            1.0e-10,
        );
    }
}

//! Constitutive equations of finite-strain elasto-plastic solids in the plane strain condition.
//!
//! The deformation gradient is decomposed into the elastic and plastic parts as `F = Fe * Fp`.
//! The elasticity is the quadratic energy of the Hencky (logarithmic) strain, and the plasticity is
//! the von Mises (J2) model with the linear isotropic hardening. The yield condition is written with
//! the Kirchhoff stress. The plastic flow is solved by the radial return mapping of the principal
//! Hencky strains, which are computed by the SVD of the trial elastic deformation gradient.
//!
//! The 2D solid is a 3D solid whose *total* stretch in the out-of-plane direction is one.
//! The elastic and plastic out-of-plane stretches are not one in general.
//!
//! The return mapping is the minimization of the elastic energy plus the plastic dissipation
//! w.r.t. the plastic flow. Hence, the stress is the gradient of this *incremental potential*
//! w.r.t. the deformation gradient, and the consistent tangent is its (symmetric) hessian.
//!
//! The functions here have no side effect. During the Newton iterations, always give the plastic
//! state at the beginning of the time step, and accept the new state after the convergence.

/// material parameters
#[derive(Clone, Copy, Debug)]
pub struct Material<T> {
    /// 1st Lamé parameter
    pub lambda: T,
    /// 2nd Lamé parameter (shear modulus)
    pub myu: T,
    /// initial yield stress for the von Mises equivalent stress
    pub yield_stress: T,
    /// linear isotropic hardening modulus. Zero for the perfect plasticity
    pub hardening: T,
}

/// history variables stored at each quadrature point
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlasticState<T> {
    /// in-plane part of the plastic deformation gradient `Fp[i_dim][j_dim]`
    pub fp: [[T; 2]; 2],
    /// out-of-plane part of the plastic deformation gradient
    pub fp_zz: T,
    /// accumulated equivalent plastic strain
    pub alpha: T,
}

impl<T> PlasticState<T>
where
    T: num_traits::Float,
{
    /// state without plastic deformation
    pub fn new() -> Self {
        let (zero, one) = (T::zero(), T::one());
        Self {
            fp: [[one, zero], [zero, one]],
            fp_zz: one,
            alpha: zero,
        }
    }
}

impl<T> Default for PlasticState<T>
where
    T: num_traits::Float,
{
    fn default() -> Self {
        Self::new()
    }
}

/// result of [`return_mapping_hencky`]
#[derive(Clone, Copy, Debug)]
pub struct ReturnMapping<T> {
    /// incremental potential, i.e., elastic energy density plus the plastic work of this step
    pub w: T,
    /// principal Kirchhoff stress. This is the gradient of `w` w.r.t. the trial strain
    pub tau: [T; 3],
    /// derivative of `tau` w.r.t. the trial strain (symmetric)
    pub dtau: [[T; 3]; 3],
    /// principal elastic Hencky strain after the plastic flow
    pub hencky: [T; 3],
    /// increment of the equivalent plastic strain. Zero if the step is elastic
    pub dgamma: T,
    /// ratio of the deviatoric strain after and before the plastic flow. One if the step is elastic
    pub ratio: T,
}

/// radial return mapping in the space of the principal Hencky strain
///
/// * `hencky_trial` - principal elastic Hencky strain assuming no plastic flow in this step
/// * `alpha` - accumulated equivalent plastic strain at the beginning of the step
pub fn return_mapping_hencky<T>(
    hencky_trial: &[T; 3],
    alpha: T,
    material: &Material<T>,
) -> ReturnMapping<T>
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let three = two + one;
    let six = three + three;
    let Material {
        lambda,
        myu,
        yield_stress,
        hardening,
    } = *material;
    let trace = hencky_trial[0] + hencky_trial[1] + hencky_trial[2];
    let mean = trace / three;
    let dev = hencky_trial.map(|h| h - mean);
    let dev_sq = dev[0] * dev[0] + dev[1] * dev[1] + dev[2] * dev[2];
    // von Mises equivalent stress of the trial state
    let q = six.sqrt() * myu * dev_sq.sqrt();
    let yield_current = yield_stress + hardening * alpha;
    let is_plastic = q > yield_current;
    let (dgamma, ratio) = if is_plastic {
        let dgamma = (q - yield_current) / (three * myu + hardening);
        (dgamma, one - three * myu * dgamma / q)
    } else {
        (zero, one)
    };
    let hencky = dev.map(|d| mean + ratio * d);
    let tau = hencky.map(|h| two * myu * h + lambda * trace);
    // coefficient of `dev * dev^T` from the derivative of `ratio`
    let coeff = if is_plastic {
        -two * myu * (three * myu / (three * myu + hardening)) * yield_current * six * myu * myu
            / (q * q * q)
    } else {
        zero
    };
    let dtau = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let delta = if i == j { one } else { zero };
            lambda
                + two * myu / three
                + two * myu * ratio * (delta - one / three)
                + coeff * dev[i] * dev[j]
        })
    });
    let hencky_sq = hencky.iter().fold(zero, |sum, &h| sum + h * h);
    let w = myu * hencky_sq
        + lambda * trace * trace / two
        + (yield_current + hardening * dgamma / two) * dgamma;
    ReturnMapping {
        w,
        tau,
        dtau,
        hencky,
        dgamma,
        ratio,
    }
}

/// response of a quadrature point
#[derive(Clone, Copy, Debug)]
pub struct Response<T> {
    /// incremental potential per undeformed volume
    pub w: T,
    /// 1st Piola-Kirchhoff stress `P[i][j] = dw/dF[i][j]`
    pub stress: [[T; 2]; 2],
    /// consistent tangent `dP[i][j]/dF[k][l]`
    pub tangent: [[[[T; 2]; 2]; 2]; 2],
    /// history variables at the end of the step
    pub state: PlasticState<T>,
}

/// update the stress and the history variables in the plane strain condition
///
/// * `f` - in-plane deformation gradient at the end of the step (see
///   [`crate::eqn_solidhyper::deformation_gradient`])
/// * `state` - history variables at the beginning of the step
///
/// # Return
/// `None` if the solid is inverted, i.e., `det(f) <= 0`, where the Hencky strain is not defined
pub fn plane_strain<T>(
    f: &[[T; 2]; 2],
    state: &PlasticState<T>,
    material: &Material<T>,
) -> Option<Response<T>>
where
    T: num_traits::Float + std::fmt::Debug,
{
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let fp = &state.fp;
    let det_fp = fp[0][0] * fp[1][1] - fp[0][1] * fp[1][0];
    let fp_inv = [
        [fp[1][1] / det_fp, -fp[0][1] / det_fp],
        [-fp[1][0] / det_fp, fp[0][0] / det_fp],
    ];
    // trial elastic deformation gradient
    let fe = mult(f, &fp_inv);
    let det_fe = fe[0][0] * fe[1][1] - fe[0][1] * fe[1][0];
    if det_fe.is_nan() || det_fe <= zero {
        return None;
    }
    let (u, s, v) = crate::mat2_col_major::svd(&[fe[0][0], fe[1][0], fe[0][1], fe[1][1]]).unwrap();
    if s[0] <= zero || s[1] <= zero {
        return None;
    }
    let u = [[u[0], u[2]], [u[1], u[3]]];
    let v = [[v[0], v[2]], [v[1], v[3]]];
    let hencky_trial = [s[0].ln(), s[1].ln(), -state.fp_zz.ln()];
    let rm = return_mapping_hencky(&hencky_trial, state.alpha, material);
    // derivatives w.r.t. the singular values
    let p = [rm.tau[0] / s[0], rm.tau[1] / s[1]];
    // `dp_i / ds_j`
    let dp = |i: usize, j: usize| {
        let geometric = if i == j { rm.tau[i] } else { zero };
        (rm.dtau[i][j] - geometric) / (s[i] * s[j])
    };
    // `(p0 - p1) / (s0 - s1)` without the cancellation for the repeated singular values,
    // using `tau0 - tau1 = 2 * myu * ratio * ln(s0 / s1)`
    let diff = {
        let x = (s[0] - s[1]) / s[1];
        let log_ratio = if x.is_zero() { one } else { x.ln_1p() / x };
        (two * material.myu * rm.ratio * log_ratio - rm.tau[1]) / (s[0] * s[1])
    };
    let sum = (p[0] + p[1]) / (s[0] + s[1]);
    let (same, cross) = ((diff + sum) / two, (diff - sum) / two);
    // non-zero entries of the tangent `[i, j, k, l]` in the frame of the singular vectors
    let entries = [
        ([0, 0, 0, 0], dp(0, 0)),
        ([0, 0, 1, 1], dp(0, 1)),
        ([1, 1, 0, 0], dp(1, 0)),
        ([1, 1, 1, 1], dp(1, 1)),
        ([0, 1, 0, 1], same),
        ([1, 0, 1, 0], same),
        ([0, 1, 1, 0], cross),
        ([1, 0, 0, 1], cross),
    ];
    // the derivative w.r.t. `F` is the one w.r.t. `Fe` multiplied by `Fp^{-T}` from the right
    let gv = mult(&fp_inv, &v);
    let stress = std::array::from_fn(|i| {
        std::array::from_fn(|j| u[i][0] * p[0] * gv[j][0] + u[i][1] * p[1] * gv[j][1])
    });
    let tangent = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            std::array::from_fn(|k| {
                std::array::from_fn(|l| {
                    entries.iter().fold(zero, |sum, &([a, b, c, d], val)| {
                        sum + val * u[i][a] * gv[j][b] * u[k][c] * gv[l][d]
                    })
                })
            })
        })
    });
    // `Fp_new = V * exp(hencky_trial - hencky) * V^T * Fp`, which is equal to `Fe_new^{-1} * F`
    let state = if rm.dgamma > zero {
        let flow: [T; 3] = std::array::from_fn(|i| (hencky_trial[i] - rm.hencky[i]).exp());
        let flow_xy = std::array::from_fn(|i| {
            std::array::from_fn(|j| v[i][0] * flow[0] * v[j][0] + v[i][1] * flow[1] * v[j][1])
        });
        PlasticState {
            fp: mult(&flow_xy, fp),
            fp_zz: flow[2] * state.fp_zz,
            alpha: state.alpha + rm.dgamma,
        }
    } else {
        *state
    };
    Some(Response {
        w: rm.w,
        stress,
        tangent,
        state,
    })
}

fn mult<T>(a: &[[T; 2]; 2], b: &[[T; 2]; 2]) -> [[T; 2]; 2]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}

/// add the potential, gradient, and hessian of a quadrature point to those of an element
///
/// * `w` - incremental potential
/// * `dw[i_node][i_dim]` - gradient w.r.t. the deformed position
/// * `ddw[i_node][j_node]` - hessian w.r.t. the deformed position (column-major 2x2 matrix)
/// * `dndx[i_node][i_dim]` - gradient of the shape functions w.r.t. the undeformed position
/// * `weight` - undeformed volume of the quadrature point
#[allow(clippy::type_complexity)]
pub fn add_wdwddw<T, const NNODE: usize>(
    (w, dw, ddw): (&mut T, &mut [[T; 2]; NNODE], &mut [[[T; 4]; NNODE]; NNODE]),
    dndx: &[[T; 2]; NNODE],
    response: &Response<T>,
    weight: T,
) where
    T: num_traits::Float,
{
    *w = *w + weight * response.w;
    for (i_node, i, j) in itertools::iproduct!(0..NNODE, 0..2, 0..2) {
        let gi = weight * dndx[i_node][j];
        dw[i_node][i] = dw[i_node][i] + response.stress[i][j] * gi;
        for (j_node, k, l) in itertools::iproduct!(0..NNODE, 0..2, 0..2) {
            let v = &mut ddw[i_node][j_node][i + 2 * k];
            *v = *v + response.tangent[i][j][k][l] * gi * dndx[j_node][l];
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};

    pub(crate) const MATERIAL: Material<f64> = Material {
        lambda: 1.5,
        myu: 1.1,
        yield_stress: 0.2,
        hardening: 0.3,
    };
    const IDENTITY: [[f64; 2]; 2] = [[1., 0.], [0., 1.]];

    /// plastic state after a random deformation
    pub(crate) fn sample_state(seed: u64) -> PlasticState<f64> {
        let f = perturb_nodes(&IDENTITY, 0.3, 1000 + seed);
        plane_strain(&f, &PlasticState::new(), &MATERIAL)
            .unwrap()
            .state
    }

    fn det_fp(state: &PlasticState<f64>) -> f64 {
        let fp = &state.fp;
        (fp[0][0] * fp[1][1] - fp[0][1] * fp[1][0]) * state.fp_zz
    }

    /// check the stress and the consistent tangent with the central difference
    #[test]
    fn test_derivatives() {
        let eps = 1.0e-6;
        let mut num_plastic = 0;
        for (seed, mag) in itertools::iproduct!(0..50, [0.02, 0.3]) {
            let state = sample_state(seed);
            // deformation around the unloaded state
            let f = mult(&perturb_nodes(&IDENTITY, mag, seed), &state.fp);
            let r = plane_strain(&f, &state, &MATERIAL).unwrap();
            num_plastic += (r.state.alpha > state.alpha) as usize;
            for (k, l) in itertools::iproduct!(0..2, 0..2) {
                let eval = |eps: f64| {
                    let mut f = f;
                    f[k][l] += eps;
                    plane_strain(&f, &state, &MATERIAL).unwrap()
                };
                let (rp, rm) = (eval(eps), eval(-eps));
                assert_close((rp.w - rm.w) / (2. * eps), r.stress[k][l], 1.0e-7);
                for (i, j) in itertools::iproduct!(0..2, 0..2) {
                    let num = (rp.stress[i][j] - rm.stress[i][j]) / (2. * eps);
                    assert_close(num, r.tangent[i][j][k][l], 1.0e-6);
                    assert_close(r.tangent[i][j][k][l], r.tangent[k][l][i][j], 1.0e-10);
                }
            }
        }
        assert!(num_plastic > 20 && num_plastic < 80, "{num_plastic}");
    }

    /// the tangent at the undeformed state is the one of the linear elasticity
    /// although the singular values are repeated
    #[test]
    fn test_tangent_at_rest() {
        let r = plane_strain(&IDENTITY, &PlasticState::new(), &MATERIAL).unwrap();
        let delta = |i: usize, j: usize| (i == j) as i32 as f64;
        assert_eq!(r.w, 0.);
        assert_eq!(r.state, PlasticState::new());
        for (i, j, k, l) in itertools::iproduct!(0..2, 0..2, 0..2, 0..2) {
            assert!(r.stress[i][j].abs() < 1.0e-14);
            let a = MATERIAL.lambda * delta(i, j) * delta(k, l)
                + MATERIAL.myu * (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k));
            assert_close(r.tangent[i][j][k][l], a, 1.0e-12);
        }
        assert!(plane_strain(&[[-1., 0.], [0., 1.]], &PlasticState::new(), &MATERIAL).is_none());
    }

    /// The updated state is on the yield surface, the plastic flow keeps the volume,
    /// and giving the same deformation again causes neither plastic flow nor change of the stress.
    #[test]
    fn test_return_mapping() {
        for seed in 0..50 {
            let state = sample_state(seed);
            let f = mult(&perturb_nodes(&IDENTITY, 0.4, seed), &state.fp);
            let r0 = plane_strain(&f, &state, &MATERIAL).unwrap();
            assert_close(det_fp(&r0.state), 1., 1.0e-12);
            assert!(r0.state.alpha >= state.alpha);
            // tolerance for the judgement of the yielding on the yield surface
            let r1 = plane_strain(&f, &r0.state, &MATERIAL).unwrap();
            assert!((r1.state.alpha - r0.state.alpha).abs() < 1.0e-12);
            for (i, j) in itertools::iproduct!(0..2, 0..2) {
                assert_close(r0.stress[i][j], r1.stress[i][j], 1.0e-12);
            }
            // principal strains
            let h = perturb_nodes(&[[0f64; 3]], 0.5, seed)[0];
            let rm = return_mapping_hencky(&h, state.alpha, &MATERIAL);
            let mean = rm.tau.iter().sum::<f64>() / 3.;
            let q = (1.5 * rm.tau.iter().map(|t| (t - mean).powi(2)).sum::<f64>()).sqrt();
            let limit = MATERIAL.yield_stress + MATERIAL.hardening * (state.alpha + rm.dgamma);
            assert!(q < limit + 1.0e-12);
            if rm.dgamma > 0. {
                assert_close(q, limit, 1.0e-12);
            }
            assert_close(rm.hencky.iter().sum(), h.iter().sum(), 1.0e-12);
        }
    }

    /// the rigid rotation after the deformation only rotates the stress
    #[test]
    fn test_objectivity() {
        let (sin, cos) = 0.7f64.sin_cos();
        let rot = [[cos, -sin], [sin, cos]];
        for seed in 0..20 {
            let state = sample_state(seed);
            let f = mult(&perturb_nodes(&IDENTITY, 0.3, seed), &state.fp);
            let r0 = plane_strain(&f, &state, &MATERIAL).unwrap();
            let r1 = plane_strain(&mult(&rot, &f), &state, &MATERIAL).unwrap();
            assert_close(r0.w, r1.w, 1.0e-12);
            assert_close(r0.state.alpha, r1.state.alpha, 1.0e-12);
            let rot_stress = mult(&rot, &r0.stress);
            for (i, j) in itertools::iproduct!(0..2, 0..2) {
                assert_close(r1.stress[i][j], rot_stress[i][j], 1.0e-12);
                assert_close(r1.state.fp[i][j], r0.state.fp[i][j], 1.0e-12);
            }
        }
    }

    /// Stretch in the x-direction while the y-direction is fixed, followed by the unloading.
    /// For this uniaxial strain, the principal axes are fixed and the exact solution is known.
    #[test]
    fn test_uniaxial_strain() {
        let Material {
            lambda,
            myu,
            yield_stress,
            hardening,
        } = MATERIAL;
        let mut state = PlasticState::new();
        let mut stress_at = |h: f64| {
            let f = [[h.exp(), 0.], [0., 1.]];
            let r = plane_strain(&f, &state, &MATERIAL).unwrap();
            state = r.state;
            (r.stress[0][0] * f[0][0], state) // Kirchhoff stress
        };
        // the equivalent stress is `2 * myu * h` until yielding
        let h_yield = yield_stress / (2. * myu);
        let (tau, state) = stress_at(0.999 * h_yield);
        assert_close(tau, (lambda + 2. * myu) * 0.999 * h_yield, 1.0e-12);
        assert_eq!(state.alpha, 0.);
        // plastic loading by many steps
        let h_max = 5. * h_yield;
        let mut last = (0., state);
        for i in 0..100 {
            last = stress_at(h_yield + (h_max - h_yield) * (i + 1) as f64 / 100.);
        }
        let (tau_max, state) = last;
        let alpha = (2. * myu * h_max - yield_stress) / (3. * myu + hardening);
        assert_close(state.alpha, alpha, 1.0e-10);
        let bulk = lambda + 2. * myu / 3.;
        let q = yield_stress + hardening * alpha;
        assert_close(tau_max, bulk * h_max + 2. / 3. * q, 1.0e-10);
        // plastic contraction in the lateral directions including the out-of-plane direction
        assert_close(state.fp_zz, (-0.5 * alpha).exp(), 1.0e-10);
        assert_close(state.fp[1][1], (-0.5 * alpha).exp(), 1.0e-10);
        assert_close(state.fp[0][0], alpha.exp(), 1.0e-10);
        // elastic unloading
        let dh = h_yield;
        let (tau, state_unload) = stress_at(h_max - dh);
        assert_close(tau, tau_max - (lambda + 2. * myu) * dh, 1.0e-10);
        assert_eq!(state_unload.alpha, state.alpha);
    }
}

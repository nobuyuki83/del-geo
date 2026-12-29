//! Constitutive equations of elasto-plastic thin shells under small strain.
//!
//! The generalized strain of a shell is `[exx, eyy, 2 * exy, kxx, kyy, 2 * kxy]`: the membrane strain
//! and the curvature. The strain at the height `z` from the mid-surface is `e + z * k`.
//! The generalized stress, which is conjugate to it, is `[nxx, nyy, nxy, mxx, myy, mxy]`:
//! the membrane force and the bending moment per unit length.
//!
//! There are two models with the von Mises (J2) plasticity and the linear isotropic hardening:
//! - [`layered_section`]: the plane stress plasticity ([`plane_stress`]) is evaluated at the Gauss
//!   points in the thickness direction. The plastic zone spreads from the surfaces, and the
//!   membrane and the bending are coupled after yielding.
//! - [`stress_resultant`]: the yield condition is written with the generalized stress (Ilyushin).
//!   There is no integration in the thickness direction and only one plastic state for a section,
//!   but the section is elastic until the *whole* thickness yields.
//!
//! Both of them are the closest-point projection onto a quadratic yield surface
//! ([`return_mapping_quadratic`]), which is the minimization of the elastic energy plus the plastic
//! dissipation. Hence, the stress is the gradient of this *incremental potential* w.r.t. the strain,
//! and the consistent tangent is its hessian, which is symmetric and positive semi-definite.
//!
//! The functions here have no side effect except [`update_layers`]. During the Newton iterations,
//! always give the plastic state at the beginning of the time step, and accept the new state after
//! the convergence.
//!
//! # Reference
//! - Simo, J.C. & Taylor, R.L. (1986). "A return mapping algorithm for plane stress
//!   elastoplasticity" International Journal for Numerical Methods in Engineering 22, 649-670.
//! - Bathe, K.J., Dvorkin, E. & Ho, L.W. (1983). "Our discrete-Kirchhoff and isoparametric shell
//!   elements for nonlinear analysis - An assessment" Computers & Structures 16, 89-98.

/// material parameters
#[derive(Clone, Copy, Debug)]
pub struct Material<T> {
    /// Young's modulus
    pub young: T,
    /// Poisson's ratio
    pub poisson: T,
    /// initial yield stress in the uniaxial tension. Infinity for the elastic material
    pub yield_stress: T,
    /// linear isotropic hardening modulus. Zero for the perfect plasticity
    pub hardening: T,
}

/// history variables. `N` is 3 for a layer and 6 for a section with the generalized strain
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlasticState<T, const N: usize> {
    /// plastic strain
    pub strain: [T; N],
    /// accumulated equivalent plastic strain
    pub alpha: T,
}

impl<T, const N: usize> PlasticState<T, N>
where
    T: num_traits::Float,
{
    /// state without plastic deformation
    pub fn new() -> Self {
        Self {
            strain: [T::zero(); N],
            alpha: T::zero(),
        }
    }
}

impl<T, const N: usize> Default for PlasticState<T, N>
where
    T: num_traits::Float,
{
    fn default() -> Self {
        Self::new()
    }
}

/// response of a material point (or a section) to a strain
#[derive(Clone, Copy, Debug)]
pub struct Response<T, const N: usize> {
    /// incremental potential, i.e., elastic energy plus the plastic work of this step
    pub w: T,
    /// gradient of `w` w.r.t. the strain
    pub stress: [T; N],
    /// consistent tangent, i.e., hessian of `w` w.r.t. the strain
    pub tangent: [[T; N]; N],
}

/// return mapping for a quadratic yield surface where the elasticity and the yield surface are diagonal
///
/// The stress is `s[i] = c[i] * (e[i] - ep[i])` and the equivalent stress is
/// `q = sqrt(sum_i p[i] * s[i]^2)`, which cannot exceed `yield_current + hardening * dgamma`.
///
/// * `e_trial` - elastic strain assuming no plastic flow in this step
/// * `c` - elastic stiffness (positive)
/// * `p` - coefficients of the yield surface (positive)
///
/// # Return
/// `(response, dstrain, dgamma)`
/// * `dstrain` - increment of the plastic strain
/// * `dgamma` - increment of the equivalent plastic strain. Zero if the step is elastic
pub fn return_mapping_quadratic<T, const N: usize>(
    e_trial: &[T; N],
    c: &[T; N],
    p: &[T; N],
    yield_current: T,
    hardening: T,
) -> (Response<T, N>, [T; N], T)
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let half = one / (one + one);
    let sum = |f: &dyn Fn(usize) -> T| (0..N).fold(zero, |sum, i| sum + f(i));
    // The plastic flow is `g * p[i] * s[i]` where `g = dgamma / q`
    let stress_at =
        |g: T| -> [T; N] { std::array::from_fn(|i| c[i] * e_trial[i] / (one + g * c[i] * p[i])) };
    let equivalent = |s: &[T; N]| sum(&|i| p[i] * s[i] * s[i]).sqrt();
    let mut g = zero;
    let mut s = stress_at(g);
    let mut q = equivalent(&s);
    let is_plastic = q > yield_current;
    if is_plastic {
        // Solve `yield_current / q(g) - (1 - hardening * g) = 0`. The left-hand side is increasing
        // and concave, so the Newton's method monotonically converges from `g = 0`
        let tol = T::epsilon() * (one + one + one + one);
        for _ in 0..50 {
            let f = yield_current / q - (one - hardening * g);
            if f >= -tol {
                break;
            }
            let a = sum(&|i| c[i] * (p[i] * s[i]).powi(2) / (one + g * c[i] * p[i]));
            let df = yield_current * a / (q * q * q) + hardening;
            g = g - f / df;
            s = stress_at(g);
            q = equivalent(&s);
        }
    }
    let dgamma = g * q;
    let dstrain: [T; N] = std::array::from_fn(|i| g * p[i] * s[i]);
    // derivative of the stress for the fixed `g`
    let a: [T; N] = std::array::from_fn(|i| c[i] / (one + g * c[i] * p[i]));
    let n: [T; N] = std::array::from_fn(|i| a[i] * p[i] * s[i]);
    let coeff = if is_plastic {
        one / (sum(&|i| p[i] * s[i] * n[i]) + hardening * q * q * q / yield_current)
    } else {
        zero
    };
    let tangent = std::array::from_fn(|i| {
        std::array::from_fn(|j| (if i == j { a[i] } else { zero }) - coeff * n[i] * n[j])
    });
    // the yield stress can be infinity for the elastic material
    let dissipation = if is_plastic {
        (yield_current + half * hardening * dgamma) * dgamma
    } else {
        zero
    };
    let w = half * sum(&|i| s[i] * s[i] / c[i]) + dissipation;
    let response = Response {
        w,
        stress: s,
        tangent,
    };
    (response, dstrain, dgamma)
}

/// Orthogonal transformation between `[xx, yy, xy]` and `[(xx + yy) / sqrt2, (xx - yy) / sqrt2, xy]`
/// applied to each three entries. This is the inverse of itself.
/// The isotropic elasticity and the von Mises yield surface are diagonal after this transformation.
fn transform<T, const N: usize>(v: &[T; N]) -> [T; N]
where
    T: num_traits::Float,
{
    let r = (T::one() / (T::one() + T::one())).sqrt();
    std::array::from_fn(|i| match i % 3 {
        0 => (v[i] + v[i + 1]) * r,
        1 => (v[i - 1] - v[i]) * r,
        _ => v[i],
    })
}

/// diagonal entries of the plane stress elasticity and the von Mises yield surface
/// after the transformation by [`transform`]
fn diagonal_plane_stress<T>(material: &Material<T>) -> ([T; 3], [T; 3])
where
    T: num_traits::Float,
{
    let one = T::one();
    let two = one + one;
    let three = two + one;
    let (young, poisson) = (material.young, material.poisson);
    (
        [
            young / (one - poisson),
            young / (one + poisson),
            young / (two * (one + poisson)),
        ],
        [one / two, three / two, three],
    )
}

/// evaluate the return mapping for the strain which is not transformed
fn evaluate<T, const N: usize>(
    strain: &[T; N],
    state: &PlasticState<T, N>,
    (c, p): (&[T; N], &[T; N]),
    yield_current: T,
    hardening: T,
) -> (Response<T, N>, [T; N], T)
where
    T: num_traits::Float,
{
    let e_trial = transform(&std::array::from_fn(|i| strain[i] - state.strain[i]));
    let (r, dstrain, dgamma) = return_mapping_quadratic(&e_trial, c, p, yield_current, hardening);
    // transform the rows, and then the columns using the symmetry
    let half_transformed: [[T; N]; N] = r.tangent.map(|row| transform(&row));
    let tangent =
        std::array::from_fn(|i| transform(&std::array::from_fn(|j| half_transformed[j][i])));
    let response = Response {
        w: r.w,
        stress: transform(&r.stress),
        tangent,
    };
    (response, transform(&dstrain), dgamma)
}

/// plasticity in the plane stress condition
///
/// * `strain` - total strain `[exx, eyy, 2 * exy]` at the end of the step
/// * `state` - history variables at the beginning of the step
///
/// # Return
/// response per volume with the stress `[sxx, syy, sxy]`, and the history variables at the end of the step
pub fn plane_stress<T>(
    strain: &[T; 3],
    state: &PlasticState<T, 3>,
    material: &Material<T>,
) -> (Response<T, 3>, PlasticState<T, 3>)
where
    T: num_traits::Float,
{
    let (c, p) = diagonal_plane_stress(material);
    let yield_current = material.yield_stress + material.hardening * state.alpha;
    let (response, dstrain, dgamma) =
        evaluate(strain, state, (&c, &p), yield_current, material.hardening);
    let state = PlasticState {
        strain: std::array::from_fn(|i| state.strain[i] + dstrain[i]),
        alpha: state.alpha + dgamma,
    };
    (response, state)
}

/// height from the mid-surface and the weight of a Gauss point in the thickness direction
///
/// * `num_layer` - number of the Gauss points (from 1 to 7). Two or more points are necessary for
///   the exact bending stiffness of the elastic shell
pub fn layer_height_weight<T>(thick: T, num_layer: usize, i_layer: usize) -> [T; 2]
where
    T: num_traits::Float,
{
    assert!((1..=7).contains(&num_layer) && i_layer < num_layer);
    let i_first = crate::quadrature_line::DEGREE2IDX[num_layer - 1];
    crate::quadrature_line::IDX2POSWEIGHT_F64[i_first + i_layer]
        .map(|v| T::from(0.5 * v).unwrap() * thick)
}

fn layer_strain<T>(strain: &[T; 6], z: T) -> [T; 3]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| strain[i] + z * strain[3 + i])
}

/// response of a section by the integration of the plane stress plasticity in the thickness direction
///
/// * `strain` - generalized strain at the end of the step
/// * `layer2state` - history variables of the layers at the beginning of the step.
///   See [`layer_height_weight`] for the position of the layers
///
/// # Return
/// response per area. The stress is the generalized stress
pub fn layered_section<T>(
    strain: &[T; 6],
    thick: T,
    layer2state: &[PlasticState<T, 3>],
    material: &Material<T>,
) -> Response<T, 6>
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let mut res = Response {
        w: zero,
        stress: [zero; 6],
        tangent: [[zero; 6]; 6],
    };
    for (i_layer, state) in layer2state.iter().enumerate() {
        let [z, weight] = layer_height_weight(thick, layer2state.len(), i_layer);
        let (r, _) = plane_stress(&layer_strain(strain, z), state, material);
        let coeff = [weight, weight * z];
        res.w = res.w + weight * r.w;
        for i in 0..6 {
            res.stress[i] = res.stress[i] + coeff[i / 3] * r.stress[i % 3];
            for j in 0..6 {
                let height = if j < 3 { T::one() } else { z };
                res.tangent[i][j] =
                    res.tangent[i][j] + coeff[i / 3] * height * r.tangent[i % 3][j % 3];
            }
        }
    }
    res
}

/// replace the history variables of the layers with the ones at the end of the step
///
/// The arguments are the same as [`layered_section`]
pub fn update_layers<T>(
    strain: &[T; 6],
    thick: T,
    layer2state: &mut [PlasticState<T, 3>],
    material: &Material<T>,
) where
    T: num_traits::Float,
{
    let num_layer = layer2state.len();
    for (i_layer, state) in layer2state.iter_mut().enumerate() {
        let [z, _] = layer_height_weight(thick, num_layer, i_layer);
        *state = plane_stress(&layer_strain(strain, z), state, material).1;
    }
}

/// response of a section by the stress resultant plasticity
///
/// The yield condition is `sqrt(q(n)^2 / thick^2 + 16 * q(m)^2 / thick^4) <= yield stress`, where
/// `q` is the von Mises equivalent stress in the plane stress condition. The limits of the pure
/// membrane force and the pure bending moment are the exact fully plastic ones:
/// `yield_stress * thick` and `yield_stress * thick^2 / 4`.
///
/// This is the Ilyushin's yield condition without the term of the product of `n` and `m`.
/// The yield before the fully plastic moment, i.e., from 2/3 of the limit, is ignored.
///
/// * `strain` - generalized strain at the end of the step
/// * `state` - history variables at the beginning of the step. The plastic strain is the generalized
///   one, and `alpha` is the plastic work per volume divided by the yield stress
///
/// # Return
/// response per area with the generalized stress, and the history variables at the end of the step
pub fn stress_resultant<T>(
    strain: &[T; 6],
    thick: T,
    state: &PlasticState<T, 6>,
    material: &Material<T>,
) -> (Response<T, 6>, PlasticState<T, 6>)
where
    T: num_traits::Float,
{
    let (c, p) = diagonal_plane_stress(material);
    let sq_thick = thick * thick;
    let c_scale = [thick, thick * sq_thick / T::from(12).unwrap()];
    let p_scale = [
        T::one() / sq_thick,
        T::from(16).unwrap() / (sq_thick * sq_thick),
    ];
    let c: [T; 6] = std::array::from_fn(|i| c_scale[i / 3] * c[i % 3]);
    let p: [T; 6] = std::array::from_fn(|i| p_scale[i / 3] * p[i % 3]);
    let yield_current = material.yield_stress + material.hardening * state.alpha;
    // `dgamma` is the equivalent plastic strain integrated in the thickness direction
    let (response, dstrain, dgamma) = evaluate(
        strain,
        state,
        (&c, &p),
        yield_current,
        material.hardening / thick,
    );
    let state = PlasticState {
        strain: std::array::from_fn(|i| state.strain[i] + dstrain[i]),
        alpha: state.alpha + dgamma / thick,
    };
    (response, state)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::tri2_mitc::tests::assert_close;
    use rand::RngExt;
    use rand::SeedableRng;

    pub(crate) const MATERIAL: Material<f64> = Material {
        young: 2.0,
        poisson: 0.3,
        yield_stress: 0.1,
        hardening: 0.2,
    };
    pub(crate) const THICK: f64 = 0.7;

    fn sample<const N: usize>(rng: &mut rand_chacha::ChaChaRng, mag: f64) -> [f64; N] {
        std::array::from_fn(|_| rng.random_range(-mag..mag))
    }

    fn equivalent_stress(s: &[f64]) -> f64 {
        (s[0] * s[0] - s[0] * s[1] + s[1] * s[1] + 3. * s[2] * s[2]).sqrt()
    }

    /// check the stress and the consistent tangent with the central difference
    fn check_derivatives<const N: usize>(
        e0: &[f64; N],
        eval: impl Fn(&[f64; N]) -> Response<f64, N>,
    ) {
        let eps = 1.0e-6;
        let r = eval(e0);
        for j in 0..N {
            let (mut ep, mut em) = (*e0, *e0);
            ep[j] += eps;
            em[j] -= eps;
            let (rp, rm) = (eval(&ep), eval(&em));
            assert_close((rp.w - rm.w) / (2. * eps), r.stress[j], 1.0e-7);
            for i in 0..N {
                let num = (rp.stress[i] - rm.stress[i]) / (2. * eps);
                assert_close(num, r.tangent[i][j], 1.0e-5);
                assert_close(r.tangent[j][i], r.tangent[i][j], 1.0e-12);
            }
        }
    }

    #[test]
    fn test_derivatives() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let mut num_plastic = [0; 2];
        for hardening in [0., 0.2] {
            let material = Material {
                hardening,
                ..MATERIAL
            };
            for _itr in 0..100 {
                // plane stress
                let s0 = plane_stress(&sample(&mut rng, 0.2), &PlasticState::new(), &material).1;
                let e: [f64; 3] = sample(&mut rng, 0.2);
                num_plastic[0] += (plane_stress(&e, &s0, &material).1.alpha > s0.alpha) as usize;
                check_derivatives(&e, |e| plane_stress(e, &s0, &material).0);
                // layers
                let mut layers = [PlasticState::new(); 5];
                update_layers(&sample(&mut rng, 0.2), THICK, &mut layers, &material);
                let e = sample(&mut rng, 0.2);
                check_derivatives(&e, |e| layered_section(e, THICK, &layers, &material));
                // stress resultant
                let new = PlasticState::new();
                let s0 = stress_resultant(&sample(&mut rng, 0.2), THICK, &new, &material).1;
                let s1 = stress_resultant(&e, THICK, &s0, &material).1;
                num_plastic[1] += (s1.alpha > s0.alpha) as usize;
                check_derivatives(&e, |e| stress_resultant(e, THICK, &s0, &material).0);
            }
        }
        assert!(
            num_plastic.iter().all(|&n| n > 50 && n < 200),
            "{num_plastic:?}"
        );
    }

    /// The updated state is on the yield surface and giving the same strain again changes nothing
    #[test]
    fn test_consistency() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for i_itr in 0..200 {
            // from a slight yielding to a very large plastic strain
            let mag = 0.05 * 10f64.powi(i_itr % 5);
            let e = sample(&mut rng, mag);
            let (r0, s0) = plane_stress(&e, &PlasticState::new(), &MATERIAL);
            let limit = MATERIAL.yield_stress + MATERIAL.hardening * s0.alpha;
            let q = equivalent_stress(&r0.stress);
            assert!(q < limit * (1. + 1.0e-10));
            if s0.alpha > 0. {
                assert!((q / limit - 1.).abs() < 1.0e-10, "{q} {limit}");
            }
            let (r1, s1) = plane_stress(&e, &s0, &MATERIAL);
            assert!((s1.alpha - s0.alpha).abs() < 1.0e-10 * (1. + s0.alpha));
            for i in 0..3 {
                assert_close(r0.stress[i], r1.stress[i], 1.0e-10);
            }
            let e = sample(&mut rng, mag);
            let (r, s) = stress_resultant(&e, THICK, &PlasticState::new(), &MATERIAL);
            let qn = equivalent_stress(&r.stress[..3]) / THICK;
            let qm = equivalent_stress(&r.stress[3..]) * 4. / THICK.powi(2);
            let limit = MATERIAL.yield_stress + MATERIAL.hardening * s.alpha;
            assert!(qn.hypot(qm) < limit * (1. + 1.0e-10));
            if s.alpha > 0. {
                assert!((qn.hypot(qm) / limit - 1.).abs() < 1.0e-10);
            }
        }
    }

    /// both models are the same for the membrane deformation even if it is plastic,
    /// and for any elastic deformation
    #[test]
    fn test_two_models() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for i_itr in 0..100 {
            let e: [f64; 6] = if i_itr % 2 == 0 {
                let [a, b, c] = sample(&mut rng, 0.3);
                [a, b, c, 0., 0., 0.]
            } else {
                sample(&mut rng, 0.01)
            };
            let r0 = layered_section(&e, THICK, &[PlasticState::new(); 5], &MATERIAL);
            let (r1, _) = stress_resultant(&e, THICK, &PlasticState::new(), &MATERIAL);
            assert_close(r0.w, r1.w, 1.0e-12);
            for i in 0..6 {
                assert_close(r0.stress[i], r1.stress[i], 1.0e-12);
            }
        }
    }

    /// Find the strain where the stress is zero except for the bending moment `mxx`, whose
    /// curvature is given. This is the bending of a beam
    fn bend_beam(curvature: f64, eval: impl Fn(&[f64; 6]) -> Response<f64, 6>) -> ([f64; 6], f64) {
        // Relaxation in the transverse direction. The other strains are zero by the symmetry.
        // The bisection is used since `myy` is a monotonic function of `kyy`
        let at = |kyy: f64| [0., 0., 0., curvature, kyy, 0.];
        let range = 2. * curvature.abs() + 1.0;
        let (mut lo, mut hi) = (-range, range);
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if eval(&at(mid)).stress[4] < 0. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let e = at(0.5 * (lo + hi));
        let r = eval(&e);
        assert!(r.stress[4].abs() < 1.0e-12);
        (e, r.stress[3])
    }

    /// Bending and unloading of a beam in the perfect plasticity.
    /// The exact moment is `m_yield * (1.5 - 0.5 * (k_yield / k)^2)`
    #[test]
    fn test_beam_bending_and_unloading() {
        let material = Material {
            hardening: 0.,
            ..MATERIAL
        };
        let m_yield = material.yield_stress * THICK * THICK / 6.;
        let k_yield = 2. * material.yield_stress / (material.young * THICK);
        for (ratio, num_layer) in [(0.8, 5), (1.5, 7), (2., 7), (4., 7)] {
            let k_max = ratio * k_yield;
            let m_exact = if ratio < 1. {
                m_yield * ratio
            } else {
                m_yield * (1.5 - 0.5 / (ratio * ratio))
            };
            let mut layers = vec![PlasticState::new(); num_layer];
            let num_step = 50;
            let mut m_max = 0.;
            for i_step in 1..=num_step {
                let k = k_max * i_step as f64 / num_step as f64;
                let (e, m) = bend_beam(k, |e| layered_section(e, THICK, &layers, &material));
                update_layers(&e, THICK, &mut layers, &material);
                m_max = m;
            }
            assert!(
                (m_max / m_exact - 1.).abs() < 0.04,
                "{ratio} {m_max} {m_exact}"
            );
            // the elastic unloading leaves the residual curvature
            let k_residual = k_max - m_max / m_yield * k_yield;
            let (_, m) = bend_beam(k_residual, |e| {
                layered_section(e, THICK, &layers, &material)
            });
            assert!(m.abs() < 0.01 * m_yield, "{ratio} {m}");
        }
        // the stress resultant model is elastic until the fully plastic moment `1.5 * m_yield`
        let new = PlasticState::new();
        for (ratio, m_exact) in [(1.4, 1.4), (1.6, 1.5), (10., 1.5)] {
            let eval = |e: &[f64; 6]| stress_resultant(e, THICK, &new, &material).0;
            let (_, m) = bend_beam(ratio * k_yield, eval);
            assert_close(m / m_yield, m_exact, 1.0e-10);
        }
    }
}

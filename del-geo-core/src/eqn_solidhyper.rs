//! Constitutive equations of hyper-elastic solids shared by the 2D and 3D elements.
//!
//! This is a port of the element-independent part of `fem_solidhyper.cpp` in delfem2.
//!
//! `N` is the dimension of the space (2 or 3). The 2D solid is in the plane strain condition, i.e.,
//! it is a 3D solid whose stretch in the out-of-plane direction is one.
//!
//! The energy densities are the functions of the invariants of the right Cauchy-Green tensor
//! `C = F^T * F`
//! * `i1 = tr(C)`
//! * `i2 = (tr(C)^2 - tr(C^2)) / 2`
//! * `i3 = det(C) = det(F)^2`
//!
//! The energy densities cannot tell the inversion (i.e., `det(F) < 0`) because `i3 = det(F)^2`.

/// energy density and its derivatives
/// * `0` - energy density `w`
/// * `1` - 2nd Piola-Kirchhoff stress `dw/dE[i][j]`
/// * `2` - constitutive tensor `d^2w/dEdE[i][j][k][l]`
///
/// where `E = (C - I) / 2` is the Green-Lagrange strain.
pub type EnergyDensity<T, const N: usize> = (T, [[T; N]; N], [[[[T; N]; N]; N]; N]);

/// deformation gradient `F[i_dim][j_dim] = d p_def[i_dim] / d p_ini[j_dim]`
///
/// * `dndx[i_node][i_dim]` - gradient of the shape functions w.r.t. the undeformed position
/// * `p_def` - deformed node positions
pub fn deformation_gradient<T, const N: usize, const NNODE: usize>(
    dndx: &[[T; N]; NNODE],
    p_def: &[[T; N]; NNODE],
) -> [[T; N]; N]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            dndx.iter()
                .zip(p_def)
                .fold(T::zero(), |sum, (g, p)| sum + p[i] * g[j])
        })
    })
}

/// right Cauchy-Green tensor `F^T * F`
pub fn right_cauchy_green<T, const N: usize>(f: &[[T; N]; N]) -> [[T; N]; N]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| {
        std::array::from_fn(|j| f.iter().fold(T::zero(), |sum, row| sum + row[i] * row[j]))
    })
}

/// invariants of the right Cauchy-Green tensor `[i1, i2, i3]` and its inverse
fn invariants<T, const N: usize>(c: &[[T; N]; N]) -> ([T; 3], [[T; N]; N])
where
    T: num_traits::Float,
{
    const { assert!(N == 2 || N == 3) };
    let (zero, one) = (T::zero(), T::one());
    // the out-of-plane stretch is one for the 2D solid
    let c3: [[T; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i < N && j < N {
                c[i][j]
            } else if i == j {
                one
            } else {
                zero
            }
        })
    });
    let i1 = c3[0][0] + c3[1][1] + c3[2][2];
    let i2 = c3[0][0] * c3[1][1] + c3[1][1] * c3[2][2] + c3[2][2] * c3[0][0]
        - c3[0][1] * c3[1][0]
        - c3[1][2] * c3[2][1]
        - c3[2][0] * c3[0][2];
    let (i3, c3_inv) = crate::mat3_array_of_rows::det_inv(&c3);
    let c_inv = std::array::from_fn(|i| std::array::from_fn(|j| c3_inv[i][j]));
    ([i1, i2, i3], c_inv)
}

/// stress and constitutive tensor of an isotropic material from the derivatives of the energy
/// density w.r.t. the invariants
///
/// * `c` - right Cauchy-Green tensor
/// * `c_inv` - inverse of `c`
/// * `i1`, `i3` - 1st and 3rd invariants of `c`
/// * `dw[a]` - `dw / di_a`
/// * `ddw[a][b]` - `d^2w / di_a di_b`
#[allow(clippy::type_complexity)]
fn stress_constitutive_from_invariants<T, const N: usize>(
    c: &[[T; N]; N],
    c_inv: &[[T; N]; N],
    i1: T,
    i3: T,
    dw: &[T; 3],
    ddw: &[[T; 3]; 3],
) -> ([[T; N]; N], [[[[T; N]; N]; N]; N])
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let four = two + two;
    let delta = |i: usize, j: usize| if i == j { one } else { zero };
    // derivative of the invariants w.r.t. the Green-Lagrange strain
    let di = |i: usize, j: usize| -> [T; 3] {
        [
            two * delta(i, j),
            two * (i1 * delta(i, j) - c[i][j]),
            two * i3 * c_inv[i][j],
        ]
    };
    let s = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let d = di(i, j);
            dw[0] * d[0] + dw[1] * d[1] + dw[2] * d[2]
        })
    });
    let constitutive = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            std::array::from_fn(|k| {
                std::array::from_fn(|l| {
                    let ddi2 = four * delta(i, j) * delta(k, l)
                        - two * (delta(i, k) * delta(j, l) + delta(i, l) * delta(j, k));
                    let ddi3 = i3
                        * (four * c_inv[i][j] * c_inv[k][l]
                            - two * (c_inv[i][k] * c_inv[j][l] + c_inv[i][l] * c_inv[j][k]));
                    let (dij, dkl) = (di(i, j), di(k, l));
                    itertools::iproduct!(0..3, 0..3)
                        .fold(dw[1] * ddi2 + dw[2] * ddi3, |sum, (a, b)| {
                            sum + ddw[a][b] * dij[a] * dkl[b]
                        })
                })
            })
        })
    });
    (s, constitutive)
}

/// energy density of the 2nd order Mooney-Rivlin material with the reduced invariants
///
/// `w = c1 * (i1 / i3^(1/3) - 3) + c2 * (i2 / i3^(2/3) - 3)`
///
/// The energy does not change by the volume change. Combine this with [`compression`].
///
/// * `c` - right Cauchy-Green tensor
/// * `c1`, `c2` - parameters of the material
pub fn mooney_rivlin2_reduced<T, const N: usize>(
    c: &[[T; N]; N],
    c1: T,
    c2: T,
) -> EnergyDensity<T, N>
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let three = two + one;
    let nine = three * three;
    let ([i1, i2, i3], c_inv) = invariants(c);
    let tmp1 = c1 * i3.powf(-one / three);
    let tmp2 = c2 * i3.powf(-two / three);
    // `w = w1 + w2 - 3 * (c1 + c2)`
    let (w1, w2) = (i1 * tmp1, i2 * tmp2);
    let w13 = -tmp1 / (three * i3);
    let w23 = -two * tmp2 / (three * i3);
    let w33 = (two * two * w1 + (nine + one) * w2) / (nine * i3 * i3);
    let dw = [tmp1, tmp2, -(w1 + two * w2) / (three * i3)];
    let ddw = [[zero, zero, w13], [zero, zero, w23], [w13, w23, w33]];
    let (s, constitutive) = stress_constitutive_from_invariants(c, &c_inv, i1, i3, &dw, &ddw);
    (w1 + w2 - three * (c1 + c2), s, constitutive)
}

/// energy density to penalize the volume change `w = stiff * (i3 - 1)^2 / 2`
///
/// * `c` - right Cauchy-Green tensor
/// * `stiff` - stiffness against the volume change
pub fn compression<T, const N: usize>(c: &[[T; N]; N], stiff: T) -> EnergyDensity<T, N>
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let ([i1, _, i3], c_inv) = invariants(c);
    let dw = [zero, zero, stiff * (i3 - one)];
    let ddw = [[zero; 3], [zero; 3], [zero, zero, stiff]];
    let (s, constitutive) = stress_constitutive_from_invariants(c, &c_inv, i1, i3, &dw, &ddw);
    let w = stiff * (i3 - one) * (i3 - one) / (one + one);
    (w, s, constitutive)
}

/// energy density by the pressure `w = press * (i3 - 1)`
///
/// This is the coupling term for the mixed formulation, where the pressure is the Lagrange
/// multiplier to keep the volume. Positive `press` shrinks the solid.
///
/// * `c` - right Cauchy-Green tensor
/// * `press` - pressure
pub fn pressure<T, const N: usize>(c: &[[T; N]; N], press: T) -> EnergyDensity<T, N>
where
    T: num_traits::Float,
{
    let (zero, one) = (T::zero(), T::one());
    let ([i1, _, i3], c_inv) = invariants(c);
    let dw = [zero, zero, press];
    let ddw = [[zero; 3]; 3];
    let (s, constitutive) = stress_constitutive_from_invariants(c, &c_inv, i1, i3, &dw, &ddw);
    (press * (i3 - one), s, constitutive)
}

/// add the energy, gradient, and hessian of a quadrature point to those of an element
///
/// `NN` needs to be `N * N`.
///
/// * `w` - energy
/// * `dw[i_node][i_dim]` - gradient w.r.t. the deformed position
/// * `ddw[i_node][j_node]` - hessian w.r.t. the deformed position (column-major matrix)
/// * `f` - deformation gradient (see [`deformation_gradient`])
/// * `dndx[i_node][i_dim]` - gradient of the shape functions w.r.t. the undeformed position
/// * `energy_density` - energy density and its derivatives
/// * `weight` - undeformed volume of the quadrature point
#[allow(clippy::type_complexity)]
pub fn add_wdwddw<T, const N: usize, const NN: usize, const NNODE: usize>(
    (w, dw, ddw): (&mut T, &mut [[T; N]; NNODE], &mut [[[T; NN]; NNODE]; NNODE]),
    f: &[[T; N]; N],
    dndx: &[[T; N]; NNODE],
    (density, stress, constitutive): &EnergyDensity<T, N>,
    weight: T,
) where
    T: num_traits::Float,
{
    const { assert!(NN == N * N) };
    // `dw += weight * F * S * g`
    let add_dw = |dw: &mut [T; N], s: &[[T; N]; N], g: &[T; N]| {
        for (k, a, b) in itertools::iproduct!(0..N, 0..N, 0..N) {
            dw[k] = dw[k] + weight * f[k][a] * s[a][b] * g[b];
        }
    };
    *w = *w + weight * *density;
    for i_node in 0..NNODE {
        add_dw(&mut dw[i_node], stress, &dndx[i_node]);
    }
    for (j_node, j_dim) in itertools::iproduct!(0..NNODE, 0..N) {
        let gj = &dndx[j_node];
        // derivative of the stress. The constitutive tensor has the minor symmetry.
        let ds: [[T; N]; N] = std::array::from_fn(|a| {
            std::array::from_fn(|b| {
                itertools::iproduct!(0..N, 0..N).fold(T::zero(), |sum, (c, d)| {
                    sum + constitutive[a][b][c][d] * f[j_dim][c] * gj[d]
                })
            })
        });
        for i_node in 0..NNODE {
            let gi = &dndx[i_node];
            let mut col = [T::zero(); N];
            add_dw(&mut col, &ds, gi);
            for (a, b) in itertools::iproduct!(0..N, 0..N) {
                col[j_dim] = col[j_dim] + weight * gi[a] * stress[a][b] * gj[b];
            }
            for i_dim in 0..N {
                let v = &mut ddw[i_node][j_node][i_dim + N * j_dim];
                *v = *v + col[i_dim];
            }
        }
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use rand::RngExt;
    use rand::SeedableRng;

    pub(crate) fn assert_close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() < tol * (1.0 + b.abs()), "{a} {b}");
    }

    /// random node positions around the given positions
    pub(crate) fn perturb_nodes<const N: usize, const NNODE: usize>(
        nodes: &[[f64; N]; NNODE],
        magnitude: f64,
        seed: u64,
    ) -> [[f64; N]; NNODE] {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(seed);
        nodes.map(|p| p.map(|v| v + magnitude * rng.random_range(-1f64..1f64)))
    }

    /// check the gradient and the hessian of an element with the central difference
    #[allow(clippy::type_complexity)]
    pub(crate) fn check_wdwddw<const N: usize, const NN: usize, const NNODE: usize>(
        p_def: &[[f64; N]; NNODE],
        eval: impl Fn(&[[f64; N]; NNODE]) -> (f64, [[f64; N]; NNODE], [[[f64; NN]; NNODE]; NNODE]),
    ) {
        let eps = 1.0e-5;
        let (_, dw, ddw) = eval(p_def);
        for (j_node, j_dim) in itertools::iproduct!(0..NNODE, 0..N) {
            let perturb = |eps: f64| {
                let mut p = *p_def;
                p[j_node][j_dim] += eps;
                p
            };
            let (wp, dwp, _) = eval(&perturb(eps));
            let (wm, dwm, _) = eval(&perturb(-eps));
            assert_close((wp - wm) / (2. * eps), dw[j_node][j_dim], 1.0e-6);
            for (i_node, i_dim) in itertools::iproduct!(0..NNODE, 0..N) {
                let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                assert_close(num, ddw[i_node][j_node][i_dim + N * j_dim], 1.0e-6);
            }
        }
    }

    fn sample_c<const N: usize>(seed: u64) -> [[f64; N]; N] {
        let identity = std::array::from_fn(|i| std::array::from_fn(|j| (i == j) as i32 as f64));
        right_cauchy_green(&perturb_nodes(&identity, 0.3, seed))
    }

    /// check the stress and the constitutive tensor with the central difference
    fn check_density<const N: usize>(eval: impl Fn(&[[f64; N]; N]) -> EnergyDensity<f64, N>) {
        let eps = 1.0e-5;
        for seed in 0..20 {
            let c = sample_c::<N>(seed);
            let (_, s, constitutive) = eval(&c);
            for (k, l) in itertools::iproduct!(0..N, 0..N) {
                // symmetric perturbation of the strain. Note that `C = 2 * E + I`
                let perturb = |eps: f64| {
                    let mut c = c;
                    c[k][l] += eps;
                    c[l][k] += eps;
                    c
                };
                let (wp, sp, _) = eval(&perturb(eps));
                let (wm, sm, _) = eval(&perturb(-eps));
                assert_close((wp - wm) / (2. * eps), s[k][l], 1.0e-6);
                for (i, j) in itertools::iproduct!(0..N, 0..N) {
                    let num = (sp[i][j] - sm[i][j]) / (2. * eps);
                    assert_close(num, constitutive[i][j][k][l], 1.0e-6);
                }
            }
        }
    }

    #[test]
    fn test_derivatives() {
        check_density::<2>(|c| mooney_rivlin2_reduced(c, 1.3, 0.7));
        check_density::<3>(|c| mooney_rivlin2_reduced(c, 1.3, 0.7));
        check_density::<2>(|c| compression(c, 1.9));
        check_density::<3>(|c| compression(c, 1.9));
        check_density::<2>(|c| pressure(c, 0.6));
        check_density::<3>(|c| pressure(c, 0.6));
    }

    /// the 2D solid is the 3D solid without the out-of-plane deformation
    #[test]
    fn test_plane_strain() {
        for seed in 0..20 {
            let c2 = sample_c::<2>(seed);
            let c3 = [
                [c2[0][0], c2[0][1], 0.],
                [c2[1][0], c2[1][1], 0.],
                [0., 0., 1.],
            ];
            for (d2, d3) in [
                (
                    mooney_rivlin2_reduced(&c2, 1.3, 0.7),
                    mooney_rivlin2_reduced(&c3, 1.3, 0.7),
                ),
                (compression(&c2, 1.9), compression(&c3, 1.9)),
                (pressure(&c2, 0.6), pressure(&c3, 0.6)),
            ] {
                assert_close(d2.0, d3.0, 1.0e-12);
                for (i, j) in itertools::iproduct!(0..2, 0..2) {
                    assert_close(d2.1[i][j], d3.1[i][j], 1.0e-12);
                    for (k, l) in itertools::iproduct!(0..2, 0..2) {
                        assert_close(d2.2[i][j][k][l], d3.2[i][j][k][l], 1.0e-12);
                    }
                }
            }
        }
    }

    /// compare with the expression of the stress in `MakeStressConstitute_Hyper2D` of delfem2
    #[test]
    fn test_stress_hyper2d_delfem2() {
        let (c1, c2, press) = (1.3, 0.7, 0.6);
        for seed in 0..20 {
            let c = sample_c::<2>(seed);
            let (_, s0, _) = mooney_rivlin2_reduced(&c, c1, c2);
            let (_, s1, _) = pressure(&c, press);
            let p1 = c[0][0] + c[1][1] + 1.0;
            let p2 = c[0][0] * c[1][1] + c[0][0] + c[1][1] - c[0][1] * c[1][0];
            let p3 = c[0][0] * c[1][1] - c[0][1] * c[1][0];
            let c_inv = [[c[1][1] / p3, -c[0][1] / p3], [-c[1][0] / p3, c[0][0] / p3]];
            let (inv13, inv23) = (p3.powf(-1. / 3.), p3.powf(-2. / 3.));
            for (i, j) in itertools::iproduct!(0..2, 0..2) {
                let mut s = -2.0 * c2 * inv23 * c[i][j]
                    - 2.0 * (c1 * p1 * inv13 + c2 * 2.0 * p2 * inv23) / 3.0 * c_inv[i][j]
                    + 2.0 * press * p3 * c_inv[i][j];
                if i == j {
                    s += 2.0 * c1 * inv13 + 2.0 * c2 * inv23 * p1;
                }
                assert_close(s0[i][j] + s1[i][j], s, 1.0e-12);
            }
        }
    }

    #[test]
    fn test_known_deformation() {
        // no energy and stress without deformation
        let identity: [[f64; 3]; 3] = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        for (w, s, _) in [
            mooney_rivlin2_reduced(&identity, 1.3, 0.7),
            compression(&identity, 1.9),
        ] {
            assert!(w.abs() < 1.0e-12);
            assert!(s.as_flattened().iter().all(|v| v.abs() < 1.0e-12));
        }
        // the reduced invariants do not change by the uniform scaling
        let scale = identity.map(|v| v.map(|v| v * 1.5));
        let (w, s, _) = mooney_rivlin2_reduced(&scale, 1.3, 0.7);
        assert!(w.abs() < 1.0e-12);
        assert!(s.as_flattened().iter().all(|v| v.abs() < 1.0e-12));
        // simple shear: `i1 = i2 = 3 + k^2`, `i3 = 1`
        let k = 0.4;
        let c = right_cauchy_green(&[[1., k, 0.], [0., 1., 0.], [0., 0., 1.]]);
        assert_close(
            mooney_rivlin2_reduced(&c, 1.3, 0.7).0,
            (1.3 + 0.7) * k * k,
            1.0e-12,
        );
        assert_close(compression(&c, 1.9).0, 0., 1.0e-12);
    }
}

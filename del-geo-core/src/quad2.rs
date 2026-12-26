//! methods for 2D quadrilateral.
//! the coordinates of the points are stored in the array of array as `[[Real;2];4]`
//! where `[xy, Xy, XY, xY]` (i.e., counter-clockwise).
//! The parametric coordinates are in `[-1, 1]`.

pub fn shapefunc<Real>(pco: &[Real; 2]) -> [Real; 4]
where
    Real: num_traits::Float,
{
    let one = Real::one();
    let one4 = one / (one + one + one + one);
    let [r0, r1] = *pco;
    [
        one4 * (one - r0) * (one - r1), // xy
        one4 * (one + r0) * (one - r1), // Xy
        one4 * (one + r0) * (one + r1), // XY
        one4 * (one - r0) * (one + r1), // xY
    ]
}

/// derivative of the shape functions w.r.t. the parametric coordinates
pub fn dndr<Real>(pco: &[Real; 2]) -> [[Real; 2]; 4]
where
    Real: num_traits::Float,
{
    let one = Real::one();
    let one4 = one / (one + one + one + one);
    let [r0, r1] = *pco;
    [
        [-one4 * (one - r1), -one4 * (one - r0)],
        [one4 * (one - r1), -one4 * (one + r0)],
        [one4 * (one + r1), one4 * (one + r0)],
        [-one4 * (one + r1), one4 * (one - r0)],
    ]
}

/// derivative of the shape functions w.r.t. the position
///
/// # Return
/// `(dndx, detjac)`
/// * `dndx[i_node][i_dim]` - gradient of the shape functions
/// * `detjac` - determinant of the jacobian of the parametrization
pub fn dndx<Real>(node2xy: &[[Real; 2]; 4], pco: &[Real; 2]) -> ([[Real; 2]; 4], Real)
where
    Real: num_traits::Float,
{
    let dndr = dndr(pco);
    let dxdr: [[Real; 2]; 2] = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            (0..4).fold(Real::zero(), |sum, i_node| {
                sum + node2xy[i_node][i] * dndr[i_node][j]
            })
        })
    });
    let detjac = dxdr[0][0] * dxdr[1][1] - dxdr[0][1] * dxdr[1][0];
    let dndx = dndr.map(|g| {
        [
            (g[0] * dxdr[1][1] - g[1] * dxdr[1][0]) / detjac,
            (g[1] * dxdr[0][0] - g[0] * dxdr[0][1]) / detjac,
        ]
    });
    (dndx, detjac)
}

/// gradient of the shape functions at a quadrature point and the area of the quadrature point
pub fn grad_shapefunc<Real>(
    node2xy: &[[Real; 2]; 4],
    quadrature: &[[Real; 2]],
    ir0: usize,
    ir1: usize,
) -> ([[Real; 2]; 4], Real)
where
    Real: num_traits::Float,
{
    let (dndx, detjac) = dndx(node2xy, &[quadrature[ir0][0], quadrature[ir1][0]]);
    (dndx, detjac * quadrature[ir0][1] * quadrature[ir1][1])
}

/// integrate the energy density over the element
#[allow(clippy::type_complexity)]
fn wdwddw_solidhyper<Real>(
    p_ini: &[[Real; 2]; 4],
    p_def: &[[Real; 2]; 4],
    i_gauss_degree: usize,
    energy_density: impl Fn(&[[Real; 2]; 2]) -> crate::eqn_solidhyper::EnergyDensity<Real, 2>,
) -> (Real, [[Real; 2]; 4], [[[Real; 4]; 4]; 4])
where
    Real: num_traits::Float + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    use crate::eqn_solidhyper as eqn;
    use crate::quadrature_line::QuadratureLine;
    let zero = Real::zero();
    let quadrature: &[[Real; 2]] = crate::quadrature_line::Quad::<Real>::hoge(i_gauss_degree);
    let nq = quadrature.len();
    let mut w = zero;
    let mut dw = [[zero; 2]; 4];
    let mut ddw = [[[zero; 4]; 4]; 4];
    for (ir0, ir1) in itertools::iproduct!(0..nq, 0..nq) {
        let (dndx, detwei) = grad_shapefunc(p_ini, quadrature, ir0, ir1);
        let f = eqn::deformation_gradient(&dndx, p_def);
        let density = energy_density(&eqn::right_cauchy_green(&f));
        eqn::add_wdwddw((&mut w, &mut dw, &mut ddw), &f, &dndx, &density, detwei);
    }
    (w, dw, ddw)
}

/// elastic energy of the 2nd order Mooney-Rivlin material with the reduced invariants
/// in the plane strain condition
///
/// The energy is per unit thickness.
/// See [`crate::eqn_solidhyper::mooney_rivlin2_reduced`] for the energy density.
///
/// * `p_ini` - undeformed node positions
/// * `p_def` - deformed node positions
/// * `c1`, `c2` - parameters of the material
/// * `i_gauss_degree` - index of the Gaussian quadrature (`i_gauss_degree + 1` points in each axis)
///
/// # Return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 2x2 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_mooney_rivlin2_reduced<Real>(
    p_ini: &[[Real; 2]; 4],
    p_def: &[[Real; 2]; 4],
    c1: Real,
    c2: Real,
    i_gauss_degree: usize,
) -> (Real, [[Real; 2]; 4], [[[Real; 4]; 4]; 4])
where
    Real: num_traits::Float + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    wdwddw_solidhyper(p_ini, p_def, i_gauss_degree, |c| {
        crate::eqn_solidhyper::mooney_rivlin2_reduced(c, c1, c2)
    })
}

/// elastic energy to penalize the volume change in the plane strain condition
///
/// See [`crate::eqn_solidhyper::compression`] for the energy density.
///
/// * `stiff` - stiffness against the volume change
///
/// The other arguments and the return value are the same as [`wdwddw_mooney_rivlin2_reduced`].
#[allow(clippy::type_complexity)]
pub fn wdwddw_compression<Real>(
    p_ini: &[[Real; 2]; 4],
    p_def: &[[Real; 2]; 4],
    stiff: Real,
    i_gauss_degree: usize,
) -> (Real, [[Real; 2]; 4], [[[Real; 4]; 4]; 4])
where
    Real: num_traits::Float + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    wdwddw_solidhyper(p_ini, p_def, i_gauss_degree, |c| {
        crate::eqn_solidhyper::compression(c, stiff)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eqn_solidhyper::tests::{assert_close, check_wdwddw, perturb_nodes};

    const SQUARE: [[f64; 2]; 4] = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];

    #[test]
    fn test_shapefunc() {
        let node2xy = perturb_nodes(&SQUARE, 0.2, 0);
        let pco = [0.3, -0.6];
        let eps = 1.0e-5;
        for i_node in 0..4 {
            for (j_node, v) in shapefunc(&SQUARE[i_node]).into_iter().enumerate() {
                assert_close(v, if i_node == j_node { 1. } else { 0. }, 1.0e-12);
            }
        }
        let dndr = dndr(&pco);
        for i_dim in 0..2 {
            let (mut pp, mut pm) = (pco, pco);
            pp[i_dim] += eps;
            pm[i_dim] -= eps;
            let (np, nm) = (shapefunc(&pp), shapefunc(&pm));
            for i_node in 0..4 {
                assert_close(
                    (np[i_node] - nm[i_node]) / (2. * eps),
                    dndr[i_node][i_dim],
                    1.0e-8,
                );
            }
        }
        // the gradient of the position is identity
        let (dndx, _) = dndx(&node2xy, &pco);
        let f = crate::eqn_solidhyper::deformation_gradient(&dndx, &node2xy);
        for (i, j) in itertools::iproduct!(0..2, 0..2) {
            assert_close(f[i][j], if i == j { 1. } else { 0. }, 1.0e-12);
        }
        // the sum of the area of the quadrature points is the area
        let area = crate::tri2::area(&node2xy[0], &node2xy[1], &node2xy[2])
            + crate::tri2::area(&node2xy[0], &node2xy[2], &node2xy[3]);
        let quadrature = &crate::quadrature_line::IDX2POSWEIGHT_F64[1..3];
        let sum: f64 = itertools::iproduct!(0..2, 0..2)
            .map(|(ir0, ir1)| grad_shapefunc(&node2xy, quadrature, ir0, ir1).1)
            .sum();
        assert_close(sum, area, 1.0e-12);
    }

    #[test]
    fn test_wdwddw_solidhyper() {
        for seed in 0..10 {
            let p_ini = perturb_nodes(&SQUARE, 0.2, seed);
            let p_def = perturb_nodes(&p_ini, 0.2, 100 + seed);
            for i_gauss in 0..3 {
                check_wdwddw(&p_def, |p| {
                    wdwddw_mooney_rivlin2_reduced(&p_ini, p, 1.3, 0.7, i_gauss)
                });
                check_wdwddw(&p_def, |p| wdwddw_compression(&p_ini, p, 1.9, i_gauss));
            }
        }
    }

    /// uniform deformation of a distorted element followed by a rigid motion
    #[test]
    fn test_uniform_deformation() {
        let p_ini = perturb_nodes(&SQUARE, 0.2, 0);
        let area = crate::tri2::area(&p_ini[0], &p_ini[1], &p_ini[2])
            + crate::tri2::area(&p_ini[0], &p_ini[2], &p_ini[3]);
        let (sin, cos) = 0.7f64.sin_cos();
        let deform = |a: f64, b: f64, k: f64| {
            p_ini.map(|[x, y]| {
                let (x, y) = (a * x + k * y, b * y);
                [cos * x - sin * y + 0.3, sin * x + cos * y - 0.2]
            })
        };
        // rigid
        let p_def = deform(1., 1., 0.);
        for (w, dw, _) in [
            wdwddw_mooney_rivlin2_reduced(&p_ini, &p_def, 1.3, 0.7, 1),
            wdwddw_compression(&p_ini, &p_def, 1.9, 1),
        ] {
            assert!(w.abs() < 1.0e-12);
            assert!(dw.as_flattened().iter().all(|v| v.abs() < 1.0e-12));
        }
        // simple shear
        let k = 0.4;
        let (w, _, _) = wdwddw_mooney_rivlin2_reduced(&p_ini, &deform(1., 1., k), 1.3, 0.7, 1);
        assert_close(w, area * (1.3 + 0.7) * k * k, 1.0e-12);
        // stretch
        let (a, b) = (1.2, 0.9);
        let (w, _, _) = wdwddw_compression(&p_ini, &deform(a, b, 0.), 1.9, 1);
        let i3 = a * a * b * b;
        assert_close(w, area * 0.5 * 1.9 * (i3 - 1.) * (i3 - 1.), 1.0e-12);
    }
}

// -------------------------------------------
// linear elastic solid

/// stiffness matrix of the linear elastic solid in the plane strain condition
///
/// This is a port of `EMat_SolidLinear2_QuadOrth_GaussInt` in delfem2, which is only for the
/// `lx` x `ly` rectangle, i.e., `node2xy = [[0, 0], [lx, 0], [lx, ly], [0, ly]]`.
///
/// * `node2xy` - undeformed node positions
/// * `lambda`, `myu` - Lamé parameters
/// * `i_gauss_degree` - index of the Gaussian quadrature (`i_gauss_degree + 1` points in each axis)
///
/// # Return
/// `ddw[i_node][j_node]` - hessian of the energy per unit thickness w.r.t. the displacement
/// (column-major 2x2 matrix)
pub fn ddw_solidlinear<Real>(
    node2xy: &[[Real; 2]; 4],
    lambda: Real,
    myu: Real,
    i_gauss_degree: usize,
) -> [[[Real; 4]; 4]; 4]
where
    Real: num_traits::Float + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    use crate::quadrature_line::QuadratureLine;
    let quadrature: &[[Real; 2]] = crate::quadrature_line::Quad::<Real>::hoge(i_gauss_degree);
    let nq = quadrature.len();
    let mut ddw = [[[Real::zero(); 4]; 4]; 4];
    for (ir0, ir1) in itertools::iproduct!(0..nq, 0..nq) {
        let (dndx, detwei) = grad_shapefunc(node2xy, quadrature, ir0, ir1);
        crate::eqn_solidlinear::add_ddw(&mut ddw, &dndx, lambda, myu, detwei);
    }
    ddw
}

#[cfg(test)]
mod tests_solidlinear {
    use super::*;

    #[test]
    fn test_ddw_solidlinear() {
        let node2xy = [[0.1, -0.2], [1.3, 0.1], [1.2, 1.1], [-0.1, 0.9]];
        let area = crate::tri2::area(&node2xy[0], &node2xy[1], &node2xy[2])
            + crate::tri2::area(&node2xy[0], &node2xy[2], &node2xy[3]);
        for i_gauss_degree in 1..4 {
            crate::eqn_solidlinear::tests::check_static(
                &node2xy,
                area,
                |u, lambda, myu, rho, g| {
                    let ddw = ddw_solidlinear(&node2xy, lambda, myu, i_gauss_degree);
                    let force = [g.map(|g| g * rho * area * 0.25); 4];
                    let (w, dw) = crate::eqn_solidlinear::wdw_from_ddw(&ddw, &force, u);
                    (w, dw, ddw)
                },
            );
        }
    }
}

// -------------------------------------------
// Poisson equation

/// stiffness matrix of the Laplacian, i.e., hessian of the integral of `0.5 * |grad(value)|^2`
///
/// This is a port of `EMat_Poisson2_QuadOrth_GaussInt` in delfem2, which is only for the
/// `lx` x `ly` rectangle, i.e., `node2xy = [[0, 0], [lx, 0], [lx, ly], [0, ly]]`.
///
/// * `node2xy` - node positions
/// * `i_gauss_degree` - index of the Gaussian quadrature (`i_gauss_degree + 1` points in each axis).
///   `i_gauss_degree = 1` is enough for the exact integration on a parallelogram
///
/// # Return
/// `ddw[i_node][j_node]` - hessian w.r.t. the values at the nodes
pub fn ddw_poisson<Real>(node2xy: &[[Real; 2]; 4], i_gauss_degree: usize) -> [[[Real; 1]; 4]; 4]
where
    Real: num_traits::Float + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    use crate::quadrature_line::QuadratureLine;
    let quadrature: &[[Real; 2]] = crate::quadrature_line::Quad::<Real>::hoge(i_gauss_degree);
    let nq = quadrature.len();
    let mut ddw = [[[Real::zero(); 1]; 4]; 4];
    for (ir0, ir1) in itertools::iproduct!(0..nq, 0..nq) {
        let (dndx, detwei) = grad_shapefunc(node2xy, quadrature, ir0, ir1);
        crate::eqn_poisson::add_ddw(&mut ddw, &dndx, Real::one(), detwei);
    }
    ddw
}

/// closed form of [`ddw_poisson`] for the `lx` x `ly` rectangle
///
/// This is a port of `EMat_Poission2_QuadOrth` in delfem2.
pub fn ddw_poisson_rectangle<Real>(lx: Real, ly: Real) -> [[[Real; 1]; 4]; 4]
where
    Real: num_traits::Float,
{
    let two = Real::one() + Real::one();
    let one6 = Real::one() / (two + two + two);
    let (lxy, lyx) = (ly / lx, lx / ly);
    let diagonal = [two * one6 * (lxy + lyx)];
    let edge_x = [one6 * (lyx - two * lxy)]; // nodes share an edge parallel to the x-axis
    let edge_y = [one6 * (lxy - two * lyx)]; // nodes share an edge parallel to the y-axis
    let opposite = [-one6 * (lxy + lyx)];
    [
        [diagonal, edge_x, opposite, edge_y],
        [edge_x, diagonal, edge_y, opposite],
        [opposite, edge_y, diagonal, edge_x],
        [edge_y, opposite, edge_x, diagonal],
    ]
}

#[cfg(test)]
mod tests_poisson {
    use super::*;
    use crate::eqn_poisson::tests::{ALPHA, check_poisson};
    use crate::eqn_solidhyper::tests::assert_close;

    #[test]
    fn test_ddw_poisson() {
        let node2xy = [[0.1, -0.2], [1.3, 0.1], [1.2, 1.1], [-0.1, 0.9]];
        let area = crate::tri2::area(&node2xy[0], &node2xy[1], &node2xy[2])
            + crate::tri2::area(&node2xy[0], &node2xy[2], &node2xy[3]);
        for i_gauss_degree in 1..4 {
            let ddw = ddw_poisson(&node2xy, i_gauss_degree).map(|r| r.map(|v| [v[0] * ALPHA]));
            check_poisson(&node2xy, area, |u, source| {
                let force = source * area * 0.25;
                let ku: [f64; 4] =
                    std::array::from_fn(|i| (0..4).map(|j| ddw[i][j][0] * u[j]).sum());
                let w = (0..4).map(|i| (0.5 * ku[i] - force) * u[i]).sum();
                (w, ku.map(|v| v - force), ddw)
            });
        }
    }

    #[test]
    fn test_ddw_poisson_rectangle() {
        let (lx, ly) = (1.4, 0.6);
        let ddw0 = ddw_poisson_rectangle(lx, ly);
        for i_gauss_degree in 1..4 {
            let ddw1 = ddw_poisson(&[[0., 0.], [lx, 0.], [lx, ly], [0., ly]], i_gauss_degree);
            for (i, j) in itertools::iproduct!(0..4, 0..4) {
                assert_close(ddw0[i][j][0], ddw1[i][j][0], 1.0e-12);
            }
        }
    }
}

// -------------------------------------------
// elasto-plastic solid

/// incremental potential of the elasto-plastic solid in the plane strain condition
///
/// The elasticity is the quadratic energy of the Hencky strain and the plasticity is the von Mises
/// model with the linear isotropic hardening. See [`crate::eqn_elastoplastic`] for the detail.
/// The potential is per unit thickness and integrated with 2x2 Gaussian quadrature.
///
/// * `p_ini` - undeformed node positions
/// * `p_def` - deformed node positions at the end of the step
/// * `quadrature2state` - history variables of the quadrature points at the beginning of the step
/// * `material` - material parameters
///
/// # Return
/// `None` if the element is inverted at a quadrature point. Otherwise, `(w, dw, ddw, quadrature2state)`
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`, i.e., internal force
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 2x2 matrix), i.e., consistent tangent
/// * `quadrature2state` - history variables at the end of the step
#[allow(clippy::type_complexity)]
pub fn wdwddw_elastoplastic<Real>(
    p_ini: &[[Real; 2]; 4],
    p_def: &[[Real; 2]; 4],
    quadrature2state: &[crate::eqn_elastoplastic::PlasticState<Real>; 4],
    material: &crate::eqn_elastoplastic::Material<Real>,
) -> Option<(
    Real,
    [[Real; 2]; 4],
    [[[Real; 4]; 4]; 4],
    [crate::eqn_elastoplastic::PlasticState<Real>; 4],
)>
where
    Real: num_traits::Float + std::fmt::Debug + 'static,
    crate::quadrature_line::Quad<Real>: crate::quadrature_line::QuadratureLine<Real>,
{
    use crate::eqn_elastoplastic as eqn;
    use crate::quadrature_line::QuadratureLine;
    let zero = Real::zero();
    let quadrature: &[[Real; 2]] = crate::quadrature_line::Quad::<Real>::hoge(1);
    let mut w = zero;
    let mut dw = [[zero; 2]; 4];
    let mut ddw = [[[zero; 4]; 4]; 4];
    let mut quadrature2state_new = *quadrature2state;
    for (state, (ir0, ir1)) in quadrature2state_new
        .iter_mut()
        .zip(itertools::iproduct!(0..2, 0..2))
    {
        let (dndx, detwei) = grad_shapefunc(p_ini, quadrature, ir0, ir1);
        let f = crate::eqn_solidhyper::deformation_gradient(&dndx, p_def);
        let response = eqn::plane_strain(&f, state, material)?;
        eqn::add_wdwddw((&mut w, &mut dw, &mut ddw), &dndx, &response, detwei);
        *state = response.state;
    }
    Some((w, dw, ddw, quadrature2state_new))
}

#[cfg(test)]
mod tests_elastoplastic {
    use super::*;
    use crate::eqn_elastoplastic::tests::{MATERIAL, sample_state};
    use crate::eqn_elastoplastic::{Material, PlasticState};
    use crate::eqn_solidhyper::tests::{assert_close, check_wdwddw, perturb_nodes};

    const SQUARE: [[f64; 2]; 4] = [[-1., -1.], [1., -1.], [1., 1.], [-1., 1.]];

    #[test]
    fn test_wdwddw_elastoplastic() {
        for seed in 0..10 {
            let p_ini = perturb_nodes(&SQUARE, 0.2, seed);
            let p_def = perturb_nodes(&p_ini, 0.2, 100 + seed);
            let states = std::array::from_fn(|i| sample_state(4 * seed + i as u64));
            check_wdwddw(&p_def, |p| {
                let (w, dw, ddw, _) = wdwddw_elastoplastic(&p_ini, p, &states, &MATERIAL).unwrap();
                (w, dw, ddw)
            });
        }
    }

    /// The hessian at the rest shape is the stiffness matrix of the linear elasticity
    #[test]
    fn test_small_deformation() {
        let p_ini = perturb_nodes(&SQUARE, 0.2, 0);
        let states = [PlasticState::new(); 4];
        let (w, dw, ddw, _) = wdwddw_elastoplastic(&p_ini, &p_ini, &states, &MATERIAL).unwrap();
        assert!(w.abs() < 1.0e-12);
        assert!(dw.as_flattened().iter().all(|v| v.abs() < 1.0e-12));
        let ddw1 = ddw_solidlinear(&p_ini, MATERIAL.lambda, MATERIAL.myu, 1);
        for (i, j, k) in itertools::iproduct!(0..4, 0..4, 0..4) {
            assert_close(ddw[i][j][k], ddw1[i][j][k], 1.0e-10);
        }
    }

    /// A distorted element under the uniform simple shear, which yields when the shear stress
    /// is `yield_stress / sqrt(3)`. All the quadrature points have the same state.
    #[test]
    fn test_uniform_shear() {
        let material = Material {
            hardening: 0.0,
            yield_stress: 1.0e-3,
            ..MATERIAL
        };
        let p_ini = perturb_nodes(&SQUARE, 0.2, 0);
        let area = crate::tri2::area(&p_ini[0], &p_ini[1], &p_ini[2])
            + crate::tri2::area(&p_ini[0], &p_ini[2], &p_ini[3]);
        let tau_yield = material.yield_stress / 3f64.sqrt();
        let gamma = 2. * tau_yield / material.myu; // twice of the yield strain
        let p_def = p_ini.map(|[x, y]| [x + gamma * y, y]);
        let (w, _, _, states) =
            wdwddw_elastoplastic(&p_ini, &p_def, &[PlasticState::new(); 4], &material).unwrap();
        // elastic energy and dissipation
        let w1 = area * tau_yield * (0.5 * gamma + 0.25 * gamma);
        assert!((w - w1).abs() < 1.0e-3 * w1, "{w} {w1}");
        for state in states {
            assert!((state.alpha - 0.5 * gamma / 3f64.sqrt()).abs() < 1.0e-3 * gamma);
            assert_close(state.alpha, states[0].alpha, 1.0e-12);
        }
        // inversion
        let p_inv = p_ini.map(|[x, y]| [-x, y]);
        assert!(wdwddw_elastoplastic(&p_ini, &p_inv, &states, &material).is_none());
    }
}

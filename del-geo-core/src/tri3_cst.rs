//! CST (Constant Strain Triangle) element for the in-plane deformation of a 3D triangle
//! with the St.Venant-Kirchhoff material.
//!
//! This is a port of `fem_stvk.cpp` in delfem2.

/// gradient of the shape functions and the area
///
/// The gradient is independent of the orientation of the triangle.
pub(crate) fn dndx_area<T>(p_ini: &[[T; 2]; 3]) -> ([[T; 2]; 3], T)
where
    T: num_traits::Float,
{
    let area = crate::tri2::area(&p_ini[0], &p_ini[1], &p_ini[2]).abs();
    let ([dx, dy], _) = crate::tri2::dldx(&p_ini[0], &p_ini[1], &p_ini[2]);
    (std::array::from_fn(|i| [dx[i], dy[i]]), area)
}

/// orthonormal basis `[ex, ey]` on a 3D triangle and the vertex positions in the basis
pub(crate) fn to_local<T>(p: &[[T; 3]; 3]) -> ([[T; 3]; 2], [[T; 2]; 3])
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let ex = p[1].sub(&p[0]).normalize();
    let ey = crate::tri3::normal(&p[0], &p[1], &p[2])
        .cross(&ex)
        .normalize();
    let q = p.map(|p_i| {
        let v = p_i.sub(&p[0]);
        [v.dot(&ex), v.dot(&ey)]
    });
    ([ex, ey], q)
}

/// columns of the 3x2 deformation gradient
pub(crate) fn deformation_gradient<T>(dndx: &[[T; 2]; 3], p_def: &[[T; 3]; 3]) -> [[T; 3]; 2]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    std::array::from_fn(|i| {
        let e1 = p_def[1].sub(&p_def[0]).scale(dndx[1][i]);
        let e2 = p_def[2].sub(&p_def[0]).scale(dndx[2][i]);
        e1.add(&e2)
    })
}

/// Green-Lagrange strain `[exx, eyy, 2 * exy]`
fn green_lagrange_strain<T>(f: &[[T; 3]; 2]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let one = T::one();
    let half = one / (one + one);
    [
        (f[0].dot(&f[0]) - one) * half,
        (f[1].dot(&f[1]) - one) * half,
        f[0].dot(&f[1]),
    ]
}

/// derivative of the Green-Lagrange strain `[i_strain][i_node][i_dim]`
fn dstrain<T>(dndx: &[[T; 2]; 3], f: &[[T; 3]; 2]) -> [[[T; 3]; 3]; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    [
        dndx.map(|g| f[0].scale(g[0])),
        dndx.map(|g| f[1].scale(g[1])),
        dndx.map(|g| f[0].scale(g[1]).add(&f[1].scale(g[0]))),
    ]
}

/// 2nd Piola-Kirchhoff stress `[sxx, syy, sxy]` from the strain `[exx, eyy, 2 * exy]`
fn stress<T>(e: &[T; 3], lambda: T, myu: T) -> [T; 3]
where
    T: num_traits::Float,
{
    let two = T::one() + T::one();
    let tr = lambda * (e[0] + e[1]);
    [tr + two * myu * e[0], tr + two * myu * e[1], myu * e[2]]
}

/// remove the compression from the 2D stress `[sxx, syy, sxy]`
pub(crate) fn project_spd<T>(s: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float + std::fmt::Debug,
{
    let zero = T::zero();
    let (u, l) = crate::mat2_sym::eigen_decomposition(&[s[0], s[2], s[1]]);
    let l = l.map(|v| v.max(zero));
    [
        l[0] * u[0] * u[0] + l[1] * u[2] * u[2],
        l[0] * u[1] * u[1] + l[1] * u[3] * u[3],
        l[0] * u[0] * u[1] + l[1] * u[2] * u[3],
    ]
}

/// Green-Lagrange strain of a triangle and its derivative
///
/// * `p_ini` - undeformed 2D vertex positions
/// * `p_def` - deformed 3D vertex positions
///
/// # return
/// `(c, dcdp)`
/// * `c` - strain `[exx, eyy, 2 * exy]`
/// * `dcdp[i_strain][i_node][i_dim]` - derivative of `c[i_strain]` w.r.t. `p_def[i_node][i_dim]`
pub fn cdc_green_lagrange_strain<T>(
    p_ini: &[[T; 2]; 3],
    p_def: &[[T; 3]; 3],
) -> ([T; 3], [[[T; 3]; 3]; 3])
where
    T: num_traits::Float,
{
    let (dndx, _) = dndx_area(p_ini);
    let f = deformation_gradient(&dndx, p_def);
    (green_lagrange_strain(&f), dstrain(&dndx, &f))
}

/// geometric stiffness `s : (gi * gj^T)` between two nodes for the stress `[sxx, syy, sxy]`
pub(crate) fn geometric_stiffness<T>(s: &[T; 3], gi: &[T; 2], gj: &[T; 2]) -> T
where
    T: num_traits::Float,
{
    s[0] * gi[0] * gj[0] + s[1] * gi[1] * gj[1] + s[2] * (gi[0] * gj[1] + gi[1] * gj[0])
}

/// elastic energy of the St.Venant-Kirchhoff material and its gradient
///
/// This is the same energy as [`wdwddw_stvk`], but the undeformed shape is given in 2D.
///
/// * `p_ini` - undeformed 2D vertex positions
/// * `p_def` - deformed 3D vertex positions
/// * `lambda`, `myu` - Lamé parameters
///
/// # return
/// `(w, dw)` where `dw[i_node][i_dim]` is the gradient w.r.t. `p_def`
pub fn wdw_stvk<T>(p_ini: &[[T; 2]; 3], p_def: &[[T; 3]; 3], lambda: T, myu: T) -> (T, [[T; 3]; 3])
where
    T: num_traits::Float,
{
    let half = T::one() / (T::one() + T::one());
    let (dndx, area) = dndx_area(p_ini);
    let f = deformation_gradient(&dndx, p_def);
    let e = green_lagrange_strain(&f);
    let s = stress(&e, lambda, myu);
    let b = dstrain(&dndx, &f);
    let w = half * area * (e[0] * s[0] + e[1] * s[1] + e[2] * s[2]);
    let dw = std::array::from_fn(|i_node| {
        std::array::from_fn(|i_dim| {
            area * (b[0][i_node][i_dim] * s[0]
                + b[1][i_node][i_dim] * s[1]
                + b[2][i_node][i_dim] * s[2])
        })
    });
    (w, dw)
}

/// elastic energy of the St.Venant-Kirchhoff material and its 1st and 2nd derivatives
///
/// The energy is `area * (0.5 * lambda * tr(E)^2 + myu * tr(E^2))` where `E` is the
/// Green-Lagrange strain. The energy is per unit thickness.
///
/// * `p_ini` - undeformed 3D vertex positions
/// * `p_def` - deformed 3D vertex positions
/// * `lambda`, `myu` - Lamé parameters
/// * `is_spd_projection` - if `true`, the compressive stress is ignored in the hessian to make it
///   positive semi-definite. The hessian in delfem2 is always projected.
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 3x3 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_stvk<T>(
    p_ini: &[[T; 3]; 3],
    p_def: &[[T; 3]; 3],
    lambda: T,
    myu: T,
    is_spd_projection: bool,
) -> (T, [[T; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float + std::fmt::Debug,
{
    let zero = T::zero();
    let (_, p_ini) = to_local(p_ini);
    let (w, dw) = wdw_stvk(&p_ini, p_def, lambda, myu);
    let (dndx, area) = dndx_area(&p_ini);
    let f = deformation_gradient(&dndx, p_def);
    let b = dstrain(&dndx, &f);
    let s = stress(&green_lagrange_strain(&f), lambda, myu);
    let s = if is_spd_projection {
        project_spd(&s)
    } else {
        s
    };
    let mut ddw = [[[zero; 9]; 3]; 3];
    for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
        let ds = stress(&b.map(|b_k| b_k[j_node][j_dim]), lambda, myu);
        for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
            ddw[i_node][j_node][i_dim + 3 * j_dim] = area
                * (b[0][i_node][i_dim] * ds[0]
                    + b[1][i_node][i_dim] * ds[1]
                    + b[2][i_node][i_dim] * ds[2]);
        }
    }
    for (i_node, j_node) in itertools::iproduct!(0..3, 0..3) {
        let v = area * geometric_stiffness(&s, &dndx[i_node], &dndx[j_node]);
        for i_dim in 0..3 {
            let d = &mut ddw[i_node][j_node][i_dim * 4];
            *d = *d + v;
        }
    }
    (w, dw, ddw)
}

/// sensitivity of the St.Venant-Kirchhoff material w.r.t. the undeformed shape
///
/// The arguments are the same as [`wdwddw_stvk`].
///
/// # return
/// `(dw, ddw, drdp)`
/// * `dw[i_node][i_dim]` - gradient of the energy w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian of the energy w.r.t. `p_def` (column-major 3x3 matrix)
/// * `drdp[i_node][j_node][i_dim + 3 * j_dim]` - derivative of `dw[i_node][i_dim]`
///   w.r.t. `p_ini[j_node][j_dim]`
#[allow(clippy::type_complexity)]
pub fn dwddw_stvk_sensitivity<T>(
    p_ini: &[[T; 3]; 3],
    p_def: &[[T; 3]; 3],
    lambda: T,
    myu: T,
    is_spd_projection: bool,
) -> ([[T; 3]; 3], [[[T; 9]; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float + std::fmt::Debug,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let (_, dw, ddw) = wdwddw_stvk(p_ini, p_def, lambda, myu, is_spd_projection);
    let (basis, p_ini) = to_local(p_ini);
    let (dndx, area) = dndx_area(&p_ini);
    let f = deformation_gradient(&dndx, p_def);
    let s = stress(&green_lagrange_strain(&f), lambda, myu);
    // `F * S * g`
    let fsg = |f: &[[T; 3]; 2], s: &[T; 3], g: &[T; 2]| -> [T; 3] {
        let sg = [s[0] * g[0] + s[2] * g[1], s[2] * g[0] + s[1] * g[1]];
        f[0].scale(sg[0]).add(&f[1].scale(sg[1]))
    };
    let mut drdp = [[[zero; 9]; 3]; 3];
    // Move the undeformed vertex along the tangent directions. The movement along the normal
    // direction does not change the shape of the triangle in the first order.
    for (j_node, a) in itertools::iproduct!(0..3, 0..2) {
        let gj = &dndx[j_node];
        // `d(area) = area * gj[a]`, `d(dndx[i]) = -dndx[i][a] * gj`
        let df = gj.map(|v| f[a].scale(-v));
        let de = [
            f[0].dot(&df[0]),
            f[1].dot(&df[1]),
            f[0].dot(&df[1]) + f[1].dot(&df[0]),
        ];
        let ds = stress(&de, lambda, myu);
        for i_node in 0..3 {
            let gi = &dndx[i_node];
            let dr = fsg(&f, &s, gi)
                .scale(gj[a])
                .add(&fsg(&df, &s, gi))
                .add(&fsg(&f, &ds, gi))
                .sub(&fsg(&f, &s, gj).scale(gi[a]));
            crate::mat3_col_major::add_in_place_scaled_outer_product(
                &mut drdp[i_node][j_node],
                area,
                &dr,
                &basis[a],
            );
        }
    }
    (dw, ddw, drdp)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vec3::Vec3;
    use rand::RngExt;
    use rand::SeedableRng;

    const LAMBDA: f64 = 1.3;
    const MYU: f64 = 1.9;
    type Tri = [[f64; 3]; 3];

    /// random (undeformed, deformed) triangles
    fn samples() -> Vec<(Tri, Tri)> {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let mut res = vec![];
        while res.len() < 100 {
            let [p_ini, p_def]: [Tri; 2] = std::array::from_fn(|_| {
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1f64)))
            });
            if crate::tri3::area(&p_ini[0], &p_ini[1], &p_ini[2]) > 0.3 {
                res.push((p_ini, p_def));
            }
        }
        res
    }

    fn perturb(p: &Tri, i_node: usize, i_dim: usize, eps: f64) -> Tri {
        let mut q = *p;
        q[i_node][i_dim] += eps;
        q
    }

    fn assert_close(num: f64, ana: f64) {
        assert!(
            (num - ana).abs() < 1.0e-5 * (1.0 + ana.abs()),
            "{num} {ana}"
        );
    }

    #[test]
    fn test_cdc_green_lagrange_strain() {
        let eps = 1.0e-5;
        for (p_ini, p_def) in samples() {
            // both orientations of the undeformed triangle are tested
            let p_ini = p_ini.map(|p| [p[0], p[1]]);
            if crate::tri2::area(&p_ini[0], &p_ini[1], &p_ini[2]).abs() < 0.2 {
                continue;
            }
            let (_, dcdp) = cdc_green_lagrange_strain(&p_ini, &p_def);
            for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
                let pp = perturb(&p_def, i_node, i_dim, eps);
                let pm = perturb(&p_def, i_node, i_dim, -eps);
                let (cp, _) = cdc_green_lagrange_strain(&p_ini, &pp);
                let (cm, _) = cdc_green_lagrange_strain(&p_ini, &pm);
                for k in 0..3 {
                    let num = (cp[k] - cm[k]) / (2. * eps);
                    assert_close(num, dcdp[k][i_node][i_dim]);
                }
            }
            // known deformation followed by a rigid motion
            let (sx, sy, shear) = (1.5, 0.8, 0.3);
            let rot = crate::vec3_axisangle::to_mat3(&[0.3, -0.7, 0.5]);
            let p_def = p_ini.map(|[x, y]| {
                let q = [sx * x + shear * y, sy * y, 0.];
                crate::mat3_col_major::mult_vec(&rot, &q).add(&[0.1, 0.2, 0.3])
            });
            let (c, _) = cdc_green_lagrange_strain(&p_ini, &p_def);
            assert_close(c[0], 0.5 * (sx * sx - 1.));
            assert_close(c[1], 0.5 * (sy * sy + shear * shear - 1.));
            assert_close(c[2], sx * shear);
            let (w, _) = wdw_stvk(&p_ini, &p_def, LAMBDA, MYU);
            let tr = c[0] + c[1];
            let density =
                0.5 * LAMBDA * tr * tr + MYU * (c[0] * c[0] + c[1] * c[1] + 0.5 * c[2] * c[2]);
            let area = crate::tri2::area(&p_ini[0], &p_ini[1], &p_ini[2]).abs();
            assert_close(w, density * area);
        }
    }

    #[test]
    fn test_wdwddw_stvk() {
        let eps = 1.0e-5;
        for (p_ini, p_def) in samples() {
            let eval = |p: &Tri| wdwddw_stvk(&p_ini, p, LAMBDA, MYU, false);
            // the undeformed shape is tested too
            for p_def in [p_def, p_ini] {
                let (_, dw, ddw) = eval(&p_def);
                for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
                    let (wp, dwp, _) = eval(&perturb(&p_def, j_node, j_dim, eps));
                    let (wm, dwm, _) = eval(&perturb(&p_def, j_node, j_dim, -eps));
                    assert_close((wp - wm) / (2. * eps), dw[j_node][j_dim]);
                    for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
                        let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                        assert_close(num, ddw[i_node][j_node][i_dim + 3 * j_dim]);
                    }
                }
            }
            let (w, dw, _) = eval(&p_ini);
            assert!(w.abs() < 1.0e-20);
            assert!(dw.iter().all(|v| v.norm() < 1.0e-10));
        }
    }

    #[test]
    fn test_spd_projection() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let mut num_indefinite = 0;
        for (p_ini, p_def) in samples() {
            // compressed by the scaling
            let p_def = p_def.map(|p| p.scale(0.5));
            let ddw = wdwddw_stvk(&p_ini, &p_def, LAMBDA, MYU, false).2;
            let ddw_spd = wdwddw_stvk(&p_ini, &p_def, LAMBDA, MYU, true).2;
            for _ in 0..100 {
                let x: Tri =
                    std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1.)));
                let xax = |a: &[[[f64; 9]; 3]; 3]| -> f64 {
                    itertools::iproduct!(0..3, 0..3)
                        .map(|(i, j)| x[i].dot(&crate::mat3_col_major::mult_vec(&a[i][j], &x[j])))
                        .sum()
                };
                assert!(xax(&ddw_spd) > -1.0e-10);
                if xax(&ddw) < -1.0e-3 {
                    num_indefinite += 1;
                }
            }
            // the projection does nothing for a stretched triangle
            let p_def = p_ini.map(|p| [p[0] * 1.2, p[1] * 1.3, p[2] * 1.4]);
            let ddw = wdwddw_stvk(&p_ini, &p_def, LAMBDA, MYU, false).2;
            let ddw_spd = wdwddw_stvk(&p_ini, &p_def, LAMBDA, MYU, true).2;
            for (i, j, k) in itertools::iproduct!(0..3, 0..3, 0..9) {
                assert!((ddw[i][j][k] - ddw_spd[i][j][k]).abs() < 1.0e-10);
            }
        }
        assert!(num_indefinite > 0);
    }

    #[test]
    fn test_dwddw_stvk_sensitivity() {
        let eps = 1.0e-5;
        for (p_ini, p_def) in samples() {
            let (dw, ddw, drdp) = dwddw_stvk_sensitivity(&p_ini, &p_def, LAMBDA, MYU, false);
            let (_, dw1, ddw1) = wdwddw_stvk(&p_ini, &p_def, LAMBDA, MYU, false);
            assert_eq!(dw, dw1);
            assert_eq!(ddw, ddw1);
            for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
                let pp = perturb(&p_ini, j_node, j_dim, eps);
                let pm = perturb(&p_ini, j_node, j_dim, -eps);
                let (_, dwp, _) = wdwddw_stvk(&pp, &p_def, LAMBDA, MYU, false);
                let (_, dwm, _) = wdwddw_stvk(&pm, &p_def, LAMBDA, MYU, false);
                for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                    assert_close(num, drdp[i_node][j_node][i_dim + 3 * j_dim]);
                }
            }
        }
    }
}

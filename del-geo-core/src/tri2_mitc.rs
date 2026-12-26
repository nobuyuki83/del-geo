//! MITC3 plate bending element (Reissner-Mindlin plate) on a flat triangle.
//!
//! Each node has three degrees of freedom `[w, rx, ry]`: the displacement in the z-direction and
//! the rotations around the x- and y-axes. The displacement of a material point at the height `z`
//! is `(z * ry, -z * rx, w)`.
//!
//! This is based on `fem_mitc3.cpp` in delfem2, but the transverse shear energy is different.
//! The one in delfem2 is about four times larger than the exact value, and depends on the order of
//! the vertices. The difference is small for a thin plate, where the bending is dominant.
//!
//! # Reference
//! Lee, P.S. & Bathe, K.J. (2004). "Development of MITC isotropic triangular shell finite elements"
//! Computers & Structures 82, 945-962.

/// derivatives of the strain components w.r.t. the degrees of freedom `[i_strain][i_node][i_dof]`
pub(crate) type StrainMatrix<T, const N: usize> = [[[T; 3]; 3]; N];

/// add the energy `0.5 * coeff * strain^T * d * strain` and its derivatives, where `strain = b * u`
#[allow(clippy::type_complexity)]
pub(crate) fn add_quadratic_energy<T, const N: usize>(
    (w, dw, ddw): (&mut T, &mut [[T; 3]; 3], &mut [[[T; 9]; 3]; 3]),
    coeff: T,
    d: &[[T; N]; N],
    b: &StrainMatrix<T, N>,
    u: &[[T; 3]; 3],
) where
    T: num_traits::Float,
{
    let half = T::one() / (T::one() + T::one());
    // `coeff * d * b`
    let mut db = [[[T::zero(); 3]; 3]; N];
    for (i, j, i_node, i_dof) in itertools::iproduct!(0..N, 0..N, 0..3, 0..3) {
        db[i][i_node][i_dof] = db[i][i_node][i_dof] + coeff * d[i][j] * b[j][i_node][i_dof];
    }
    for i in 0..N {
        let (mut strain, mut stress) = (T::zero(), T::zero());
        for (i_node, i_dof) in itertools::iproduct!(0..3, 0..3) {
            strain = strain + b[i][i_node][i_dof] * u[i_node][i_dof];
            stress = stress + db[i][i_node][i_dof] * u[i_node][i_dof];
        }
        *w = *w + half * strain * stress;
        for (i_node, i_dof) in itertools::iproduct!(0..3, 0..3) {
            dw[i_node][i_dof] = dw[i_node][i_dof] + b[i][i_node][i_dof] * stress;
            for (j_node, j_dof) in itertools::iproduct!(0..3, 0..3) {
                let v = &mut ddw[i_node][j_node][i_dof + 3 * j_dof];
                *v = *v + b[i][i_node][i_dof] * db[i][j_node][j_dof];
            }
        }
    }
}

/// elastic energy of the plate bending and its 1st and 2nd derivatives
///
/// * `p` - undeformed xy positions (counter-clockwise)
/// * `u` - `[w, rx, ry]` for each node: z displacement and xy-axis rotation
/// * `thick` - thickness of the plate
/// * `lambda`, `myu` - Lamé parameters. The stress in the thickness direction is not condensed,
///   and the shear correction factor is not applied.
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dof]` - gradient
/// * `ddw[i_node][j_node]` - hessian (column-major 3x3 matrix), which is constant w.r.t. `u`
#[allow(clippy::type_complexity)]
pub fn wdwddw_plate_bending<T>(
    p: &[[T; 2]; 3],
    u: &[[T; 3]; 3],
    thick: T,
    lambda: T,
    myu: T,
) -> (T, [[T; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let one = T::one();
    let two = one + one;
    let three = two + one;
    let four = two + two;
    let half = one / two;
    let area = crate::tri2::area(&p[0], &p[1], &p[2]);
    // covariant basis vectors for the parameters `(r, s)`
    let gr = crate::vec2::sub(&p[1], &p[0]);
    let gs = crate::vec2::sub(&p[2], &p[0]);
    // contravariant metric
    let (g_rr, g_ss, g_rs) = {
        let (dldx, _) = crate::tri2::dldx(&p[0], &p[1], &p[2]);
        let dot = |i: usize, j: usize| dldx[0][i] * dldx[0][j] + dldx[1][i] * dldx[1][j];
        (dot(1, 1), dot(2, 2), dot(1, 2))
    };
    // in-plane displacement at the unit height in the directions of `gr` and `gs`
    let br = [zero, -gr[1], gr[0]];
    let bs = [zero, -gs[1], gs[0]];

    let mut w = zero;
    let mut dw = [[zero; 3]; 3];
    let mut ddw = [[[zero; 9]; 3]; 3];
    {
        // bending energy. The strain is the covariant curvature `(k_rr, k_ss, 2 * k_rs)`
        let d_rs = lambda * g_rr * g_ss + two * myu * g_rs * g_rs;
        let l2m = lambda + two * myu;
        let d = [
            [l2m * g_rr * g_rr, d_rs, l2m * g_rr * g_rs],
            [d_rs, l2m * g_ss * g_ss, l2m * g_ss * g_rs],
            [
                l2m * g_rr * g_rs,
                l2m * g_ss * g_rs,
                lambda * g_rs * g_rs + myu * (g_rr * g_ss + g_rs * g_rs),
            ],
        ];
        let b = [
            [br.map(|v| -v), br, [zero; 3]],
            [bs.map(|v| -v), [zero; 3], bs],
            [std::array::from_fn(|i| -br[i] - bs[i]), bs, br],
        ];
        // second moment of the thickness
        let moment = thick * thick * thick / (three * four);
        add_quadratic_energy((&mut w, &mut dw, &mut ddw), area * moment, &d, &b, u);
    }
    {
        // transverse shear energy. The strain is the covariant components of
        // `(dw/dx + ry, dw/dy - rx)`, which is assumed as `(e_r + c * s, e_s - c * r)`,
        // where `e_r` and `e_s` are the strain at the middle of the edges 01 and 02.
        let d = [[myu * g_rr, myu * g_rs], [myu * g_rs, myu * g_ss]];
        let br = br.map(|v| v * half);
        let bs = bs.map(|v| v * half);
        let b_r = [[-one, br[1], br[2]], [one, br[1], br[2]], [zero; 3]];
        let b_s = [[-one, bs[1], bs[2]], [zero; 3], [one, bs[1], bs[2]]];
        let b_c = [std::array::from_fn(|i| bs[i] - br[i]), bs.map(|v| -v), br];
        for (r, s) in [(half, zero), (half, half), (zero, half)] {
            let b: StrainMatrix<T, 2> = [
                std::array::from_fn(|i| std::array::from_fn(|k| b_r[i][k] + b_c[i][k] * s)),
                std::array::from_fn(|i| std::array::from_fn(|k| b_s[i][k] - b_c[i][k] * r)),
            ];
            add_quadratic_energy((&mut w, &mut dw, &mut ddw), area * thick / three, &d, &b, u);
        }
    }
    (w, dw, ddw)
}

/// lumped mass of the plate for the degrees of freedom `[w, rx, ry]`, common for the three nodes
///
/// * `p` - undeformed xy positions (counter-clockwise)
/// * `thick` - thickness of the plate
/// * `rho` - density
pub fn mass_lumped_plate_bending<T>(p: &[[T; 2]; 3], thick: T, rho: T) -> [T; 3]
where
    T: num_traits::Float,
{
    let three = T::one() + T::one() + T::one();
    let twelve = three * (three + T::one());
    let m0 = crate::tri2::area(&p[0], &p[1], &p[2]) / three * rho * thick;
    let m1 = m0 * thick * thick / twelve;
    [m0, m1, m1]
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use rand::RngExt;
    use rand::SeedableRng;

    pub(crate) fn sample_tri(rng: &mut rand_chacha::ChaChaRng) -> [[f64; 2]; 3] {
        loop {
            let p = std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1f64)));
            if crate::tri2::area(&p[0], &p[1], &p[2]) > 0.1 {
                return p;
            }
        }
    }

    pub(crate) fn assert_close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() < tol * (1.0 + b.abs()), "{a} {b}");
    }

    #[test]
    fn test_derivatives() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-4;
        for _itr in 0..200 {
            let p = sample_tri(&mut rng);
            let u0: [[f64; 3]; 3] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-0.5..0.5)));
            let [thick, lambda, myu]: [f64; 3] =
                std::array::from_fn(|_| rng.random_range(0.01..1.0));
            let eval = |u: &[[f64; 3]; 3]| wdwddw_plate_bending(&p, u, thick, lambda, myu);
            let (w0, dw0, ddw0) = eval(&u0);
            assert!(w0 > 0.);
            for (j_node, j_dof) in itertools::iproduct!(0..3, 0..3) {
                let (mut up, mut um) = (u0, u0);
                up[j_node][j_dof] += eps;
                um[j_node][j_dof] -= eps;
                let (wp, dwp, _) = eval(&up);
                let (wm, dwm, _) = eval(&um);
                assert_close((wp - wm) / (2. * eps), dw0[j_node][j_dof], 1.0e-7);
                for (i_node, i_dof) in itertools::iproduct!(0..3, 0..3) {
                    let num = (dwp[i_node][i_dof] - dwm[i_node][i_dof]) / (2. * eps);
                    let ana = ddw0[i_node][j_node][i_dof + 3 * j_dof];
                    assert_close(num, ana, 1.0e-7);
                    assert_close(ddw0[j_node][i_node][j_dof + 3 * i_dof], ana, 1.0e-12);
                }
            }
        }
    }

    /// compare with the exact energy for the rigid motion, constant shear and constant curvature
    #[test]
    fn test_patch() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let (thick, lambda, myu) = (0.3, 0.7, 1.2);
        for _itr in 0..100 {
            let p = sample_tri(&mut rng);
            let area = crate::tri2::area(&p[0], &p[1], &p[2]);
            let [a, b, c]: [f64; 3] = std::array::from_fn(|_| rng.random_range(-1f64..1f64));
            let eval = |u: &[[f64; 3]; 3]| wdwddw_plate_bending(&p, u, thick, lambda, myu).0;
            // rigid motion
            let w = eval(&p.map(|[x, y]| [a + b * x + c * y, c, -b]));
            assert_close(w, 0., 1.0e-12);
            // constant transverse shear
            let w = eval(&p.map(|[x, y]| [a + b * x + c * y, 0., 0.]));
            assert_close(w, 0.5 * myu * (b * b + c * c) * area * thick, 1.0e-12);
            // constant curvature: `w = 0.5 * a * x^2 + b * x * y + 0.5 * c * y^2` without shear
            let w = eval(&p.map(|[x, y]| {
                [
                    0.5 * a * x * x + b * x * y + 0.5 * c * y * y,
                    b * x + c * y,
                    -a * x - b * y,
                ]
            }));
            let density = 0.5 * lambda * (a + c) * (a + c) + myu * (a * a + 2. * b * b + c * c);
            assert_close(w, density * area * thick.powi(3) / 12., 1.0e-12);
        }
    }

    /// the element is isotropic: the energy does not depend on the order of the vertices
    #[test]
    fn test_isotropy() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let p = sample_tri(&mut rng);
            let u: [[f64; 3]; 3] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-0.5..0.5)));
            let (w0, _, _) = wdwddw_plate_bending(&p, &u, 0.3, 0.7, 1.2);
            let (w1, _, _) =
                wdwddw_plate_bending(&[p[1], p[2], p[0]], &[u[1], u[2], u[0]], 0.3, 0.7, 1.2);
            assert_close(w0, w1, 1.0e-12);
        }
    }

    #[test]
    fn test_mass_lumped() {
        let p = [[0., 0.], [2., 0.], [0., 3.]];
        let m = mass_lumped_plate_bending(&p, 0.1, 5.0);
        assert_close(m[0] * 3., 3. * 0.1 * 5., 1.0e-12);
        assert_close(m[1] * 3., 3. * 5. * 0.1f64.powi(3) / 12., 1.0e-12);
        assert_eq!(m[1], m[2]);
    }

    /// z displacements at the tip of a cantilever plate clamped at `x = 0`
    ///
    /// * `body_force` - force in the z-direction per volume
    /// * `hessian` - hessian of the element energy for the xy positions of a triangle
    pub(crate) fn cantilever_tip_displacements(
        lenx: f64,
        leny: f64,
        thick: f64,
        body_force: f64,
        hessian: impl Fn(&[[f64; 2]; 3]) -> [[[f64; 9]; 3]; 3],
    ) -> Vec<f64> {
        let (nx, ny) = (30usize, 6usize);
        let vtx = |ix: usize, iy: usize| ix * (ny + 1) + iy;
        let ndof = (nx + 1) * (ny + 1) * 3;
        let mut mat = vec![vec![0f64; ndof]; ndof];
        let mut rhs = vec![0f64; ndof];
        for (ix, iy) in itertools::iproduct!(0..nx, 0..ny) {
            let q = [(ix, iy), (ix + 1, iy), (ix + 1, iy + 1), (ix, iy + 1)];
            for tri in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
                let p = tri
                    .map(|(ix, iy)| [lenx * ix as f64 / nx as f64, leny * iy as f64 / ny as f64]);
                let i_vtxs = tri.map(|(ix, iy)| vtx(ix, iy));
                let ddw = hessian(&p);
                let mass = mass_lumped_plate_bending(&p, thick, 1.0);
                for i_node in 0..3 {
                    rhs[i_vtxs[i_node] * 3] += mass[0] * body_force;
                    for (j_node, i, j) in itertools::iproduct!(0..3, 0..3, 0..3) {
                        mat[i_vtxs[i_node] * 3 + i][i_vtxs[j_node] * 3 + j] +=
                            ddw[i_node][j_node][i + 3 * j];
                    }
                }
            }
        }
        // the edge at `x = 0` (the first `ny + 1` vertices) is clamped
        let nfix = (ny + 1) * 3;
        let band = (ny + 3) * 3;
        // Gaussian elimination without pivoting, as the matrix is positive definite and banded
        for k in nfix..ndof {
            let row_k = mat[k].clone();
            for i in k + 1..(k + band).min(ndof) {
                let r = mat[i][k] / row_k[k];
                for j in k..(k + band).min(ndof) {
                    mat[i][j] -= r * row_k[j];
                }
                rhs[i] -= r * rhs[k];
            }
        }
        for k in (nfix..ndof).rev() {
            for j in k + 1..(k + band).min(ndof) {
                rhs[k] -= mat[k][j] * rhs[j];
            }
            rhs[k] /= mat[k][k];
        }
        (0..ny + 1).map(|iy| rhs[vtx(nx, iy) * 3]).collect()
    }

    /// deflection of a cantilever under the gravity is compared with the beam theory
    #[test]
    fn test_cantilever() {
        let (lenx, leny, thick) = (1.0f64, 0.2f64, 0.05f64);
        let (lambda, myu, rho, gravity) = (0.0, 1.0e4, 1.0, -10.0);
        let young = 2. * myu;
        let inertia = thick.powi(3) * leny / 12.;
        let load = thick * leny * rho * gravity;
        let disp = load * lenx.powi(4) / (8. * young * inertia) // bending
            + load * lenx * lenx / (2. * myu * thick * leny); // shear
        for d in cantilever_tip_displacements(lenx, leny, thick, rho * gravity, |p| {
            wdwddw_plate_bending(p, &[[0.; 3]; 3], thick, lambda, myu).2
        }) {
            assert!((d / disp - 1.).abs() < 0.01, "{}", d / disp);
        }
    }
}

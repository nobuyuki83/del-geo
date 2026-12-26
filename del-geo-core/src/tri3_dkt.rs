//! DKT (Discrete Kirchhoff Triangle) bending element for a 3D shell under large deformation.
//!
//! Each node has a position and a director. The transverse shear strain is assumed to be zero,
//! so this is for a thin shell. The element for a flat plate under small deformation is
//! [`crate::tri2_dkt`]. The in-plane deformation is not included (see [`crate::tri3_cst`]).

/// bending energy of a shell under large deformation and its 1st and 2nd derivatives
///
/// Each node has a position `x` and a director `d`, which is a unit vector fixed to the material
/// line normal to the undeformed mid-surface. The DKT element for the small deformation
/// ([`crate::tri2_dkt::wdwddw_plate_bending`]) is evaluated with the nodal rotations measured from the triangle
/// `(rx, ry) = (-d * f1, d * f0)`, where `f0` and `f1` are the columns of the 3x2 deformation gradient
/// of the triangle, i.e., the tangent vectors. The rotations are relative to the undeformed state.
///
/// The energy is invariant under the rigid motion, and is the same as [`crate::tri2_dkt::wdwddw_plate_bending`] in the
/// limit of the small deformation. The rotation can be large, while the strain and the angle
/// between the director and the normal of the triangle should be small.
///
/// * `p_ini`, `d_ini` - undeformed 3D positions and directors. The shell can be curved
/// * `p_def`, `d_def` - deformed 3D positions and directors
/// * `thick` - thickness of the shell
/// * `young` - Young's modulus
/// * `poisson` - Poisson's ratio (plane stress is assumed)
/// * `is_spd_projection` - if `true`, the derivative of the moment arm is ignored in the hessian
///   (i.e., Gauss-Newton approximation) to make it positive semi-definite
///
/// # return
/// `(w, dw, ddw)`: energy, gradient and hessian (column-major 6x6 matrix) w.r.t. `[x, omega]`,
/// where `omega` is the axis-angle vector which rotates the director as `R(omega) * d_def`.
/// The derivatives are evaluated at `omega = 0`.
/// The rotation around the director does not change the energy.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn wdwddw_shell_bending<T>(
    p_ini: &[[T; 3]; 3],
    d_ini: &[[T; 3]; 3],
    p_def: &[[T; 3]; 3],
    d_def: &[[T; 3]; 3],
    thick: T,
    young: T,
    poisson: T,
    is_spd_projection: bool,
) -> (T, [[T; 6]; 3], [[[T; 36]; 3]; 3])
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let half = T::one() / (T::one() + T::one());
    let (basis, p2_ini) = crate::tri3_cst::to_local(p_ini);
    let (dndx, _) = crate::tri3_cst::dndx_area(&p2_ini);
    let f = crate::tri3_cst::deformation_gradient(&dndx, p_def);
    // `[rx, ry]` is `sign * (d * f[i_col])`
    let dof2sign_col = [(-T::one(), 1), (T::one(), 0)];
    let u: [[T; 3]; 3] = std::array::from_fn(|i_node| {
        let [rx, ry] = dof2sign_col.map(|(sign, i_col)| {
            sign * (d_def[i_node].dot(&f[i_col]) - d_ini[i_node].dot(&basis[i_col]))
        });
        [zero, rx, ry]
    });
    let (w, dwdu, ddwddu) =
        crate::tri2_dkt::wdwddw_plate_bending(&p2_ini, &u, thick, young, poisson);
    // derivative of the rotations `du[i_node][i_rot][j_node][j_dof]`
    let mut du = [[[[zero; 6]; 3]; 2]; 3];
    for (i_node, i_rot) in itertools::iproduct!(0..3, 0..2) {
        let (sign, i_col) = dof2sign_col[i_rot];
        let d = &d_def[i_node];
        let dxf = d.cross(&f[i_col]);
        for i_dim in 0..3 {
            for j_node in 0..3 {
                du[i_node][i_rot][j_node][i_dim] = sign * dndx[j_node][i_col] * d[i_dim];
            }
            du[i_node][i_rot][i_node][3 + i_dim] = sign * dxf[i_dim];
        }
    }
    let mut dw = [[zero; 6]; 3];
    let mut ddw = [[[zero; 36]; 3]; 3];
    for (i_node, i_rot) in itertools::iproduct!(0..3, 0..2) {
        let moment = dwdu[i_node][1 + i_rot];
        // `d(moment)`
        let mut dm = [[zero; 6]; 3];
        for (k_node, k_rot, j_node, j_dof) in itertools::iproduct!(0..3, 0..2, 0..3, 0..6) {
            dm[j_node][j_dof] = dm[j_node][j_dof]
                + ddwddu[i_node][k_node][1 + i_rot + 3 * (1 + k_rot)]
                    * du[k_node][k_rot][j_node][j_dof];
        }
        for (j_node, j_dof) in itertools::iproduct!(0..3, 0..6) {
            let du_j = du[i_node][i_rot][j_node][j_dof];
            dw[j_node][j_dof] = dw[j_node][j_dof] + moment * du_j;
            for (k_node, k_dof) in itertools::iproduct!(0..3, 0..6) {
                let v = &mut ddw[j_node][k_node][j_dof + 6 * k_dof];
                *v = *v + du_j * dm[k_node][k_dof];
            }
        }
        if is_spd_projection {
            continue;
        }
        let (sign, i_col) = dof2sign_col[i_rot];
        let (d, f) = (&d_def[i_node], &f[i_col]);
        // `omega * (d x v)` where `v` is the change of the tangent vector
        let skew = crate::mat3_col_major::from_vec3_to_skew_mat(d);
        for (j_node, a, b) in itertools::iproduct!(0..3, 0..3, 0..3) {
            let v = moment * sign * dndx[j_node][i_col] * skew[a + 3 * b];
            let e = &mut ddw[i_node][j_node][3 + a + 6 * b];
            *e = *e + v;
            let e = &mut ddw[j_node][i_node][b + 6 * (3 + a)];
            *e = *e + v;
        }
        // `0.5 * (omega x (omega x d)) * f`
        for (a, b) in itertools::iproduct!(0..3, 0..3) {
            let delta = if a == b { d.dot(f) } else { zero };
            let e = &mut ddw[i_node][i_node][3 + a + 6 * (3 + b)];
            *e = *e + moment * sign * (half * (d[a] * f[b] + f[a] * d[b]) - delta);
        }
    }
    (w, dw, ddw)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tri2_mitc::tests::{assert_close, sample_tri};
    use rand::RngExt;
    use rand::SeedableRng;

    type Node3 = [[f64; 3]; 3];

    /// random undeformed positions, undeformed directors, deformed positions and deformed directors
    fn sample_shell(rng: &mut rand_chacha::ChaChaRng) -> [Node3; 4] {
        use crate::vec3::Vec3;
        let mut noise = |mag: f64| -> Node3 {
            std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-mag..mag)))
        };
        let rot = |r: &[f64; 3], v: Node3| {
            let r = crate::vec3::to_mat3_from_axisangle_vec(r);
            v.map(|v| crate::mat3_col_major::mult_vec(&r, &v))
        };
        let add = |a: Node3, b: Node3| std::array::from_fn(|i| a[i].add(&b[i]));
        let p = [[0., 0., 0.], [1., 0.1, 0.], [0.2, 0.9, 0.]];
        let p = add(p, noise(0.2));
        let n = crate::tri3::normal(&p[0], &p[1], &p[2]).normalize();
        let d_ini = add([n; 3], noise(0.2)).map(|d| d.normalize());
        let d_def = add([n; 3], noise(0.3)).map(|d| d.normalize());
        let p_def = add(p, noise(0.1));
        let r = noise(2.0)[0];
        [p, d_ini, rot(&r, p_def), rot(&r, d_def)]
    }

    #[test]
    fn test_shell_derivatives() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-4;
        for _itr in 0..20 {
            let [p_ini, d_ini, p_def, d_def] = sample_shell(&mut rng);
            let eval = |u: &[[f64; 6]; 3], is_spd: bool| {
                let p = std::array::from_fn(|i| std::array::from_fn(|k| p_def[i][k] + u[i][k]));
                let d = std::array::from_fn(|i| {
                    let omega = [u[i][3], u[i][4], u[i][5]];
                    let r = crate::vec3::to_mat3_from_axisangle_vec(&omega);
                    crate::mat3_col_major::mult_vec(&r, &d_def[i])
                });
                wdwddw_shell_bending(&p_ini, &d_ini, &p, &d, 0.9, 1.2, 0.3, is_spd)
            };
            let zero = [[0f64; 6]; 3];
            let (w0, dw0, ddw0) = eval(&zero, false);
            // The derivatives are defined at `omega = 0`, so only the energy is differentiated
            let w = |i: (usize, usize), hi: f64, j: (usize, usize), hj: f64| {
                let mut u = zero;
                u[i.0][i.1] += hi;
                u[j.0][j.1] += hj;
                eval(&u, false).0
            };
            for i in itertools::iproduct!(0..3, 0..6) {
                let num = (w(i, eps, i, 0.) - w(i, -eps, i, 0.)) / (2. * eps);
                assert_close(num, dw0[i.0][i.1], 1.0e-6);
                for j in itertools::iproduct!(0..3, 0..6) {
                    let num = (w(i, eps, j, eps) - w(i, eps, j, -eps) - w(i, -eps, j, eps)
                        + w(i, -eps, j, -eps))
                        / (4. * eps * eps);
                    let ana = ddw0[i.0][j.0][i.1 + 6 * j.1];
                    assert_close(num, ana, 1.0e-5);
                    assert_close(ddw0[j.0][i.0][j.1 + 6 * i.1], ana, 1.0e-12);
                }
            }
            // positive semi-definite approximation
            let (w1, dw1, ddw1) = eval(&zero, true);
            assert_eq!((w0, dw0), (w1, dw1));
            for _ in 0..10 {
                let x: [[f64; 6]; 3] =
                    std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1.)));
                let xax: f64 = itertools::iproduct!(0..3, 0..3, 0..6, 0..6)
                    .map(|(i, j, k, l)| x[i][k] * ddw1[i][j][k + 6 * l] * x[j][l])
                    .sum();
                assert!(xax > -1.0e-10);
            }
        }
    }

    /// the energy does not change by the rigid motion
    #[test]
    fn test_shell_objectivity() {
        use crate::vec3::Vec3;
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let r = crate::vec3::to_mat3_from_axisangle_vec(&[1.3, -0.7, 2.1]);
        let rot = |v: [f64; 3]| crate::mat3_col_major::mult_vec(&r, &v);
        for _itr in 0..100 {
            let [p_ini, d_ini, p_def, d_def] = sample_shell(&mut rng);
            let eval = |p: &Node3, d: &Node3| {
                wdwddw_shell_bending(&p_ini, &d_ini, p, d, 0.3, 1.2, 0.3, false)
            };
            let w0 = eval(&p_def, &d_def).0;
            let w1 = eval(&p_def.map(|p| rot(p).add(&[1., 2., 3.])), &d_def.map(rot)).0;
            assert_close(w0, w1, 1.0e-12);
            // rigid motion of the undeformed shape
            let (w, dw, _) = eval(&p_ini.map(rot), &d_ini.map(rot));
            assert!(w.abs() < 1.0e-20);
            assert!(dw.as_flattened().iter().all(|v| v.abs() < 1.0e-12));
        }
    }

    /// the hessian at the flat undeformed state is the one of the plate bending
    #[test]
    fn test_shell_small_deformation() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let p = sample_tri(&mut rng);
            let p3 = p.map(|p| [p[0], p[1], 0.]);
            let d = [[0., 0., 1.]; 3];
            let ddw0 = crate::tri2_dkt::wdwddw_plate_bending(&p, &[[0.; 3]; 3], 0.3, 1.2, 0.3).2;
            let ddw1 = wdwddw_shell_bending(&p3, &d, &p3, &d, 0.3, 1.2, 0.3, false).2;
            // `[w, rx, ry]` in `[x, omega]`
            let dof = [2, 3, 4];
            for (i, j, k, l) in itertools::iproduct!(0..3, 0..3, 0..3, 0..3) {
                assert_close(
                    ddw1[i][j][dof[k] + 6 * dof[l]],
                    ddw0[i][j][k + 3 * l],
                    1.0e-10,
                );
            }
        }
    }
}

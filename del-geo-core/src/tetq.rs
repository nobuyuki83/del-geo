//! methods for 10-node tetrahedron (quadratic element with straight edges)
//!
//! The first four nodes are the vertices of the tetrahedron, and
//! the other nodes are at the middle of the edges in [`EDGE2NODE`].
//! The position inside the element is specified by the barycentric coordinates `[l0, l1, l2, l3]`.

/// the node `4 + i_edge` is at the middle of the vertices `EDGE2NODE[i_edge]`.
/// Note that the order is different from [`crate::tet::EDGE2NODE`]
pub const EDGE2NODE: [[usize; 2]; 6] = [[0, 1], [1, 2], [0, 2], [0, 3], [1, 3], [2, 3]];

/// * `bary` - barycentric coordinates
pub fn shapefunc<T>(bary: &[T; 4]) -> [T; 10]
where
    T: num_traits::Float,
{
    let two = T::one() + T::one();
    std::array::from_fn(|i_node| {
        if i_node < 4 {
            bary[i_node] * (two * bary[i_node] - T::one())
        } else {
            let [i, j] = EDGE2NODE[i_node - 4];
            two * two * bary[i] * bary[j]
        }
    })
}

/// gradient of the shape functions
///
/// * `bary` - barycentric coordinates
/// * `dldx[i_vtx][i_dim]` - gradient of the barycentric coordinates computed by [`crate::tet::dndx`]
///
/// # Return
/// `dndx[i_node][i_dim]`
pub fn dndx<T>(bary: &[T; 4], dldx: &[[T; 3]; 4]) -> [[T; 3]; 10]
where
    T: num_traits::Float,
{
    let four = T::from(4).unwrap();
    std::array::from_fn(|i_node| {
        if i_node < 4 {
            dldx[i_node].map(|d| (four * bary[i_node] - T::one()) * d)
        } else {
            let [i, j] = EDGE2NODE[i_node - 4];
            std::array::from_fn(|k| four * (dldx[i][k] * bary[j] + bary[i] * dldx[j][k]))
        }
    })
}

/// Cauchy stress of the linear elastic solid
///
/// This is a port of `stress_LinearSolid_TetP2` in delfem2.
///
/// * `bary` - barycentric coordinates where the stress is evaluated
/// * `vtx2xyz` - undeformed positions of the four vertices
/// * `disp` - displacement of the nodes
/// * `lambda`, `myu` - Lamé parameters
///
/// # Return
/// symmetric matrix, or `None` if the undeformed tetrahedron is degenerate
pub fn stress_solidlinear<T>(
    bary: &[T; 4],
    vtx2xyz: &[[T; 3]; 4],
    disp: &[[T; 3]; 10],
    lambda: T,
    myu: T,
) -> Option<[[T; 3]; 3]>
where
    T: num_traits::Float,
{
    let dndx = dndx(bary, &crate::tet::dndx(vtx2xyz)?);
    // the gradient of the displacement is computed in the same way as the deformation gradient
    let dudx = crate::eqn_solidhyper::deformation_gradient(&dndx, disp);
    Some(crate::eqn_solidlinear::stress(&dudx, lambda, myu))
}

/// potential energy of the linear elastic solid under the gravity
///
/// This is a port of `matRes_LinearSolid_TetP2` in delfem2. The 4-point quadrature is used instead of
/// the 5-point one, but the results are the same because both are exact for the quadratic functions.
///
/// * `vtx2xyz` - undeformed positions of the four vertices
/// * `disp` - displacement of the nodes
/// * `lambda`, `myu` - Lamé parameters
/// * `rho` - mass density
/// * `gravity` - gravitational acceleration
///
/// # Return
/// `(w, dw, ddw)`, or `None` if the undeformed tetrahedron is degenerate
/// * `dw[i_node][i_dim]` - gradient w.r.t. `disp`. This is the negative of `eres` in delfem2
/// * `ddw[i_node][j_node]` - hessian w.r.t. `disp` (column-major 3x3 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_solidlinear<T>(
    vtx2xyz: &[[T; 3]; 4],
    disp: &[[T; 3]; 10],
    lambda: T,
    myu: T,
    rho: T,
    gravity: &[T; 3],
) -> Option<(T, [[T; 3]; 10], [[[T; 9]; 10]; 10])>
where
    T: num_traits::Float,
{
    let zero = T::zero();
    let [p0, p1, p2, p3] = vtx2xyz;
    let dldx = crate::tet::dndx(vtx2xyz)?;
    let weight = crate::tet::volume(p0, p1, p2, p3) / T::from(4).unwrap();
    // barycentric coordinates of the quadrature points
    let sqrt5 = T::from(5).unwrap().sqrt();
    let a = (T::from(5).unwrap() - sqrt5) / T::from(20).unwrap();
    let b = T::one() - T::from(3).unwrap() * a;
    let mut force = [[zero; 3]; 10];
    let mut ddw = [[[zero; 9]; 10]; 10];
    for i_quadrature in 0..4 {
        let mut bary = [a; 4];
        bary[i_quadrature] = b;
        crate::eqn_solidlinear::add_ddw(&mut ddw, &dndx(&bary, &dldx), lambda, myu, weight);
        for (f, n) in force.iter_mut().zip(shapefunc(&bary)) {
            for i_dim in 0..3 {
                f[i_dim] = f[i_dim] + weight * rho * gravity[i_dim] * n;
            }
        }
    }
    let (w, dw) = crate::eqn_solidlinear::wdw_from_ddw(&ddw, &force, disp);
    Some((w, dw, ddw))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eqn_solidhyper::tests::assert_close;

    const VTX2XYZ: [[f64; 3]; 4] = [
        [0.1, -0.2, 0.1],
        [1.3, 0.1, -0.1],
        [0.4, 0.9, 0.2],
        [0.3, 0.2, 1.1],
    ];

    /// barycentric coordinates of the nodes
    fn node2bary() -> [[f64; 4]; 10] {
        std::array::from_fn(|i_node| {
            let [i, j] = if i_node < 4 {
                [i_node; 2]
            } else {
                EDGE2NODE[i_node - 4]
            };
            let mut bary = [0.; 4];
            bary[i] += 0.5;
            bary[j] += 0.5;
            bary
        })
    }

    fn position(bary: &[f64; 4]) -> [f64; 3] {
        std::array::from_fn(|k| (0..4).map(|i| bary[i] * VTX2XYZ[i][k]).sum())
    }

    #[test]
    fn test_shapefunc() {
        for (i_node, bary) in node2bary().iter().enumerate() {
            for (j_node, v) in shapefunc(bary).into_iter().enumerate() {
                assert_close(v, if i_node == j_node { 1. } else { 0. }, 1.0e-12);
            }
        }
        // compare the gradient with the central difference
        let dldx = crate::tet::dndx(&VTX2XYZ).unwrap();
        let bary = [0.1, 0.2, 0.3, 0.4];
        let dndx = dndx(&bary, &dldx);
        let eps = 1.0e-5;
        for k in 0..3 {
            let eval = |eps: f64| shapefunc(&std::array::from_fn(|i| bary[i] + eps * dldx[i][k]));
            let (np, nm) = (eval(eps), eval(-eps));
            for i_node in 0..10 {
                assert_close(
                    (np[i_node] - nm[i_node]) / (2. * eps),
                    dndx[i_node][k],
                    1.0e-8,
                );
            }
        }
    }

    #[test]
    fn test_wdwddw_solidlinear() {
        let [p0, p1, p2, p3] = &VTX2XYZ;
        let p_ini = node2bary().map(|b| position(&b));
        crate::eqn_solidlinear::tests::check_static(
            &p_ini,
            crate::tet::volume(p0, p1, p2, p3),
            |u, lambda, myu, rho, g| wdwddw_solidlinear(&VTX2XYZ, u, lambda, myu, rho, g).unwrap(),
        );
    }

    /// the element can represent the quadratic displacement
    #[test]
    fn test_stress_solidlinear() {
        let (lambda, myu) = (1.3, 0.7);
        let disp = node2bary().map(|b| {
            let [x, y, z] = position(&b);
            [x * y, 0.5 * z * z - x, y * z + 0.3 * x * x]
        });
        let bary = [0.1, 0.2, 0.3, 0.4];
        let [x, y, z] = position(&bary);
        let dudx = [[y, x, 0.], [-1., 0., z], [0.6 * x, z, y]];
        let s0 = stress_solidlinear(&bary, &VTX2XYZ, &disp, lambda, myu).unwrap();
        let s1 = crate::eqn_solidlinear::stress(&dudx, lambda, myu);
        for (i, j) in itertools::iproduct!(0..3, 0..3) {
            assert_close(s0[i][j], s1[i][j], 1.0e-10);
        }
    }
}

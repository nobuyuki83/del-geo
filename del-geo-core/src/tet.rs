//! methods for 3D tetrahedron

pub const EDGE2NODE: [[usize; 2]; 6] = [
    [0, 1], // edge 0
    [0, 2], // edge 1
    [0, 3], // edge 2
    [1, 2], // edge 3
    [1, 3], // edge 4
    [2, 3], // edge 5
];

pub const FACE2IDX: [usize; 5] = [0, 3, 6, 9, 12];
pub const IDX2NODE: [usize; 12] = [1, 2, 3, 2, 0, 3, 0, 1, 3, 0, 2, 1];

pub fn volume<T>(v1: &[T; 3], v2: &[T; 3], v3: &[T; 3], v4: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    let three = T::one() + T::one() + T::one();
    let one_6th = T::one() / (three + three);
    let a0 =
        (v2[0] - v1[0]) * ((v3[1] - v1[1]) * (v4[2] - v1[2]) - (v4[1] - v1[1]) * (v3[2] - v1[2]));
    let a1 =
        -(v2[1] - v1[1]) * ((v3[0] - v1[0]) * (v4[2] - v1[2]) - (v4[0] - v1[0]) * (v3[2] - v1[2]));
    let a2 =
        (v2[2] - v1[2]) * ((v3[0] - v1[0]) * (v4[1] - v1[1]) - (v4[0] - v1[0]) * (v3[1] - v1[1]));
    (a0 + a1 + a2) * one_6th
}

/// Ω(r1,r2,r3): 原点から見た三角形(r1,r2,r3)の有向立体角
pub fn solid_angle<T>(r1: &[T; 3], r2: &[T; 3], r3: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let zero = T::zero();
    let two = T::one() + T::one();
    let n1 = r1.norm();
    let n2 = r2.norm();
    let n3 = r3.norm();

    // 退化（原点と一致）を避ける：用途に応じてResultにしてもOK
    if n1 == zero || n2 == zero || n3 == zero {
        return zero;
    }

    let triple = r1.dot(&crate::vec3::cross(r2, r3)); // det[r1 r2 r3]
    let denom = n1 * n2 * n3 + r1.dot(r2) * n3 + r2.dot(r3) * n1 + r3.dot(r1) * n2;

    two * triple.atan2(denom)
}

pub fn gauss_linking_number_edge_edge<T>(a: &[T; 3], b: &[T; 3], c: &[T; 3], d: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    // Φ = Ω(c-a, d-a, b-a) - Ω(c-b, d-b, a-b)
    use crate::vec3::Vec3;
    let t1 = solid_angle(&c.sub(a), &d.sub(a), &b.sub(a));
    let t2 = solid_angle(&c.sub(b), &d.sub(b), &a.sub(b));
    t1 - t2
}

pub fn barycentric_coord_for_origin<Real>(
    q0: &[Real; 3],
    q1: &[Real; 3],
    q2: &[Real; 3],
    q3: &[Real; 3],
) -> Option<(Real, Real, Real)>
where
    Real: num_traits::Float,
{
    let total = volume(q0, q1, q2, q3);
    let zero = Real::zero();
    let eps = Real::epsilon();
    if total.abs() < eps {
        return None;
    }
    let origin = &[zero; 3];
    let r0 = volume(origin, q1, q2, q3) / total;
    let r1 = volume(q0, origin, q2, q3) / total;
    let r2 = volume(q0, q1, origin, q3) / total;
    Some((r0, r1, r2))
}

#[allow(unused_assignments)]
pub fn nearest_to_origin<Real>(
    q0: &[Real; 3],
    q1: &[Real; 3],
    q2: &[Real; 3],
    q3: &[Real; 3],
) -> ([Real; 3], Real, Real, Real)
where
    Real: num_traits::Float + std::fmt::Debug,
{
    let zero = Real::zero();
    let one = Real::one();
    let mut r0 = zero;
    let mut r1 = zero;
    let mut r2 = zero;
    let mut r3 = zero;

    let mut p_min = *q0;

    // inside tetrahedron
    if let Some((rr0, rr1, rr2)) = barycentric_coord_for_origin(q0, q1, q2, q3) {
        r0 = rr0;
        r1 = rr1;
        r2 = rr2;
        r3 = one - r0 - r1 - r2;
        p_min = crate::vec3::add4(q0, r0, q1, r1, q2, r2, q3, r3);
        if r0 > zero && r1 > zero && r2 > zero && r3 > zero {
            return (p_min, r0, r1, r2);
        }
    }

    // faces
    {
        // face123
        let (p, a1, a2, a3) = crate::tri3::nearest_to_origin3(q1, q2, q3);
        p_min = p;
        r0 = zero;
        r1 = a1;
        r2 = a2;
        r3 = a3;
        if r1 > zero && r2 > zero && r3 > zero {
            return (p_min, r0, r1, r2);
        }
    }
    {
        // face230
        let (p, a2, a3, a0) = crate::tri3::nearest_to_origin3(q2, q3, q0);
        p_min = p;
        r0 = a0;
        r1 = zero;
        r2 = a2;
        r3 = a3;
        if r2 > zero && r3 > zero && r0 > zero {
            return (p_min, r0, r1, r2);
        }
    }
    {
        // face301
        let (p, a3, a0, a1) = crate::tri3::nearest_to_origin3(q3, q0, q1);
        p_min = p;
        r0 = a0;
        r1 = a1;
        r2 = zero;
        r3 = a3;
        if r3 > zero && r0 > zero && r1 > zero {
            return (p_min, r0, r1, r2);
        }
    }
    {
        // face012
        let (p, a0, a1, a2) = crate::tri3::nearest_to_origin3(q0, q1, q2);
        p_min = p;
        r0 = a0;
        r1 = a1;
        r2 = a2;
        r3 = zero;
        if r0 > zero && r1 > zero && r2 > zero {
            return (p_min, r0, r1, r2);
        }
    }

    // edges
    let mut d_min = crate::vec3::norm(q0);

    {
        // edge01
        let (p01, s0, s1) = crate::edge3::nearest_to_origin3(q0, q1);
        let d01 = crate::vec3::norm(&p01);
        if d01 < d_min {
            d_min = d01;
            p_min = p01;
            r0 = s0;
            r1 = s1;
            r2 = zero;
            r3 = zero;
        }
    }
    {
        // edge02
        let (p02, s0, s2) = crate::edge3::nearest_to_origin3(q0, q2);
        let d02 = crate::vec3::norm(&p02);
        if d02 < d_min {
            d_min = d02;
            p_min = p02;
            r0 = s0;
            r1 = zero;
            r2 = s2;
            r3 = zero;
        }
    }
    {
        // edge03
        let (p03, s0, s3) = crate::edge3::nearest_to_origin3(q0, q3);
        let d03 = crate::vec3::norm(&p03);
        if d03 < d_min {
            d_min = d03;
            p_min = p03;
            r0 = s0;
            r1 = zero;
            r2 = zero;
            r3 = s3;
        }
    }
    {
        // edge12
        let (p12, s1, s2) = crate::edge3::nearest_to_origin3(q1, q2);
        let d12 = crate::vec3::norm(&p12);
        if d12 < d_min {
            d_min = d12;
            p_min = p12;
            r0 = zero;
            r1 = s1;
            r2 = s2;
            r3 = zero;
        }
    }
    {
        // edge13
        let (p13, s1, s3) = crate::edge3::nearest_to_origin3(q1, q3);
        let d13 = crate::vec3::norm(&p13);
        if d13 < d_min {
            d_min = d13;
            p_min = p13;
            r0 = zero;
            r1 = s1;
            r2 = zero;
            r3 = s3;
        }
    }
    {
        // edge23
        let (p23, s2, s3) = crate::edge3::nearest_to_origin3(q2, q3);
        let d23 = crate::vec3::norm(&p23);
        if d23 < d_min {
            let _ = d_min;
            p_min = p23;
            r0 = zero;
            r1 = zero;
            r2 = s2;
            r3 = s3;
        }
    }

    (p_min, r0, r1, r2)
}

#[test]
fn test_nearest_to_origin() {
    // regular tet centered at origin — origin is strictly inside
    let q0 = [1.0f64, 1.0, -1.0];
    let q1 = [1.0, -1.0, 1.0];
    let q2 = [-1.0, 1.0, 1.0];
    let q3 = [-1.0, -1.0, -1.0];

    {
        let (p, r0, r1, r2) = nearest_to_origin(&q0, &q1, &q2, &q3);
        let r3 = 1.0 - r0 - r1 - r2;
        assert!(
            r0 > 0.0 && r1 > 0.0 && r2 > 0.0 && r3 > 0.0,
            "bary coords should all be positive inside"
        );
        assert!(
            crate::vec3::norm(&p) < 1.0e-10,
            "nearest point should be origin"
        );
        let recon = crate::vec3::add4(&q0, r0, &q1, r1, &q2, r2, &q3, r3);
        assert!(
            crate::vec3::norm(&crate::vec3::sub(&recon, &p)) < 1.0e-10,
            "reconstruction mismatch"
        );
    }

    // tet shifted far from origin — origin is outside, nearest point is on a face
    {
        let q0 = [3.0f64, 0.0, 0.0];
        let q1 = [4.0, 1.0, 0.0];
        let q2 = [4.0, 0.0, 1.0];
        let q3 = [4.0, 0.0, 0.0];
        let (p, r0, r1, r2) = nearest_to_origin(&q0, &q1, &q2, &q3);
        let r3 = 1.0 - r0 - r1 - r2;
        assert!(
            (r0 + r1 + r2 + r3 - 1.0).abs() < 1.0e-10,
            "bary coords should sum to 1"
        );
        assert!(
            r0 >= -1.0e-10 && r1 >= -1.0e-10 && r2 >= -1.0e-10 && r3 >= -1.0e-10,
            "bary coords non-negative"
        );
        let d = crate::vec3::norm(&p);
        assert!(
            d <= crate::vec3::norm(&q0) + 1.0e-10,
            "nearest point not closer than q0"
        );
        assert!(
            d <= crate::vec3::norm(&q1) + 1.0e-10,
            "nearest point not closer than q1"
        );
        assert!(
            d <= crate::vec3::norm(&q2) + 1.0e-10,
            "nearest point not closer than q2"
        );
        assert!(
            d <= crate::vec3::norm(&q3) + 1.0e-10,
            "nearest point not closer than q3"
        );
        let recon = crate::vec3::add4(&q0, r0, &q1, r1, &q2, r2, &q3, r3);
        assert!(
            crate::vec3::norm(&crate::vec3::sub(&recon, &p)) < 1.0e-10,
            "reconstruction mismatch"
        );
    }
}

/// Returns condition number sigma_max / sigma_min.
/// Returns None if the tetrahedron is degenerate.
pub fn condition_number(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3]) -> Option<f64> {
    use crate::vec3::{dot, sub};
    let e1 = sub(p1, p0);
    let e2 = sub(p2, p0);
    let e3 = sub(p3, p0);

    // G = J^T J
    let g00 = dot(&e1, &e1);
    let g11 = dot(&e2, &e2);
    let g22 = dot(&e3, &e3);
    let g01 = dot(&e1, &e2);
    let g12 = dot(&e2, &e3);
    let g02 = dot(&e1, &e3);

    let eig = crate::mat3_sym::eigen_values_analytic(&[g00, g11, g22, g12, g02, g01])?;

    Some((eig[2] / eig[0]).sqrt())
}

pub fn subdivide<INDEX>(corner: &[INDEX; 4], edge: &[INDEX; 6]) -> [[INDEX; 4]; 8]
where
    INDEX: num_traits::PrimInt,
{
    // edge:
    //   0 : midpoint of (0,1)
    //   1 : midpoint of (0,2)
    //   2 : midpoint of (0,3)
    //   3 : midpoint of (1,2)
    //   4 : midpoint of (1,3)
    //   5 : midpoint of (2,3)

    [
        // 4 corner tetrahedra
        [corner[0], edge[0], edge[1], edge[2]],
        [edge[0], corner[1], edge[3], edge[4]],
        [edge[1], edge[3], corner[2], edge[5]],
        [edge[2], edge[4], edge[5], corner[3]],
        // central octahedron split along diagonal edge[0] - edge[5]
        [edge[0], edge[1], edge[2], edge[5]],
        [edge[0], edge[3], edge[1], edge[5]], // 修正
        [edge[0], edge[4], edge[3], edge[5]], // 修正
        [edge[0], edge[2], edge[4], edge[5]],
    ]
}

/// Tetrahedra of the part of a tetrahedron that is inside an isosurface,
/// following the stencils of the isosurface stuffing
/// (Labelle & Shewchuk, "Isosurface Stuffing: Fast Tetrahedral Meshes with Good Dihedral Angles", 2007).
///
/// * `flag` - the side of each vertex: `0` on the surface, `1` outside, `2` inside
/// * `node` - the indices of the 4 vertices followed by the indices of the cut points on the
///   6 edges in the order of [`EDGE2NODE`] (i.e., `node[4 + i_edge]`). A cut point is
///   referenced only for an edge whose one end is inside (`2`) and the other is outside (`1`).
///   The vertex indices must be global (shared by the adjacent tetrahedra) because the
///   prisms are split by comparing them, so that the split is consistent across the faces.
///
/// Returns the tetrahedra and their number (at most 3). The tetrahedra have the same orientation
/// as the input tetrahedron.
pub fn isosurface_stuffing_clip<INDEX>(
    flag: &[u8; 4],
    node: &[INDEX; 10],
) -> ([[INDEX; 4]; 3], usize)
where
    INDEX: Copy + PartialOrd,
{
    let n = node;
    let mut tet = [[n[0]; 4]; 3];
    if !flag.contains(&2) {
        return (tet, 0);
    }
    let iflg =
        flag[0] as usize + flag[1] as usize * 3 + flag[2] as usize * 9 + flag[3] as usize * 27;
    let one = |t: [usize; 4]| -> ([[INDEX; 4]; 3], usize) {
        let mut tet = [[n[0]; 4]; 3];
        tet[0] = t.map(|i| n[i]);
        (tet, 1)
    };
    match iflg {
        // all the vertices are inside or on the surface
        80 | 2 | 6 | 18 | 54 | 26 | 62 | 74 | 78 | 8 | 20 | 56 | 24 | 60 | 72 => one([0, 1, 2, 3]),
        // one inside, three outside
        41 => one([0, 4, 5, 6]),
        43 => one([1, 7, 4, 8]),
        49 => one([2, 5, 7, 9]),
        67 => one([3, 6, 9, 8]),
        // one inside, one outside, two on the surface
        5 => one([0, 4, 2, 3]),
        11 => one([0, 1, 5, 3]),
        29 => one([0, 1, 2, 6]),
        7 => one([4, 1, 2, 3]),
        15 => one([0, 1, 7, 3]),
        33 => one([0, 1, 2, 8]),
        19 => one([5, 1, 2, 3]),
        21 => one([0, 7, 2, 3]),
        45 => one([0, 1, 2, 9]),
        55 => one([6, 1, 2, 3]),
        57 => one([0, 8, 2, 3]),
        63 => one([0, 1, 9, 3]),
        // one inside, two outside, one on the surface
        14 => one([0, 4, 5, 3]),
        32 => one([0, 4, 2, 6]),
        38 => one([0, 1, 5, 6]),
        16 => one([1, 7, 4, 3]),
        34 => one([1, 2, 4, 8]),
        42 => one([1, 7, 0, 8]),
        22 => one([2, 5, 7, 3]),
        46 => one([1, 2, 5, 9]),
        48 => one([0, 7, 2, 9]),
        58 => one([6, 8, 2, 3]),
        64 => one([1, 9, 6, 3]),
        66 => one([0, 8, 9, 3]),
        // three inside, one outside: a prism split into three
        79 | 77 | 71 | 53 => {
            // k1,k2,k3: inside vertices, k4,k5,k6: cut points on the edges toward k1,k2,k3
            let [k1, k2, k3, k4, k5, k6] = match iflg {
                79 => [1, 2, 3, 4, 5, 6],
                77 => [0, 3, 2, 4, 8, 7],
                71 => [0, 1, 3, 5, 7, 9],
                _ => [0, 2, 1, 6, 9, 8],
            };
            let t: [[usize; 4]; 3] = if n[k1] > n[k2] && n[k1] > n[k3] {
                if n[k2] > n[k3] {
                    [[k1, k5, k4, k6], [k1, k2, k6, k3], [k1, k2, k5, k6]]
                } else {
                    [[k1, k5, k4, k6], [k1, k2, k5, k3], [k1, k5, k6, k3]]
                }
            } else if n[k2] > n[k1] && n[k2] > n[k3] {
                if n[k1] > n[k3] {
                    [[k2, k6, k5, k4], [k1, k2, k6, k3], [k1, k6, k2, k4]]
                } else {
                    [[k2, k6, k5, k4], [k1, k2, k4, k3], [k4, k2, k6, k3]]
                }
            } else if n[k1] > n[k2] {
                [[k3, k5, k4, k6], [k1, k3, k2, k5], [k1, k3, k5, k4]]
            } else {
                [[k3, k5, k4, k6], [k1, k3, k2, k4], [k2, k3, k5, k4]]
            };
            for i in 0..3 {
                tet[i] = t[i].map(|j| n[j]);
            }
            (tet, 3)
        }
        // two inside, two outside: a prism split into three
        44 | 50 | 68 | 52 | 70 | 76 => {
            let [k1, k2, k3, k4, k5, k6] = match iflg {
                44 => [0, 1, 5, 6, 7, 8],
                50 => [0, 2, 6, 4, 9, 7],
                68 => [0, 3, 4, 5, 8, 9],
                52 => [1, 2, 4, 8, 5, 9],
                70 => [1, 3, 7, 4, 9, 6],
                _ => [2, 3, 5, 7, 6, 8],
            };
            let t: [[usize; 4]; 3] = if n[k1] > n[k2] {
                [[k1, k2, k5, k6], [k1, k6, k3, k4], [k1, k3, k6, k5]]
            } else {
                [[k1, k2, k3, k4], [k2, k6, k3, k4], [k2, k3, k6, k5]]
            };
            for i in 0..3 {
                tet[i] = t[i].map(|j| n[j]);
            }
            (tet, 3)
        }
        // two inside, one outside, one on the surface: a pyramid split into two
        75 | 69 | 51 | 73 | 65 | 47 | 61 | 59 | 35 | 25 | 23 | 17 => {
            // k1: on the surface, k2,k3: inside, k4,k5: cut points on the edges toward k2,k3
            let [k1, k2, k3, k4, k5] = match iflg {
                75 => [0, 3, 2, 8, 7],
                69 => [0, 1, 3, 7, 9],
                51 => [0, 2, 1, 9, 8],
                73 => [1, 2, 3, 5, 6],
                65 => [1, 3, 0, 9, 5],
                47 => [1, 0, 2, 6, 9],
                61 => [2, 3, 1, 6, 4],
                59 => [2, 0, 3, 4, 8],
                35 => [2, 1, 0, 8, 6],
                25 => [3, 1, 2, 4, 5],
                23 => [3, 2, 0, 7, 4],
                _ => [3, 0, 1, 5, 7],
            };
            let t: [[usize; 4]; 2] = if n[k2] > n[k3] {
                [[k1, k3, k2, k5], [k1, k5, k2, k4]]
            } else {
                [[k1, k3, k2, k4], [k1, k3, k4, k5]]
            };
            for i in 0..2 {
                tet[i] = t[i].map(|j| n[j]);
            }
            (tet, 2)
        }
        _ => unreachable!("flag pattern {flag:?} not handled"),
    }
}

#[test]
fn test_isosurface_stuffing_clip() {
    use rand::RngExt;
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0u64);
    for iflg in 0..81usize {
        let flag: [u8; 4] = std::array::from_fn(|i| ((iflg / 3usize.pow(i as u32)) % 3) as u8);
        if flag == [0; 4] {
            continue; // degenerated: all the vertices on the surface
        }
        let flag_flip = flag.map(|f| [0, 2, 1][f as usize]);
        for _itr in 0..100 {
            let mut p: [[f64; 3]; 4] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1f64)));
            let vol = volume(&p[0], &p[1], &p[2], &p[3]);
            if vol.abs() < 1.0e-3 {
                continue;
            }
            if vol < 0. {
                p.swap(0, 1);
            }
            let vol = vol.abs();
            let sdf: [f64; 4] = std::array::from_fn(|i| match flag[i] {
                0 => 0.,
                1 => -rng.random_range(0.1f64..1f64),
                _ => rng.random_range(0.1f64..1f64),
            });
            let mut xyz = [[0f64; 3]; 10];
            xyz[..4].copy_from_slice(&p);
            for (i_edge, &[i0, i1]) in EDGE2NODE.iter().enumerate() {
                let r0 = sdf[i1] / (sdf[i1] - sdf[i0]);
                xyz[4 + i_edge] = std::array::from_fn(|k| p[i0][k] * r0 + p[i1][k] * (1. - r0));
            }
            // random global index of the vertices to test all the split patterns
            let mut node: [usize; 10] = std::array::from_fn(|i| i);
            for i in (1..4).rev() {
                node.swap(i, rng.random_range(0..=i));
            }
            let mut idx2xyz = [[0f64; 3]; 10];
            for i in 0..10 {
                idx2xyz[node[i]] = xyz[i];
            }
            let mut sum = 0.;
            for f in [flag, flag_flip] {
                let (tets, ntet) = isosurface_stuffing_clip(&f, &node);
                for t in &tets[..ntet] {
                    let v = volume(
                        &idx2xyz[t[0]],
                        &idx2xyz[t[1]],
                        &idx2xyz[t[2]],
                        &idx2xyz[t[3]],
                    );
                    assert!(v > -1.0e-12, "{f:?} {v}");
                    sum += v;
                }
            }
            assert!((sum - vol).abs() < 1.0e-10, "{flag:?} {sum} {vol}");
        }
    }
}

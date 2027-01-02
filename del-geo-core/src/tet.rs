//! methods for 3D tetrahedron

use crate::expansion::Expansion;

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

/// Badness of the shape of a tetrahedron: the length of the longest edge divided by the radius of the
/// inscribed sphere
///
/// This is `2 * sqrt(6) = 4.899` for a regular tetrahedron, which is the minimum, and larger for a
/// flat or an elongated one. This is infinity if the volume is not positive.
///
/// This is a port of `Criterion_PLJ` in delfem2.
pub fn longest_edge_over_inradius<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], p3: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let vol = volume(p0, p1, p2, p3);
    if vol <= T::zero() {
        return T::infinity();
    }
    let area = crate::tri3::area(p1, p2, p3)
        + crate::tri3::area(p0, p2, p3)
        + crate::tri3::area(p0, p1, p3)
        + crate::tri3::area(p0, p1, p2);
    let node2xyz = [p0, p1, p2, p3];
    let len = EDGE2NODE
        .iter()
        .map(|e| node2xyz[e[0]].sub(node2xyz[e[1]]).norm())
        .fold(T::zero(), T::max);
    area * len / (T::from(3).unwrap() * vol)
}

#[test]
fn test_longest_edge_over_inradius() {
    let p = [
        [1., 1., 1.],
        [-1., 1., -1.],
        [1., -1., -1.],
        [-1., -1., 1f64],
    ];
    let val = longest_edge_over_inradius(&p[0], &p[1], &p[2], &p[3]);
    assert!((val - 2. * 6f64.sqrt()).abs() < 1.0e-10);
    assert!(longest_edge_over_inradius(&p[1], &p[0], &p[2], &p[3]).is_infinite());
    // the radius of the inscribed sphere is `1 / (3 + sqrt(3))`
    let p = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1f64]];
    let val = longest_edge_over_inradius(&p[0], &p[1], &p[2], &p[3]);
    assert!((val - 2f64.sqrt() * (3. + 3f64.sqrt())).abs() < 1.0e-10);
}

/// Exact sign of the volume of a tetrahedron
///
/// Returns `1` if [`volume`] is positive, `-1` if it is negative, and `0` if the four points are
/// exactly on a plane. The sign is not affected by the rounding error.
///
/// The exact arithmetic is used only if the sign is not clear from the error bound in Shewchuk,
/// "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates", 1997.
pub fn orientation<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], p3: &[T; 3]) -> i32
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (a, b, c) = (p1.sub(p0), p2.sub(p0), p3.sub(p0));
    let (bxcy, cxby) = (b[0] * c[1], c[0] * b[1]);
    let (cxay, axcy) = (c[0] * a[1], a[0] * c[1]);
    let (axby, bxay) = (a[0] * b[1], b[0] * a[1]);
    let det = a[2] * (bxcy - cxby) + b[2] * (cxay - axcy) + c[2] * (axby - bxay);
    let permanent = (bxcy.abs() + cxby.abs()) * a[2].abs()
        + (cxay.abs() + axcy.abs()) * b[2].abs()
        + (axby.abs() + bxay.abs()) * c[2].abs();
    if det.abs() > permanent * T::from(4).unwrap() * T::epsilon() {
        return if det > T::zero() { 1 } else { -1 };
    }
    let [a, b, c] = [p1, p2, p3].map(|p| exact_sub(p, p0));
    let ab = exact_det2(&a, &b);
    let bc = exact_det2(&b, &c);
    let ca = exact_det2(&c, &a);
    let det = a[2].mul(&bc).add(&b[2].mul(&ca)).add(&c[2].mul(&ab));
    det.sign()
}

/// Exact side of a point with respect to the circumsphere of a tetrahedron
///
/// Returns `1` if `q` is inside the sphere, `-1` if it is outside, and `0` if it is exactly on the
/// sphere. The volume of the tetrahedron must be positive; the sign is opposite if it is negative.
///
/// The exact arithmetic is used in the same way as [`orientation`].
pub fn insphere<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], p3: &[T; 3], q: &[T; 3]) -> i32
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let [a, b, c, d] = [p0, p1, p2, p3].map(|p| p.sub(q));
    // determinant of the xy coordinates, and the sum of the magnitudes of its terms
    let det2 = |u: &[T; 3], v: &[T; 3]| {
        let (s, t) = (u[0] * v[1], v[0] * u[1]);
        (s - t, s.abs() + t.abs())
    };
    let (ab, bc, cd) = (det2(&a, &b), det2(&b, &c), det2(&c, &d));
    let (da, ac, bd) = (det2(&d, &a), det2(&a, &c), det2(&b, &d));
    let lift = [a, b, c, d].map(|p| p.dot(&p));
    let abc = a[2] * bc.0 - b[2] * ac.0 + c[2] * ab.0;
    let bcd = b[2] * cd.0 - c[2] * bd.0 + d[2] * bc.0;
    let cda = c[2] * da.0 + d[2] * ac.0 + a[2] * cd.0;
    let dab = d[2] * ab.0 + a[2] * bd.0 + b[2] * da.0;
    let det = (lift[2] * dab - lift[3] * abc) + (lift[0] * bcd - lift[1] * cda);
    let [az, bz, cz, dz] = [a, b, c, d].map(|p| p[2].abs());
    let permanent = (cd.1 * bz + bd.1 * cz + bc.1 * dz) * lift[0]
        + (da.1 * cz + ac.1 * dz + cd.1 * az) * lift[1]
        + (ab.1 * dz + bd.1 * az + da.1 * bz) * lift[2]
        + (bc.1 * az + ac.1 * bz + ab.1 * cz) * lift[3];
    if det.abs() > permanent * T::from(10).unwrap() * T::epsilon() {
        return if det > T::zero() { 1 } else { -1 };
    }
    let [a, b, c, d] = [p0, p1, p2, p3].map(|p| exact_sub(p, q));
    let (ab, bc, cd) = (exact_det2(&a, &b), exact_det2(&b, &c), exact_det2(&c, &d));
    let (da, ac, bd) = (exact_det2(&d, &a), exact_det2(&a, &c), exact_det2(&b, &d));
    let abc = a[2].mul(&bc).sub(&b[2].mul(&ac)).add(&c[2].mul(&ab));
    let bcd = b[2].mul(&cd).sub(&c[2].mul(&bd)).add(&d[2].mul(&bc));
    let cda = c[2].mul(&da).add(&d[2].mul(&ac)).add(&a[2].mul(&cd));
    let dab = d[2].mul(&ab).add(&a[2].mul(&bd)).add(&b[2].mul(&da));
    let [la, lb, lc, ld] = [a, b, c, d].map(|[x, y, z]| x.mul(&x).add(&y.mul(&y)).add(&z.mul(&z)));
    let det0 = lc.mul(&dab).sub(&ld.mul(&abc));
    let det1 = la.mul(&bcd).sub(&lb.mul(&cda));
    det0.add(&det1).sign()
}

fn exact_sub<T: num_traits::Float>(p: &[T; 3], q: &[T; 3]) -> [Expansion<T>; 3] {
    std::array::from_fn(|i| Expansion::from_diff(p[i], q[i]))
}

/// determinant of the xy coordinates
fn exact_det2<T: num_traits::Float>(u: &[Expansion<T>; 3], v: &[Expansion<T>; 3]) -> Expansion<T> {
    u[0].mul(&v[1]).sub(&v[0].mul(&u[1]))
}

#[test]
fn test_orientation_insphere() {
    use crate::vec3::Vec3;
    use rand::{RngExt, SeedableRng};
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    for _ in 0..1000 {
        // four points on a sphere
        let center: [f64; 3] = std::array::from_fn(|_| rng.random::<f64>() * 2. - 1.);
        let rad = 0.1 + rng.random::<f64>();
        let mut on_sphere = |scale: f64| {
            let dir: [f64; 3] = std::array::from_fn(|_| rng.random::<f64>() * 2. - 1.);
            center.add(&dir.scale(scale * rad / dir.norm()))
        };
        let mut p: [[f64; 3]; 4] = std::array::from_fn(|_| on_sphere(1.));
        let vol = volume(&p[0], &p[1], &p[2], &p[3]);
        if vol.abs() < 1.0e-4 * rad.powi(3) {
            continue;
        }
        assert_eq!(orientation(&p[0], &p[1], &p[2], &p[3]), vol.signum() as i32);
        if vol < 0. {
            p.swap(0, 1);
        }
        let [p0, p1, p2, p3] = &p;
        assert_eq!(insphere(p0, p1, p2, p3, &on_sphere(0.999)), 1);
        assert_eq!(insphere(p0, p1, p2, p3, &on_sphere(1.001)), -1);
        assert_eq!(insphere(p1, p0, p2, p3, &on_sphere(0.999)), -1);
        assert_eq!(insphere(p0, p1, p2, p3, p0), 0);
    }
    // points on the corners of a cube are on a sphere, and the smallest change is detected
    let tet = [
        [0.1, 0.1, 0.1],
        [0.7, 0.1, 0.1],
        [0.1, 0.7, 0.1],
        [0.1, 0.1, 0.7f64],
    ];
    let [p0, p1, p2, p3] = &tet;
    let (lo, hi) = (0.7f64.next_down(), 0.7f64.next_up());
    assert_eq!(insphere(p0, p1, p2, p3, &[0.7, 0.7, 0.7]), 0);
    assert_eq!(insphere(p0, p1, p2, p3, &[0.7, 0.7, lo]), 1);
    assert_eq!(insphere(p0, p1, p2, p3, &[0.7, 0.7, hi]), -1);
    // points on a plane
    let tri = [[0.1, 0.1, 0.1], [0.7, 0.3, 0.3], [0.3, 0.7, 0.7f64]];
    let [p0, p1, p2] = &tri;
    let side = orientation(p0, p1, p2, &[0.9, 0.7, hi]);
    assert_eq!(orientation(p0, p1, p2, &[0.9, 0.7, 0.7]), 0);
    assert_eq!(orientation(p0, p1, p2, &[0.9, 0.7, lo]), -side);
    assert_eq!(side, 1);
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

/// gradient of the linear shape functions
///
/// # return
/// `dndx[i_node][i_dim]`, or `None` if the tetrahedron is degenerate
pub fn dndx<T>(node2xyz: &[[T; 3]; 4]) -> Option<[[T; 3]; 4]>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let [p0, p1, p2, p3] = node2xyz;
    let basis = crate::mat3_col_major::from_columns(&p1.sub(p0), &p2.sub(p0), &p3.sub(p0));
    let b = crate::mat3_col_major::try_inverse(&basis)?;
    let d1 = [b[0], b[3], b[6]];
    let d2 = [b[1], b[4], b[7]];
    let d3 = [b[2], b[5], b[8]];
    let d0 = crate::vec3::add_three(&d1, &d2, &d3).scale(-T::one());
    Some([d0, d1, d2, d3])
}

/// deformation gradient (column-major 3x3 matrix)
///
/// * `dndx` - gradient of the shape functions of the undeformed shape computed by [`dndx`].
///   This is also the derivative of the deformation gradient,
///   i.e., `dF[i][j] / dp_def[i_node][i] = dndx[i_node][j]`
/// * `p_def` - deformed vertex positions
pub fn deformation_gradient<T>(dndx: &[[T; 3]; 4], p_def: &[[T; 3]; 4]) -> [T; 9]
where
    T: num_traits::Float,
{
    let mut f = [T::zero(); 9];
    for i_node in 0..4 {
        crate::mat3_col_major::add_in_place_scaled_outer_product(
            &mut f,
            T::one(),
            &p_def[i_node],
            &dndx[i_node],
        );
    }
    f
}

/// Singular value decomposition `F = U * S * V^T` where `U` and `V` are rotation matrices.
/// If `det(F) < 0`, the singular value with the smallest magnitude is negative.
///
/// Returns `None` if the rank of `F` is less than two.
#[allow(clippy::type_complexity)]
fn svd_with_rotations<T>(f: &[T; 9]) -> Option<([T; 9], [T; 3], [T; 9])>
where
    T: num_traits::Float + num_traits::FloatConst,
{
    use crate::vec3::Vec3;
    let mode = crate::mat3_sym::EigenDecompositionModes::JacobiNumIter(30);
    let (u, mut s, v) = crate::mat3_col_major::svd(f, mode)?;
    let mut k = 0; // index of the smallest singular value
    for i in 1..3 {
        if s[i] < s[k] {
            k = i;
        }
    }
    let (i, j) = ((k + 1) % 3, (k + 2) % 3);
    if s[i].min(s[j]) <= T::epsilon().sqrt() * s[i].max(s[j]) {
        return None;
    }
    // Set the `k`-th singular vectors from the others, as they may be flipped or undefined
    let (u0, u1, u2) = crate::mat3_col_major::to_columns(&u);
    let (v0, v1, v2) = crate::mat3_col_major::to_columns(&v);
    let (mut u, mut v) = ([u0, u1, u2], [v0, v1, v2]);
    u[k] = u[i].cross(&u[j]);
    v[k] = v[i].cross(&v[j]);
    s[k] = u[k].dot(&crate::mat3_col_major::mult_vec(f, &v[k]));
    let u = crate::mat3_col_major::from_columns(&u[0], &u[1], &u[2]);
    let v = crate::mat3_col_major::from_columns(&v[0], &v[1], &v[2]);
    Some((u, s, v))
}

/// 1st Piola-Kirchhoff stress and its derivative
/// for an isotropic energy density given by the principal stretches
///
/// * `f` - deformation gradient (column-major 3x3 matrix)
/// * `energy` - see [`wdwddw_invertible_fem`]
///
/// # return
/// `(w, p, dpdf)`, or `None` if the rank of `f` is less than two
/// * `w` - energy density
/// * `p` - 1st Piola-Kirchhoff stress `dw/df` (column-major 3x3 matrix)
/// * `dpdf[i + 3 * j][k + 3 * l]` - derivative of `p[i + 3 * j]` w.r.t. `f[k + 3 * l]`
#[allow(clippy::type_complexity)]
pub fn piola_kirchhoff_1st_from_principal_stretches<T, E>(
    f: &[T; 9],
    energy: E,
) -> Option<(T, [T; 9], [[T; 9]; 9])>
where
    T: num_traits::Float + num_traits::FloatConst,
    E: Fn(&[T; 3]) -> (T, [T; 3], [[T; 3]; 3]),
{
    use crate::mat3_col_major::Mat3ColMajor;
    let zero = T::zero();
    let half = T::one() / (T::one() + T::one());
    let (u, s, v) = svd_with_rotations(f)?;
    let vt = v.transpose();
    let (w, dw, ddw) = energy(&s);
    let p = u
        .mult_mat_col_major(&crate::mat3_col_major::from_diagonal(&dw))
        .mult_mat_col_major(&vt);
    // For `dG = U^T * dF * V`, the off-diagonal part of `dQ = U^T * dP * V` is
    // `dQ[i][j] = a[i][j] * dG[i][j] + b[i][j] * dG[j][i]`
    let mut a = [[zero; 3]; 3];
    let mut b = [[zero; 3]; 3];
    let thres = T::epsilon().sqrt() * s.iter().fold(zero, |m, v| m.max(v.abs()));
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let ddw_ave = (ddw[i][i] + ddw[j][j]) * half;
        // stiffness for the symmetric and the anti-symmetric parts of `dG`.
        // The limits are used where the denominators vanish.
        let sym = if (s[i] - s[j]).abs() > thres {
            (dw[i] - dw[j]) / (s[i] - s[j])
        } else {
            ddw_ave - ddw[i][j]
        };
        let asym = if (s[i] + s[j]).abs() > thres {
            (dw[i] + dw[j]) / (s[i] + s[j])
        } else {
            ddw_ave + ddw[i][j]
        };
        a[i][j] = (sym + asym) * half;
        b[i][j] = (sym - asym) * half;
        a[j][i] = a[i][j];
        b[j][i] = b[i][j];
    }
    let mut dpdf = [[zero; 9]; 9];
    for (k, l) in itertools::iproduct!(0..3, 0..3) {
        let dg = |i: usize, j: usize| u[k + 3 * i] * v[l + 3 * j];
        let mut dq = [zero; 9];
        for (i, j) in itertools::iproduct!(0..3, 0..3) {
            dq[i + 3 * j] = if i == j {
                ddw[i][0] * dg(0, 0) + ddw[i][1] * dg(1, 1) + ddw[i][2] * dg(2, 2)
            } else {
                a[i][j] * dg(i, j) + b[i][j] * dg(j, i)
            };
        }
        let dp = u.mult_mat_col_major(&dq).mult_mat_col_major(&vt);
        for ij in 0..9 {
            dpdf[ij][k + 3 * l] = dp[ij];
        }
    }
    Some((w, p, dpdf))
}

/// energy density of the invertible FEM and its 1st and 2nd derivatives
///
/// This is a port of `WdWddW_InvertibleFEM` in delfem2.
/// Note that the energy is **not** multiplied by the volume of the tetrahedron.
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions, which can be flat or inverted
/// * `energy` - isotropic energy density. This takes the three principal stretches `s` and
///   returns `(w, dw/ds, ddw/dsds)`. This needs to be symmetric for the permutation of `s`.
///   The stretch with the smallest magnitude is negative if the tetrahedron is inverted.
///
/// # return
/// `(w, dw, ddw)`, or `None` if the undeformed shape is degenerate or
/// the deformed shape collapses into a line or a point
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 3x3 matrix).
///   This is not projected to be positive semi-definite.
#[allow(clippy::type_complexity)]
pub fn wdwddw_invertible_fem<T, E>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    energy: E,
) -> Option<(T, [[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float + num_traits::FloatConst,
    E: Fn(&[T; 3]) -> (T, [T; 3], [[T; 3]; 3]),
{
    let zero = T::zero();
    let dndx = dndx(p_ini)?;
    let f = deformation_gradient(&dndx, p_def);
    let (w, p, dpdf) = piola_kirchhoff_1st_from_principal_stretches(&f, energy)?;
    let dw = dndx.map(|d| crate::mat3_col_major::mult_vec(&p, &d));
    let mut ddw = [[[zero; 9]; 4]; 4];
    for (i_node, j_node) in itertools::iproduct!(0..4, 0..4) {
        for (i, j, k, l) in itertools::iproduct!(0..3, 0..3, 0..3, 0..3) {
            ddw[i_node][j_node][i + 3 * j] = ddw[i_node][j_node][i + 3 * j]
                + dpdf[i + 3 * k][j + 3 * l] * dndx[i_node][k] * dndx[j_node][l];
        }
    }
    Some((w, dw, ddw))
}

#[cfg(test)]
mod tests_invertible_fem {
    use super::*;
    use crate::mat3_col_major::Mat3ColMajor;
    use rand::SeedableRng;

    type Tet = [[f64; 3]; 4];

    /// `0.5 * sum_i (s_i - 1)^2 + 0.5 * c * (s_0 * s_1 * s_2 - 1)^2`
    fn energy(s: &[f64; 3], c: f64) -> (f64, [f64; 3], [[f64; 3]; 3]) {
        let vol = s[0] * s[1] * s[2] - 1.;
        let dvol = [s[1] * s[2], s[2] * s[0], s[0] * s[1]];
        let w = s.iter().map(|v| 0.5 * (v - 1.).powi(2)).sum::<f64>() + 0.5 * c * vol * vol;
        let dw = std::array::from_fn(|i| s[i] - 1. + c * vol * dvol[i]);
        let ddw = std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                if i == j {
                    1. + c * dvol[i] * dvol[i]
                } else {
                    c * (dvol[i] * dvol[j] + vol * s[3 - i - j])
                }
            })
        });
        (w, dw, ddw)
    }

    fn assert_close(num: f64, ana: f64) {
        assert!(
            (num - ana).abs() < 1.0e-4 * (1.0 + ana.abs()),
            "{num} {ana}"
        );
    }

    fn sample_tet(rng: &mut rand_chacha::ChaChaRng) -> Tet {
        std::array::from_fn(|_| crate::vec3::sample_unit_cube(rng))
    }

    fn sample_tet_ini(rng: &mut rand_chacha::ChaChaRng) -> Tet {
        loop {
            let p = sample_tet(rng);
            if volume(&p[0], &p[1], &p[2], &p[3]) > 0.02 {
                return p;
            }
        }
    }

    /// The energy is not smooth where the sum of two singular values is zero
    fn is_smooth(f: &[f64; 9]) -> bool {
        let (_, s, _) = svd_with_rotations(f).unwrap();
        [(0, 1), (1, 2), (2, 0)]
            .iter()
            .all(|&(i, j)| s[i] + s[j] > 0.2)
    }

    /// compare the derivatives with the central difference
    fn check_wdwddw(p_ini: &Tet, p_def: &Tet, c: f64) {
        let eps = 1.0e-5;
        let eval = |p: &Tet| wdwddw_invertible_fem(p_ini, p, |s| energy(s, c)).unwrap();
        let (_, dw, ddw) = eval(p_def);
        for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
            let (mut pp, mut pm) = (*p_def, *p_def);
            pp[j_node][j_dim] += eps;
            pm[j_node][j_dim] -= eps;
            let (wp, dwp, _) = eval(&pp);
            let (wm, dwm, _) = eval(&pm);
            assert_close((wp - wm) / (2. * eps), dw[j_node][j_dim]);
            for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                let ana = ddw[i_node][j_node][i_dim + 3 * j_dim];
                assert_close(num, ana);
                assert_close(ddw[j_node][i_node][j_dim + 3 * i_dim], ana);
            }
        }
    }

    #[test]
    fn test_deformation_gradient() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let p_ini = sample_tet_ini(&mut rng);
            let p_def = sample_tet(&mut rng);
            let f = deformation_gradient(&dndx(&p_ini).unwrap(), &p_def);
            for i in 1..4 {
                let e_ini = crate::vec3::sub(&p_ini[i], &p_ini[0]);
                let e_def = crate::vec3::sub(&p_def[i], &p_def[0]);
                let diff = crate::vec3::sub(&f.mult_vec(&e_ini), &e_def);
                assert!(crate::vec3::norm(&diff) < 1.0e-10);
            }
        }
    }

    #[test]
    fn test_svd_with_rotations() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        for _itr in 0..100 {
            let p_ini = sample_tet_ini(&mut rng);
            let f = deformation_gradient(&dndx(&p_ini).unwrap(), &sample_tet(&mut rng));
            let (u, s, v) = svd_with_rotations(&f).unwrap();
            assert!((u.determinant() - 1.).abs() < 1.0e-8);
            assert!((v.determinant() - 1.).abs() < 1.0e-8);
            let usvt = u
                .mult_mat_col_major(&crate::mat3_col_major::from_diagonal(&s))
                .mult_mat_col_major(&v.transpose());
            assert!(usvt.sub(&f).norm() < 1.0e-8 * (1. + f.norm()));
        }
    }

    #[test]
    fn test_piola_kirchhoff_1st() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let eps = 1.0e-5;
        let mut num_checked = 0;
        for _itr in 0..200 {
            let p_ini = sample_tet_ini(&mut rng);
            let f = deformation_gradient(&dndx(&p_ini).unwrap(), &sample_tet(&mut rng));
            if !is_smooth(&f) {
                continue;
            }
            num_checked += 1;
            let eval = |f: &[f64; 9]| {
                piola_kirchhoff_1st_from_principal_stretches(f, |s| energy(s, 0.)).unwrap()
            };
            let (_, p, dpdf) = eval(&f);
            for kl in 0..9 {
                let (mut fp, mut fm) = (f, f);
                fp[kl] += eps;
                fm[kl] -= eps;
                let (wp, pp, _) = eval(&fp);
                let (wm, pm, _) = eval(&fm);
                assert_close((wp - wm) / (2. * eps), p[kl]);
                for ij in 0..9 {
                    assert_close((pp[ij] - pm[ij]) / (2. * eps), dpdf[ij][kl]);
                    assert_close(dpdf[kl][ij], dpdf[ij][kl]);
                }
            }
        }
        assert!(num_checked > 50, "{num_checked}");
    }

    #[test]
    fn test_wdwddw_invertible_fem() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let (mut num_regular, mut num_inverted) = (0, 0);
        for _itr in 0..400 {
            let p_ini = sample_tet_ini(&mut rng);
            let p_def = sample_tet(&mut rng);
            let f = deformation_gradient(&dndx(&p_ini).unwrap(), &p_def);
            if !is_smooth(&f) || f.norm() > 5. {
                continue;
            }
            if f.determinant() > 0. {
                num_regular += 1;
            } else {
                num_inverted += 1;
            }
            check_wdwddw(&p_ini, &p_def, 0.);
            check_wdwddw(&p_ini, &p_def, 0.3);
        }
        assert!(
            num_regular > 20 && num_inverted > 20,
            "{num_regular} {num_inverted}"
        );
    }

    /// singular values are identical for the rigid motion, and one of them is zero for a flat shape
    #[test]
    fn test_wdwddw_invertible_fem_rigid_and_flat() {
        let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
        let rot = crate::vec3_axisangle::to_mat3(&[0.3, -0.7, 0.5]);
        for _itr in 0..20 {
            let p_ini = sample_tet_ini(&mut rng);
            for p_def in [p_ini, p_ini.map(|p| rot.mult_vec(&p))] {
                let (w, dw, _) = wdwddw_invertible_fem(&p_ini, &p_def, |s| energy(s, 0.3)).unwrap();
                assert!(w.abs() < 1.0e-14);
                assert!(dw.as_flattened().iter().all(|v| v.abs() < 1.0e-6));
                check_wdwddw(&p_ini, &p_def, 0.3);
            }
            // exactly flat
            let p_flat = p_ini.map(|p| [p[0], p[1], 0.]);
            check_wdwddw(&p_ini, &p_flat, 0.3);
        }
        // collapsed into a point
        let p_ini = sample_tet_ini(&mut rng);
        assert!(wdwddw_invertible_fem(&p_ini, &[[0.; 3]; 4], |s| energy(s, 0.)).is_none());
    }
}

// -------------------------------------------
// linear elastic solid

/// stiffness matrix of the linear solid and the volume
#[allow(clippy::type_complexity)]
fn ddw_volume_solidlinear<T>(
    p_ini: &[[T; 3]; 4],
    lambda: T,
    myu: T,
) -> Option<([[[T; 9]; 4]; 4], T)>
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = p_ini;
    let vol = volume(p0, p1, p2, p3);
    let mut ddw = [[[T::zero(); 9]; 4]; 4];
    crate::eqn_solidlinear::add_ddw(&mut ddw, &dndx(p_ini)?, lambda, myu, vol);
    Some((ddw, vol))
}

/// potential energy of the linear elastic solid under the gravity
///
/// This is a port of `EMat_SolidLinear_Static_Tet` in delfem2, where the gravity is added by the
/// caller (`MergeLinSys_SolidLinear_Static_MeshTet3D`).
///
/// * `p_ini` - undeformed vertex positions
/// * `disp` - displacement of the vertices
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
    p_ini: &[[T; 3]; 4],
    disp: &[[T; 3]; 4],
    lambda: T,
    myu: T,
    rho: T,
    gravity: &[T; 3],
) -> Option<(T, [[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    let (ddw, vol) = ddw_volume_solidlinear(p_ini, lambda, myu)?;
    let force = [gravity.map(|g| g * vol * rho / T::from(4).unwrap()); 4];
    let (w, dw) = crate::eqn_solidlinear::wdw_from_ddw(&ddw, &force, disp);
    Some((w, dw, ddw))
}

/// Newmark-beta time integration of the linear elastic solid under the gravity
///
/// This is a port of `EMat_SolidLinear_NewmarkBeta_MeshTet3D` in delfem2.
/// See [`crate::tri2::solidlinear_newmark_beta`] for the arguments and how to use the result.
///
/// # Return
/// `(res, emat)`, or `None` if the undeformed tetrahedron is degenerate
/// * `res[i_node][i_dim]` - residual force (external force - internal force - inertial force)
/// * `emat[i_node][j_node]` - coefficient matrix (column-major 3x3 matrix)
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn solidlinear_newmark_beta<T>(
    p_ini: &[[T; 3]; 4],
    disp: &[[T; 3]; 4],
    velo: &[[T; 3]; 4],
    acc: &[[T; 3]; 4],
    lambda: T,
    myu: T,
    rho: T,
    gravity: &[T; 3],
    dt: T,
    beta: T,
    is_initial: bool,
) -> Option<([[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    use crate::eqn_solidlinear as eqn;
    let (stiff, vol) = ddw_volume_solidlinear(p_ini, lambda, myu)?;
    let mass = eqn::consistent_mass_simplex(vol * rho);
    let force = [gravity.map(|g| g * vol * rho / T::from(4).unwrap()); 4];
    Some(eqn::newmark_beta(
        &stiff, &mass, &force, disp, velo, acc, dt, beta, is_initial,
    ))
}

/// residual and coefficient matrix of the backward Euler method with the lumped mass
///
/// * `stiff` - stiffness matrix
/// * `internal_force` - elastic force when the velocity does not change in the time step
#[allow(clippy::type_complexity)]
fn backward_euler<T>(
    stiff: [[[T; 9]; 4]; 4],
    internal_force: &[[T; 3]; 4],
    vol: T,
    rho: T,
    gravity: &[T; 3],
    dt: T,
) -> ([[T; 3]; 4], [[[T; 9]; 4]; 4])
where
    T: num_traits::Float,
{
    let node_mass = vol * rho / T::from(4).unwrap();
    let res = internal_force
        .map(|f| std::array::from_fn(|i_dim| (node_mass * gravity[i_dim] - f[i_dim]) / dt));
    let mut emat = stiff;
    for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
        let v = &mut emat[i_node][i_node][i_dim * 4];
        *v = *v + node_mass / (dt * dt);
    }
    (res, emat)
}

/// backward Euler time integration of the linear elastic solid under the gravity
///
/// This is a port of the element-wise part of `MergeLinSys_SolidLinear_BEuler_MeshTet3D` in delfem2.
/// The mass matrix is lumped.
///
/// Solve `emat * dv = res` for the increment of the velocity `dv`, then update
/// `velo += dv` and `disp += dt * velo`.
///
/// * `p_ini` - undeformed vertex positions
/// * `disp`, `velo` - displacement and velocity of the vertices at the previous time step
/// * `lambda`, `myu` - Lamé parameters
/// * `rho` - mass density
/// * `gravity` - gravitational acceleration
/// * `dt` - time step
///
/// # Return
/// `(res, emat)`, or `None` if the undeformed tetrahedron is degenerate
/// * `res[i_node][i_dim]` - `(f - K * (disp + dt * velo)) / dt` where `f` is the gravity force
/// * `emat[i_node][j_node]` - `M / dt^2 + K` (column-major 3x3 matrix)
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn solidlinear_backward_euler<T>(
    p_ini: &[[T; 3]; 4],
    disp: &[[T; 3]; 4],
    velo: &[[T; 3]; 4],
    lambda: T,
    myu: T,
    rho: T,
    gravity: &[T; 3],
    dt: T,
) -> Option<([[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    let (stiff, vol) = ddw_volume_solidlinear(p_ini, lambda, myu)?;
    let disp = std::array::from_fn(|i| std::array::from_fn(|k| disp[i][k] + dt * velo[i][k]));
    let internal_force = crate::eqn_solidlinear::mult_vec(&stiff, &disp);
    Some(backward_euler(
        stiff,
        &internal_force,
        vol,
        rho,
        gravity,
        dt,
    ))
}

/// backward Euler time integration of the linear elastic solid with the stiffness warping
/// under the gravity
///
/// This is a port of the element-wise part of `MergeLinSys_SolidStiffwarp_BEuler_MeshTet3D` in delfem2.
/// The internal force of the `i`-th vertex is computed in the frame rotated by `node2rot[i]`, i.e.,
/// `sum_j R_i * K_ij * (R_i^T * x_j - X_j)` where `X` and `x` are undeformed and deformed positions.
///
/// See [`solidlinear_backward_euler`] for the other arguments and how to use the result.
///
/// * `node2rot` - rotation of the vertices (column-major 3x3 matrix, while it is row-major in delfem2)
///
/// # Return
/// `(res, emat)`, or `None` if the undeformed tetrahedron is degenerate
/// * `res[i_node][i_dim]` - `(external force - internal force) / dt`
/// * `emat[i_node][j_node]` - `M / dt^2 + R_i * K_ij * R_i^T` (column-major 3x3 matrix).
///   This is not symmetric if the rotations of the vertices are different.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn solidstiffwarp_backward_euler<T>(
    p_ini: &[[T; 3]; 4],
    disp: &[[T; 3]; 4],
    velo: &[[T; 3]; 4],
    node2rot: &[[T; 9]; 4],
    lambda: T,
    myu: T,
    rho: T,
    gravity: &[T; 3],
    dt: T,
) -> Option<([[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{mult_mat_col_major, mult_vec, transpose};
    let (mut stiff, vol) = ddw_volume_solidlinear(p_ini, lambda, myu)?;
    let mut internal_force = [[T::zero(); 3]; 4];
    for (i_node, j_node) in itertools::iproduct!(0..4, 0..4) {
        let rot = &node2rot[i_node];
        let k = mult_mat_col_major(
            &mult_mat_col_major(rot, &stiff[i_node][j_node]),
            &transpose(rot),
        );
        let p_rot = mult_vec(rot, &p_ini[j_node]);
        let u: [T; 3] = std::array::from_fn(|i| {
            p_ini[j_node][i] + disp[j_node][i] + dt * velo[j_node][i] - p_rot[i]
        });
        crate::vec3::add_in_place(&mut internal_force[i_node], &mult_vec(&k, &u));
        stiff[i_node][j_node] = k;
    }
    Some(backward_euler(
        stiff,
        &internal_force,
        vol,
        rho,
        gravity,
        dt,
    ))
}

#[cfg(test)]
mod tests_solidlinear {
    use super::*;
    use crate::eqn_solidlinear::tests::{check_newmark_beta, check_static};

    const P_INI: [[f64; 3]; 4] = [
        [0.1, -0.2, 0.1],
        [1.3, 0.1, -0.1],
        [0.4, 0.9, 0.2],
        [0.3, 0.2, 1.1],
    ];

    #[test]
    fn test_wdwddw_solidlinear() {
        let vol = volume(&P_INI[0], &P_INI[1], &P_INI[2], &P_INI[3]);
        check_static(&P_INI, vol, |u, lambda, myu, rho, g| {
            wdwddw_solidlinear(&P_INI, u, lambda, myu, rho, g).unwrap()
        });
        let p_flat = P_INI.map(|p| [p[0], p[1], 0.]);
        assert!(wdwddw_solidlinear(&p_flat, &P_INI, 1.3, 0.7, 1., &[0.; 3]).is_none());
    }

    #[test]
    fn test_solidlinear_newmark_beta() {
        let vol = volume(&P_INI[0], &P_INI[1], &P_INI[2], &P_INI[3]);
        check_newmark_beta(
            vol,
            |u, rho, g| wdwddw_solidlinear(&P_INI, u, 1.3, 0.7, rho, g).unwrap().1,
            |u, v, a, rho, g, dt, beta, is_initial| {
                solidlinear_newmark_beta(&P_INI, u, v, a, 1.3, 0.7, rho, g, dt, beta, is_initial)
                    .unwrap()
            },
        );
    }

    #[test]
    fn test_backward_euler() {
        use crate::eqn_solidhyper::tests::{assert_close, perturb_nodes};
        use crate::vec3_axisangle::to_mat3;
        let (lambda, myu, rho, dt, g) = (1.3, 0.7, 1.9, 0.3, [0.3, -0.5, 0.8]);
        let vol = volume(&P_INI[0], &P_INI[1], &P_INI[2], &P_INI[3]);
        let zero = [[0.; 3]; 4];
        let identity = to_mat3(&[0.; 3]);
        let linear = |u: &[[f64; 3]; 4], v: &[[f64; 3]; 4]| {
            solidlinear_backward_euler(&P_INI, u, v, lambda, myu, rho, &g, dt).unwrap()
        };
        let warp = |u: &[[f64; 3]; 4], v: &[[f64; 3]; 4], r: &[[f64; 9]; 4]| {
            solidstiffwarp_backward_euler(&P_INI, u, v, r, lambda, myu, rho, &g, dt).unwrap()
        };
        for seed in 0..5 {
            let disp = perturb_nodes(&zero, 0.5, 3 * seed);
            let velo = perturb_nodes(&zero, 0.5, 3 * seed + 1);
            let dv = perturb_nodes(&zero, 0.5, 3 * seed + 2);
            let velo1 = std::array::from_fn(|i| crate::vec3::add(&velo[i], &dv[i]));
            let rots = perturb_nodes(&zero, 1.0, 100 + seed).map(|a| to_mat3(&a));
            // `emat * dv` is the change of the elastic and the inertial forces
            for ((res0, emat), (res1, _)) in [
                (linear(&disp, &velo), linear(&disp, &velo1)),
                (warp(&disp, &velo, &rots), warp(&disp, &velo1, &rots)),
            ] {
                let a = crate::eqn_solidlinear::mult_vec(&emat, &dv);
                for (i, k) in itertools::iproduct!(0..4, 0..3) {
                    let inertia = 0.25 * rho * vol * dv[i][k] / (dt * dt);
                    assert_close(res0[i][k] - res1[i][k] + inertia, a[i][k], 1.0e-10);
                }
            }
            // no warping without rotation
            let (res0, emat0) = linear(&disp, &velo);
            let (res1, emat1) = warp(&disp, &velo, &[identity; 4]);
            for (a, b) in res0.as_flattened().iter().zip(res1.as_flattened()) {
                assert_close(*a, *b, 1.0e-10);
            }
            let (emat0, emat1) = (emat0.as_flattened(), emat1.as_flattened());
            for (a, b) in emat0.as_flattened().iter().zip(emat1.as_flattened()) {
                assert_close(*a, *b, 1.0e-10);
            }
            // no elastic force for the finite rigid motion
            let rot = rots[0];
            let disp = P_INI.map(|p| {
                let q = crate::mat3_col_major::mult_vec(&rot, &p);
                crate::vec3::add(&crate::vec3::sub(&q, &p), &[0.1, 0.2, 0.3])
            });
            let (res, _) = warp(&disp, &zero, &[rot; 4]);
            for (i, k) in itertools::iproduct!(0..4, 0..3) {
                assert_close(res[i][k], 0.25 * rho * vol * g[k] / dt, 1.0e-10);
            }
        }
    }
}

// -------------------------------------------
// Poisson and diffusion equations

/// energy of the Poisson equation `-alpha * laplacian(value) = source`
///
/// This is a port of `EMat_Poisson_Tet3D` in delfem2.
///
/// * `node2xyz` - vertex positions
/// * `value` - values at the vertices
/// * `alpha` - diffusion coefficient
/// * `source` - source per unit volume
///
/// # Return
/// `(w, dw, ddw)`, or `None` if the tetrahedron is degenerate
/// * `w` - integral of `0.5 * alpha * |grad(value)|^2 - source * value`
/// * `dw[i_node]` - gradient w.r.t. `value`. This is the negative of `eres` in delfem2
/// * `ddw[i_node][j_node]` - hessian w.r.t. `value`
#[allow(clippy::type_complexity)]
pub fn wdwddw_poisson<T>(
    node2xyz: &[[T; 3]; 4],
    value: &[T; 4],
    alpha: T,
    source: T,
) -> Option<(T, [T; 4], [[[T; 1]; 4]; 4])>
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = node2xyz;
    let vol = volume(p0, p1, p2, p3);
    let dndx = dndx(node2xyz)?;
    Some(crate::eqn_poisson::wdwddw_simplex(
        &dndx, vol, value, alpha, source,
    ))
}

/// Newmark time integration of the diffusion equation
/// `rho * d value / dt - alpha * laplacian(value) = source`
///
/// This is a port of `EMat_Diffusion_Newmark_Tet3D` in delfem2.
/// See [`crate::tri2::diffusion_newmark`] for the arguments and how to use the result.
///
/// # Return
/// `(res, emat)`, or `None` if the tetrahedron is degenerate
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn diffusion_newmark<T>(
    node2xyz: &[[T; 3]; 4],
    value: &[T; 4],
    velo: &[T; 4],
    alpha: T,
    rho: T,
    source: T,
    dt: T,
    gamma: T,
) -> Option<([T; 4], [[[T; 1]; 4]; 4])>
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = node2xyz;
    let vol = volume(p0, p1, p2, p3);
    let dndx = dndx(node2xyz)?;
    Some(crate::eqn_poisson::diffusion_newmark_simplex(
        &dndx, vol, value, velo, alpha, rho, source, dt, gamma,
    ))
}

#[cfg(test)]
mod tests_poisson {
    use super::*;
    use crate::eqn_poisson::tests::{ALPHA, RHO, check_diffusion_newmark, check_poisson};

    const P: [[f64; 3]; 4] = [
        [0.1, -0.2, 0.1],
        [1.3, 0.1, -0.1],
        [0.4, 0.9, 0.2],
        [0.3, 0.2, 1.1],
    ];

    #[test]
    fn test_wdwddw_poisson() {
        check_poisson(&P, volume(&P[0], &P[1], &P[2], &P[3]), |u, source| {
            wdwddw_poisson(&P, u, ALPHA, source).unwrap()
        });
    }

    #[test]
    fn test_diffusion_newmark() {
        check_diffusion_newmark(
            volume(&P[0], &P[1], &P[2], &P[3]),
            |u, source| wdwddw_poisson(&P, u, ALPHA, source).unwrap().1,
            |u, v, source, dt, gamma| {
                diffusion_newmark(&P, u, v, ALPHA, RHO, source, dt, gamma).unwrap()
            },
        );
    }
}

// -------------------------------------------
// Stokes equation

/// static Stokes equation for the P1-P1 element with the pressure stabilization
///
/// This is a port of `MakeMat_Stokes3D_Static_P1` in delfem2.
/// `MakeMat_Stokes3D_Static_P1P1` gives the same values separated for the velocity and the pressure.
/// See [`crate::tri2::stokes_static`] for the arguments, where the degrees of freedom of a node are
/// `[u_x, u_y, u_z, p]`.
///
/// # Return
/// `(res, emat)`, or `None` if the tetrahedron is degenerate
/// * `res[i_node][i_dof]` - residual
/// * `emat[i_node][j_node]` - coefficient matrix (column-major 4x4 matrix)
#[allow(clippy::type_complexity)]
pub fn stokes_static<T>(
    node2xyz: &[[T; 3]; 4],
    velo_press: &[[T; 4]; 4],
    alpha: T,
    force: &[T; 3],
) -> Option<([[T; 4]; 4], [[[T; 16]; 4]; 4])>
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = node2xyz;
    let vol = volume(p0, p1, p2, p3);
    let dndx = dndx(node2xyz)?;
    Some(crate::eqn_stokes::static_simplex(
        &dndx, vol, velo_press, alpha, force,
    ))
}

/// Newmark time integration of the Stokes equation for the P1-P1 element with the pressure stabilization
///
/// This is a port of `MakeMat_Stokes3D_Dynamic_P1` in delfem2.
/// `MakeMat_Stokes3D_Dynamic_Newmark_P1P1` gives the same values separated for the velocity and the pressure.
/// See [`crate::tri2::stokes_newmark`] for the arguments and how to use the result, where
/// the degrees of freedom of a node are `[u_x, u_y, u_z, p]`.
///
/// # Return
/// `(res, emat)`, or `None` if the tetrahedron is degenerate
/// * `res[i_node][i_dof]` - residual
/// * `emat[i_node][j_node]` - coefficient matrix (column-major 4x4 matrix)
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn stokes_newmark<T>(
    node2xyz: &[[T; 3]; 4],
    velo_press: &[[T; 4]; 4],
    acc_apress: &[[T; 4]; 4],
    alpha: T,
    rho: T,
    force: &[T; 3],
    dt: T,
    gamma: T,
) -> Option<([[T; 4]; 4], [[[T; 16]; 4]; 4])>
where
    T: num_traits::Float,
{
    let [p0, p1, p2, p3] = node2xyz;
    let vol = volume(p0, p1, p2, p3);
    let dndx = dndx(node2xyz)?;
    Some(crate::eqn_stokes::newmark_simplex(
        &dndx, vol, velo_press, acc_apress, alpha, rho, force, dt, gamma,
    ))
}

#[cfg(test)]
mod tests_stokes {
    use super::*;
    use crate::eqn_stokes::tests::{ALPHA, RHO, check_newmark, check_static};

    const P: [[f64; 3]; 4] = [
        [0.1, -0.2, 0.1],
        [1.3, 0.1, -0.1],
        [0.4, 0.9, 0.2],
        [0.3, 0.2, 1.1],
    ];

    #[test]
    fn test_stokes_static() {
        check_static(&P, volume(&P[0], &P[1], &P[2], &P[3]), |x, force| {
            stokes_static(&P, x, ALPHA, force).unwrap()
        });
    }

    #[test]
    fn test_stokes_newmark() {
        check_newmark(
            volume(&P[0], &P[1], &P[2], &P[3]),
            |x, force| stokes_static(&P, x, ALPHA, force).unwrap().0,
            |x, a, force, dt, gamma| {
                stokes_newmark(&P, x, a, ALPHA, RHO, force, dt, gamma).unwrap()
            },
        );
    }
}

// -------------------------------------------
// Navier-Stokes equation

/// stabilization parameter of the Navier-Stokes equation
fn navierstokes_tau<T>(dndx: &[[T; 3]; 4], velo: &[T; 3], myu: T, dt: T) -> T
where
    T: num_traits::Float,
{
    use crate::vec3::{dot, norm};
    let zero = T::zero();
    let two = T::one() + T::one();
    let four = two * two;
    let tiny = T::from(1.0e-10).unwrap();
    let inverse = |v: T| if v.abs() > tiny { T::one() / v } else { zero };
    let norm = norm(velo);
    // element length in the direction of the flow
    let h = two * norm * inverse(dndx.iter().fold(zero, |sum, g| sum + dot(g, velo).abs()));
    let inv1 = inverse(h / two * inverse(norm)); // advection
    let inv2 = inverse(dt / two); // inertia
    let inv3 = inverse(h * h / (four * myu)); // viscosity
    T::one() / (inv1 * inv1 + inv2 * inv2 + inv3 * inv3).sqrt() / four
}

/// Newmark time integration of the Navier-Stokes equation for the P1-P1 element
/// with the SUPG and PSPG stabilizations
///
/// This is a port of `MakeMat_NavierStokes3D_Dynamic_P1` in delfem2.
/// `MakeMat_NavierStokes3D_Dynamic_Newmark_P1P1` gives the same values separated for the velocity and
/// the pressure.
/// See [`crate::tri2::navierstokes_newmark`] for the arguments and how to use the result, where
/// the degrees of freedom of a node are `[u_x, u_y, u_z, p]`.
/// The formula of the stabilization parameter is different from the one for the triangle.
/// See [`crate::eqn_navierstokes`] for the corrections of the stabilization terms from delfem2.
///
/// # Return
/// `(res, emat)`, or `None` if the tetrahedron is degenerate
/// * `res[i_node][i_dof]` - residual
/// * `emat[i_node][j_node]` - coefficient matrix (column-major 4x4 matrix), which is not symmetric
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn navierstokes_newmark<T>(
    node2xyz: &[[T; 3]; 4],
    velo_press: &[[T; 4]; 4],
    acc_apress: &[[T; 4]; 4],
    myu: T,
    rho: T,
    gravity: &[T; 3],
    dt: T,
    gamma: T,
) -> Option<([[T; 4]; 4], [[[T; 16]; 4]; 4])>
where
    T: num_traits::Float,
{
    use crate::eqn_navierstokes as eqn;
    let [p0, p1, p2, p3] = node2xyz;
    let vol = volume(p0, p1, p2, p3);
    let dndx = dndx(node2xyz)?;
    let velo: [T; 3] = eqn::average_velocity(velo_press);
    let tau = navierstokes_tau(&dndx, &velo, myu, dt);
    Some(eqn::newmark_simplex(
        &dndx, vol, velo_press, acc_apress, myu, rho, gravity, dt, gamma, tau,
    ))
}

#[cfg(test)]
mod tests_navierstokes {
    use super::*;
    use crate::eqn_navierstokes::tests::{MYU, RHO, check_newmark};

    const P: [[f64; 3]; 4] = [
        [0.1, -0.2, 0.1],
        [1.3, 0.1, -0.1],
        [0.4, 0.9, 0.2],
        [0.3, 0.2, 1.1],
    ];

    #[test]
    fn test_navierstokes_newmark() {
        check_newmark(
            &P,
            volume(&P[0], &P[1], &P[2], &P[3]),
            |x, a, g, dt, gamma| navierstokes_newmark(&P, x, a, MYU, RHO, g, dt, gamma).unwrap(),
        );
    }

    #[test]
    fn test_navierstokes_tau() {
        use crate::eqn_solidhyper::tests::assert_close;
        let dndx = dndx(&P).unwrap();
        // the time step is dominant without the flow
        assert_close(
            navierstokes_tau(&dndx, &[0.; 3], 1.3, 0.3),
            0.3 / 8.,
            1.0e-12,
        );
        // the advection is dominant for the fast flow without the viscosity
        let tau = |s: f64| navierstokes_tau(&dndx, &[0.3 * s, 0.2 * s, -0.1 * s], 0., 0.3);
        assert_close(tau(1.0e6) * 2., tau(0.5e6), 1.0e-6);
    }
}

// -------------------------------------------
// St.Venant-Kirchhoff material

/// elastic energy of the St.Venant-Kirchhoff material and its gradient
///
/// This is the same as the energy and the gradient of [`wdwddw_stvk`], but faster.
///
/// # return
/// `(w, dw)`, or `None` if the undeformed tetrahedron is degenerate
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
pub fn wdw_stvk<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    lambda: T,
    myu: T,
) -> Option<(T, [[T; 3]; 4])>
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{mult_mat_col_major, mult_vec, transpose};
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let half = one / two;
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    let dndx = dndx(p_ini)?;
    let f = deformation_gradient(&dndx, p_def);
    let c = mult_mat_col_major(&transpose(&f), &f);
    let id = |ij: usize| if ij.is_multiple_of(4) { one } else { zero };
    let e: [T; 9] = std::array::from_fn(|ij| (c[ij] - id(ij)) * half);
    let tr = e[0] + e[4] + e[8];
    // 2nd Piola-Kirchhoff stress
    let s: [T; 9] = std::array::from_fn(|ij| lambda * tr * id(ij) + two * myu * e[ij]);
    let ee = e.iter().fold(zero, |sum, &v| sum + v * v);
    let w = vol * (half * lambda * tr * tr + myu * ee);
    let dw = dndx.map(|g| mult_vec(&f, &mult_vec(&s, &g)).scale(vol));
    Some((w, dw))
}

/// elastic energy of the St.Venant-Kirchhoff material and its 1st and 2nd derivatives
///
/// The energy is `volume * (0.5 * lambda * tr(E)^2 + myu * tr(E^2))` where `E` is the
/// Green-Lagrange strain. See [`crate::tri3_cst::wdwddw_stvk`] for the membrane.
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
/// * `lambda`, `myu` - Lamé parameters
/// * `is_spd_projection` - if `true`, the compressive stress is ignored in the hessian to make it
///   positive semi-definite
///
/// # return
/// `(w, dw, ddw)`, or `None` if the undeformed tetrahedron is degenerate
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 3x3 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_stvk<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    lambda: T,
    myu: T,
    is_spd_projection: bool,
) -> Option<(T, [[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{mult_mat_col_major, mult_vec, transpose};
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let half = one / two;
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    let dndx = dndx(p_ini)?;
    let f = deformation_gradient(&dndx, p_def);
    let ft = transpose(&f);
    let c = mult_mat_col_major(&ft, &f);
    let id = |ij: usize| if ij.is_multiple_of(4) { one } else { zero };
    let e: [T; 9] = std::array::from_fn(|ij| (c[ij] - id(ij)) * half);
    let tr = e[0] + e[4] + e[8];
    // 2nd Piola-Kirchhoff stress
    let s: [T; 9] = std::array::from_fn(|ij| lambda * tr * id(ij) + two * myu * e[ij]);
    let ee = e.iter().fold(zero, |sum, &v| sum + v * v);
    let w = vol * (half * lambda * tr * tr + myu * ee);
    let node2fg = dndx.map(|g| mult_vec(&f, &g));
    let dw = dndx.map(|g| mult_vec(&f, &mult_vec(&s, &g)).scale(vol));
    // stress for the geometric stiffness
    let s = if is_spd_projection {
        let sm = crate::mat3_sym::from_mat3_by_symmetrization(&s);
        let mut s = [zero; 9];
        // `None` if the stress is almost zero
        if let Some((u, l)) = crate::mat3_sym::eigen_decomposition_jacobi(&sm, 20) {
            for k in 0..3 {
                let u = [u[k], u[3 + k], u[6 + k]];
                crate::mat3_col_major::add_in_place_scaled_outer_product(
                    &mut s,
                    l[k].max(zero),
                    &u,
                    &u,
                );
            }
        }
        s
    } else {
        s
    };
    let b = mult_mat_col_major(&f, &ft);
    let ddw = std::array::from_fn(|i_node| {
        std::array::from_fn(|j_node| {
            let (gi, gj) = (&dndx[i_node], &dndx[j_node]);
            let (fi, fj) = (&node2fg[i_node], &node2fg[j_node]);
            let gg = gi.dot(gj);
            let gsg = gi.dot(&mult_vec(&s, gj));
            std::array::from_fn(|ij| {
                let (i, j) = (ij % 3, ij / 3);
                vol * (lambda * fi[i] * fj[j] + myu * (fj[i] * fi[j] + gg * b[ij]) + gsg * id(ij))
            })
        })
    });
    Some((w, dw, ddw))
}

#[test]
fn test_wdwddw_stvk() {
    use crate::vec3::Vec3;
    use rand::RngExt;
    use rand::SeedableRng;
    type Tet = [[f64; 3]; 4];
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    let (lambda, myu, eps) = (1.3, 0.7, 1.0e-5);
    let p_ini: Tet = [
        [0.1, 0., 0.],
        [1.2, 0.1, 0.],
        [0.2, 0.9, 0.1],
        [0., 0.2, 1.1],
    ];
    let eval = |p: &Tet, is_spd| wdwddw_stvk(&p_ini, p, lambda, myu, is_spd).unwrap();
    // rigid motion
    let rot = crate::vec3_axisangle::to_mat3(&[0.3, -0.7, 0.5]);
    let (w, dw, _) = eval(
        &p_ini.map(|p| crate::mat3_col_major::mult_vec(&rot, &p)),
        true,
    );
    assert!(w.abs() < 1.0e-14 && dw.iter().all(|v| v.norm() < 1.0e-10));
    // uniaxial stretch
    let (w, _, _) = eval(&p_ini.map(|p| [p[0] * 1.2, p[1], p[2]]), true);
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    assert!((w - vol * (0.5 * lambda + myu) * 0.22 * 0.22).abs() < 1.0e-12);
    let mut num_indefinite = 0;
    for i_itr in 0..50 {
        let scale = if i_itr % 2 == 0 { 0.6 } else { 1.5 };
        let p_def = p_ini.map(|p| {
            let noise: [f64; 3] = std::array::from_fn(|_| rng.random_range(-0.1..0.1));
            p.scale(scale).add(&noise)
        });
        let (w, dw, ddw) = eval(&p_def, false);
        assert_eq!(wdw_stvk(&p_ini, &p_def, lambda, myu), Some((w, dw)));
        for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
            let (mut pp, mut pm) = (p_def, p_def);
            pp[j_node][j_dim] += eps;
            pm[j_node][j_dim] -= eps;
            let ((wp, dwp, _), (wm, dwm, _)) = (eval(&pp, false), eval(&pm, false));
            assert!(((wp - wm) / (2. * eps) - dw[j_node][j_dim]).abs() < 1.0e-7);
            for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                assert!((num - ddw[i_node][j_node][i_dim + 3 * j_dim]).abs() < 1.0e-6);
            }
        }
        let (_, dw_spd, ddw_spd) = eval(&p_def, true);
        assert_eq!(dw, dw_spd);
        for _ in 0..50 {
            let x: Tet =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1.0..1.)));
            let xax = |a: &[[[f64; 9]; 4]; 4]| -> f64 {
                itertools::iproduct!(0..4, 0..4)
                    .map(|(i, j)| x[i].dot(&crate::mat3_col_major::mult_vec(&a[i][j], &x[j])))
                    .sum()
            };
            assert!(xax(&ddw_spd) > -1.0e-10);
            assert!(xax(&ddw_spd) > xax(&ddw) - 1.0e-10);
            num_indefinite += (xax(&ddw) < 0.) as usize;
            // the projection does nothing for a stretched tetrahedron
            if scale > 1. {
                assert!((xax(&ddw_spd) - xax(&ddw)).abs() < 1.0e-8);
            }
        }
    }
    assert!(num_indefinite > 0);
}

// -------------------------------------------
// compressible Neo-Hookean material

/// elastic energy of the compressible Neo-Hookean material and its gradient
///
/// This is the same as the energy and the gradient of [`wdwddw_neohookean`], but faster because the
/// singular value decomposition is not necessary.
///
/// # return
/// `(w, dw)`, or `None` if the undeformed tetrahedron is degenerate or the deformed one is
/// degenerate or inverted
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
pub fn wdw_neohookean<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    lambda: T,
    myu: T,
) -> Option<(T, [[T; 3]; 4])>
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{determinant, mult_vec, transpose, try_inverse};
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let half = one / (one + one);
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    let dndx = dndx(p_ini)?;
    let f = deformation_gradient(&dndx, p_def);
    let det = determinant(&f);
    if det.is_nan() || det <= zero {
        return None;
    }
    let ln = det.ln();
    let c = myu - lambda * ln;
    let ff = f.iter().fold(zero, |sum, &v| sum + v * v);
    let w = vol * (half * myu * (ff - one - one - one) - myu * ln + half * lambda * ln * ln);
    // 1st Piola-Kirchhoff stress
    let f_inv_t = transpose(&try_inverse(&f)?);
    let p: [T; 9] = std::array::from_fn(|i| myu * f[i] - c * f_inv_t[i]);
    let dw = dndx.map(|g| mult_vec(&p, &g).scale(vol));
    Some((w, dw))
}

/// elastic energy of the compressible Neo-Hookean material and its 1st and 2nd derivatives
///
/// The energy is `volume * (0.5 * myu * (tr(F^T * F) - 3) - myu * ln(J) + 0.5 * lambda * ln(J)^2)`
/// where `F` is the deformation gradient and `J = det(F)`. This is the same as the linear elasticity
/// for a small strain. The volume can change (`J = 1` is not enforced), but the energy goes to
/// infinity for `J -> 0`. Thus, the tetrahedron is never inverted in the minimization of the energy
/// where the line search rejects `None`.
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
/// * `lambda`, `myu` - Lamé parameters
/// * `is_spd_projection` - if `true`, the negative eigenvalues of the hessian w.r.t. the deformation
///   gradient are clamped to zero to make the hessian positive semi-definite
///
/// # return
/// `(w, dw, ddw)`, or `None` if the undeformed tetrahedron is degenerate or the deformed one is
/// degenerate or inverted
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 3x3 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_neohookean<T>(
    p_ini: &[[T; 3]; 4],
    p_def: &[[T; 3]; 4],
    lambda: T,
    myu: T,
    is_spd_projection: bool,
) -> Option<(T, [[T; 3]; 4], [[[T; 9]; 4]; 4])>
where
    T: num_traits::Float + num_traits::FloatConst,
{
    use crate::mat3_col_major::{determinant, mult_vec, transpose, try_inverse};
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let half = one / (one + one);
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    let dndx = dndx(p_ini)?;
    let f = deformation_gradient(&dndx, p_def);
    let det = determinant(&f);
    if det.is_nan() || det <= zero {
        return None;
    }
    let ln = det.ln();
    let c = myu - lambda * ln;
    let ff = f.iter().fold(zero, |sum, &v| sum + v * v);
    let w = vol * (half * myu * (ff - one - one - one) - myu * ln + half * lambda * ln * ln);
    // 1st Piola-Kirchhoff stress
    let f_inv_t = transpose(&try_inverse(&f)?);
    let p: [T; 9] = std::array::from_fn(|i| myu * f[i] - c * f_inv_t[i]);
    let dw = dndx.map(|g| mult_vec(&p, &g).scale(vol));
    // The hessian w.r.t. `F` is the sum of `eigenvalue * M * M^T` for nine matrices `M`, which are
    // `U * Q * V^T` for the singular value decomposition `F = U * S * V^T`.
    // `M * g` for the gradients of the shape functions `g` gives the contribution to the nodes.
    let (u, s, v) = svd_with_rotations(&f)?;
    let u: [[T; 3]; 3] = crate::mat3_col_major::to_columns(&u).into();
    let v: [[T; 3]; 3] = crate::mat3_col_major::to_columns(&v).into();
    let node2vg = dndx.map(|g| v.map(|v| v.dot(&g)));
    let mut ddw = [[[zero; 9]; 4]; 4];
    let mut add_mode = |eigenvalue: T, node2b: [[T; 3]; 4]| {
        let eigenvalue = if is_spd_projection {
            eigenvalue.max(zero)
        } else {
            eigenvalue
        };
        for (i_node, j_node) in itertools::iproduct!(0..4, 0..4) {
            crate::mat3_col_major::add_in_place_scaled_outer_product(
                &mut ddw[i_node][j_node],
                vol * eigenvalue,
                &node2b[i_node],
                &node2b[j_node],
            );
        }
    };
    // off-diagonal `Q`: symmetric and anti-symmetric
    for (i, j) in [(0, 1), (1, 2), (2, 0)] {
        let r = c / (s[i] * s[j]);
        for sign in [one, -one] {
            let node2b = node2vg.map(|vg| {
                let (a, b) = (u[i].scale(vg[j]), u[j].scale(vg[i] * sign));
                a.add(&b).scale(T::FRAC_1_SQRT_2())
            });
            add_mode(myu + r * sign, node2b);
        }
    }
    // diagonal `Q`. The matrix is divided by `myu` to be independent of the unit
    let a = |i: usize, j: usize| lambda / (myu * s[i] * s[j]);
    let d = |i: usize| one + c / (myu * s[i] * s[i]) + a(i, i);
    let sm = [d(0), d(1), d(2), a(1, 2), a(2, 0), a(0, 1)];
    let (q, l) = crate::mat3_sym::eigen_decomposition_jacobi(&sm, 30)?;
    for k in 0..3 {
        let node2b = node2vg.map(|vg| {
            (0..3).fold([zero; 3], |sum, i| {
                sum.add(&u[i].scale(vg[i] * q[k + 3 * i]))
            })
        });
        add_mode(myu * l[k], node2b);
    }
    Some((w, dw, ddw))
}

#[test]
fn test_wdwddw_neohookean() {
    use crate::vec3::Vec3;
    use rand::RngExt;
    use rand::SeedableRng;
    type Tet = [[f64; 3]; 4];
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    let (lambda, myu, eps) = (1.3, 0.7, 1.0e-6);
    let p_ini: Tet = [
        [0.1, 0., 0.],
        [1.2, 0.1, 0.],
        [0.2, 0.9, 0.1],
        [0., 0.2, 1.1],
    ];
    let vol = volume(&p_ini[0], &p_ini[1], &p_ini[2], &p_ini[3]);
    let eval = |p: &Tet, is_spd| wdwddw_neohookean(&p_ini, p, lambda, myu, is_spd);
    // rigid motion, where the hessian is the same as the linear elasticity
    let rot = crate::vec3_axisangle::to_mat3(&[0.3, -0.7, 0.5]);
    let p_rot = p_ini.map(|p| crate::mat3_col_major::mult_vec(&rot, &p));
    let (w, dw, _) = eval(&p_rot, true).unwrap();
    assert!(w.abs() < 1.0e-14 && dw.iter().all(|v| v.norm() < 1.0e-10));
    let (_, _, ddw) = eval(&p_ini, true).unwrap();
    let (ddw_linear, _) = ddw_volume_solidlinear(&p_ini, lambda, myu).unwrap();
    for (i, j, k) in itertools::iproduct!(0..4, 0..4, 0..9) {
        assert!((ddw[i][j][k] - ddw_linear[i][j][k]).abs() < 1.0e-8);
    }
    // uniform scaling
    let (w, _, _) = eval(&p_ini.map(|p| p.scale(0.5)), true).unwrap();
    let ln = 0.125f64.ln();
    let w_ref = 0.5 * myu * (0.75 - 3.) - myu * ln + 0.5 * lambda * ln * ln;
    assert!((w - vol * w_ref).abs() < 1.0e-12);
    // flat and inverted
    assert!(eval(&p_ini.map(|p| [p[0], p[1], 0.]), true).is_none());
    assert!(eval(&p_ini.map(|p| [p[0], p[1], -p[2]]), true).is_none());
    for z in [0., -1.] {
        let p_def = p_ini.map(|p| [p[0], p[1], z * p[2]]);
        assert!(wdw_neohookean(&p_ini, &p_def, lambda, myu).is_none());
    }
    let mut num_indefinite = 0;
    for i_itr in 0..60 {
        let scale = [0.6, 1., 1.6][i_itr % 3];
        let p_def = p_ini.map(|p| {
            let noise: [f64; 3] = std::array::from_fn(|_| rng.random_range(-0.1..0.1));
            p.scale(scale).add(&noise)
        });
        let (w, dw, ddw) = eval(&p_def, false).unwrap();
        assert_eq!(wdw_neohookean(&p_ini, &p_def, lambda, myu), Some((w, dw)));
        for (j_node, j_dim) in itertools::iproduct!(0..4, 0..3) {
            let (mut pp, mut pm) = (p_def, p_def);
            pp[j_node][j_dim] += eps;
            pm[j_node][j_dim] -= eps;
            let (wp, dwp, _) = eval(&pp, false).unwrap();
            let (wm, dwm, _) = eval(&pm, false).unwrap();
            assert!(((wp - wm) / (2. * eps) - dw[j_node][j_dim]).abs() < 1.0e-6);
            for (i_node, i_dim) in itertools::iproduct!(0..4, 0..3) {
                let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                let ana = ddw[i_node][j_node][i_dim + 3 * j_dim];
                assert!((num - ana).abs() < 1.0e-5 * (1. + ana.abs()), "{num} {ana}");
            }
        }
        let (_, dw_spd, ddw_spd) = eval(&p_def, true).unwrap();
        assert_eq!(dw, dw_spd);
        for _ in 0..100 {
            let x: Tet =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1.0..1.)));
            let xax = |a: &[[[f64; 9]; 4]; 4]| -> f64 {
                itertools::iproduct!(0..4, 0..4)
                    .map(|(i, j)| x[i].dot(&crate::mat3_col_major::mult_vec(&a[i][j], &x[j])))
                    .sum()
            };
            assert!(xax(&ddw_spd) > -1.0e-10);
            assert!(xax(&ddw_spd) > xax(&ddw) - 1.0e-10);
            num_indefinite += (xax(&ddw) < 0.) as usize;
        }
    }
    assert!(num_indefinite > 0);
}

/// Energy density of the fixed corotated model
/// `myu * |F - R|^2 + lambda / 2 * (det(F) - 1)^2` where the rotation `R` is fixed, and its
/// derivatives w.r.t. the position of a single node.
///
/// The energy is a quadratic function of the position of a node, so the hessian is exact and always
/// positive semi-definite. If `R` is the rotation closest to `F`
/// ([`crate::mat3_col_major::closest_rotation`]), the gradient is the same as the one where `R`
/// changes with `F`, and the quadratic function is not smaller than the energy with the changing `R`.
///
/// * `f` - deformation gradient (column-major 3x3 matrix) computed by [`deformation_gradient`]
/// * `rot` - rotation (column-major 3x3 matrix)
/// * `dndx` - gradient of the shape function of the node, i.e., `dndx[i_node]` of [`dndx`]
/// * `lambda`, `myu` - Lamé parameters
///
/// # return
/// `(w, dw, ddw)` per unit undeformed volume, where `ddw` is a column-major 3x3 matrix
pub fn wdwddw_corotated_wrt_node<T>(
    f: &[T; 9],
    rot: &[T; 9],
    dndx: &[T; 3],
    lambda: T,
    myu: T,
) -> (T, [T; 3], [T; 9])
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{Mat3ColMajor, from_columns, from_diagonal, to_columns};
    use crate::vec3::Vec3;
    let one = T::one();
    let two = one + one;
    let diff = f.sub(rot);
    let (f0, f1, f2) = to_columns(f);
    // derivative of the determinant
    let cofactor = from_columns(&f1.cross(&f2), &f2.cross(&f0), &f0.cross(&f1));
    let dj = cofactor.mult_vec(dndx);
    let j = f0.dot(&f1.cross(&f2)) - one;
    let w = myu * diff.squared_norm() + lambda / two * j * j;
    let dw = diff
        .mult_vec(dndx)
        .scale(two * myu)
        .add(&dj.scale(lambda * j));
    let mut ddw = from_diagonal(&[two * myu * dndx.squared_norm(); 3]);
    crate::mat3_col_major::add_in_place_scaled_outer_product(&mut ddw, lambda, &dj, &dj);
    (w, dw, ddw)
}

#[test]
fn test_wdwddw_corotated_wrt_node() {
    use crate::mat3_col_major::{Mat3ColMajor, closest_rotation, determinant};
    use crate::vec3::Vec3;
    use rand::{RngExt, SeedableRng};
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0);
    let (lambda, myu) = (2.3, 1.7);
    let p_ini = [[0., 0., 0.], [1., 0.1, 0.], [0.1, 0.9, 0.], [0., 0.2, 1.1]];
    let dndx = dndx(&p_ini).unwrap();
    for _iter in 0..100 {
        // the tetrahedron can be inverted
        let p_def = p_ini.map(|p| p.map(|v: f64| v + rng.random_range(-0.6..0.6)));
        let f = deformation_gradient(&dndx, &p_def);
        let rot = closest_rotation(&f);
        // energy where the rotation follows the deformation
        let energy = |f: &[f64; 9]| {
            let j = determinant(f) - 1.;
            myu * f.sub(&closest_rotation(f)).squared_norm() + 0.5 * lambda * j * j
        };
        for i_node in 0..4 {
            let (w, dw, ddw) = wdwddw_corotated_wrt_node(&f, &rot, &dndx[i_node], lambda, myu);
            assert!((w - energy(&f)).abs() < 1.0e-12);
            // the function is quadratic if the rotation is fixed
            let d: [f64; 3] = std::array::from_fn(|_| rng.random_range(-1.0..1.0));
            let mut p1 = p_def;
            p1[i_node] = p_def[i_node].add(&d);
            let f1 = deformation_gradient(&dndx, &p1);
            let (w1, _, _) = wdwddw_corotated_wrt_node(&f1, &rot, &dndx[i_node], lambda, myu);
            let expected = w + dw.dot(&d) + 0.5 * d.dot(&ddw.mult_vec(&d));
            assert!((w1 - expected).abs() < 1.0e-10 * (1. + w1));
            assert!(energy(&f1) < w1 + 1.0e-10);
        }
    }
}

/// Center of the circumsphere of a tetrahedron
///
/// The result is not finite, or is very far, if the four points are almost on a plane.
pub fn circumcenter<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], p3: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (a, b, c) = (p1.sub(p0), p2.sub(p0), p3.sub(p0));
    let (bc, ca, ab) = (b.cross(&c), c.cross(&a), a.cross(&b));
    let two = T::one() + T::one();
    let inverse = T::one() / (two * a.dot(&bc));
    let (la, lb, lc) = (a.squared_norm(), b.squared_norm(), c.squared_norm());
    std::array::from_fn(|i| p0[i] + (la * bc[i] + lb * ca[i] + lc * ab[i]) * inverse)
}

#[test]
fn test_circumcenter() {
    use crate::vec3::Vec3;
    use rand::{RngExt, SeedableRng};
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    for _ in 0..1000 {
        let p: [[f64; 3]; 4] =
            std::array::from_fn(|_| std::array::from_fn(|_| rng.random::<f64>()));
        if volume(&p[0], &p[1], &p[2], &p[3]).abs() < 1.0e-3 {
            continue;
        }
        let center = circumcenter(&p[0], &p[1], &p[2], &p[3]);
        let radii = p.map(|p| p.sub(&center).norm());
        assert!(radii.iter().all(|r| (r / radii[0] - 1.).abs() < 1.0e-8));
    }
}

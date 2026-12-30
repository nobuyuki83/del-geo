//! methods for 3d triangle

// ----------------------

/// normal vector of a 3D triangle (coordinates given by stack-allocated arrays)
pub fn normal<T>(v1: &[T; 3], v2: &[T; 3], v3: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float,
{
    [
        (v2[1] - v1[1]) * (v3[2] - v1[2]) - (v2[2] - v1[2]) * (v3[1] - v1[1]),
        (v2[2] - v1[2]) * (v3[0] - v1[0]) - (v2[0] - v1[0]) * (v3[2] - v1[2]),
        (v2[0] - v1[0]) * (v3[1] - v1[1]) - (v2[1] - v1[1]) * (v3[0] - v1[0]),
    ]
}

pub fn dw_normal<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> [[T; 9]; 3]
where
    T: num_traits::Float + Copy,
{
    [
        crate::mat3_col_major::from_vec3_to_skew_mat(&crate::vec3::sub(p2, p1)),
        crate::mat3_col_major::from_vec3_to_skew_mat(&crate::vec3::sub(p0, p2)),
        crate::mat3_col_major::from_vec3_to_skew_mat(&crate::vec3::sub(p1, p0)),
    ]
}

#[test]
fn test_normal() {
    use crate::vec3::Vec3;
    {
        let p0 = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let pn = normal(&p0[0], &p0[1], &p0[2]);
        assert!(pn.sub(&[0., 0., 1.]).norm() < 1.0e-10);
    }
    {
        let p0 = [0.1, 0.5, 0.4];
        let p1 = [1.2, 0.3, 0.2];
        let p2 = [0.3, 1.4, 0.1];
        let pn = normal(&p0, &p1, &p2);
        assert!(p0.sub(&p1).dot(&pn) < 1.0e-10);
        assert!(p1.sub(&p2).dot(&pn) < 1.0e-10);
        assert!(p2.sub(&p0).dot(&pn) < 1.0e-10);
    }
    {
        let p0 = [[0.1, 0.4, 0.2], [1.2, 0.3, 0.7], [0.3, 1.5, 0.3]];
        let cc0 = normal(&p0[0], &p0[1], &p0[2]);
        let dcc = dw_normal(&p0[0], &p0[1], &p0[2]);
        let eps = 1.0e-5;
        for i_node in 0..3 {
            for i_dim in 0..3 {
                let p1 = {
                    let mut p1 = p0;
                    p1[i_node][i_dim] += eps;
                    p1
                };
                let cc1 = normal(&p1[0], &p1[1], &p1[2]);
                let dcc_num = cc1.sub(&cc0).scale(1.0 / eps);
                let mut b = [0.0; 3];
                b[i_dim] = 1.0;
                let dcc_ana = crate::mat3_col_major::mult_vec(&dcc[i_node], &b);
                let diff = dcc_num.sub(&dcc_ana).norm();
                assert!(diff < 1.0e-4);
                println!(
                    "normal {}, {} --> {:?}, {:?}, {:?}",
                    i_node, i_dim, dcc_num, dcc_ana, diff
                );
            }
        }
    }
}

/// area of a 3D triangle (coordinates given by stack-allocated arrays)
pub fn area<T>(v1: &[T; 3], v2: &[T; 3], v3: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let na = normal(v1, v2, v3);
    let half = T::one() / (T::one() + T::one());
    na.squared_norm().sqrt() * half
}

/// height of triangle vertex `p2` against the edge connecting `p0` and `p1`
pub fn height<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    let two = T::one() + T::one();
    use crate::vec3::Vec3;
    let a = area(p2, p0, p1);
    a * two / p0.sub(p1).norm()
}

/// angle p0-p1-p2
pub fn angle<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    let v10 = crate::vec3::sub(p0, p1);
    let v12 = crate::vec3::sub(p2, p1);
    let s0 = crate::vec3::cross(&v10, &v12);
    let s0 = crate::vec3::norm(&s0);
    let c0 = crate::vec3::dot(&v10, &v12);
    s0.atan2(c0)
}

pub fn area_for_2nd_node_mixed<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> T
where
    T: num_traits::Float + std::fmt::Debug,
{
    use crate::vec2::Vec2;
    use crate::vec3::Vec3;
    let zero = T::zero();
    let one = T::one();
    let half = one / (one + one);
    let ez = unit_normal_area(p0, p1, p2).0;
    let v10 = p0.sub(p1);
    let v12 = p2.sub(p1);
    let ex = v10.normalize();
    let ey = ez.cross(&ex);
    let q0 = [v10.dot(&ex), zero]; // position of p1 in the local coordinates
    let q1 = [zero, zero];
    let q2 = [v12.dot(&ex), v12.dot(&ey)];
    let qc = if v10.dot(&v12) > zero {
        crate::tri2::circumcenter(&q0, &q1, &q2)
    } else {
        q0.add(&q2).scale(half)
    };
    let m10 = q1.add(&q0).scale(half);
    let m12 = q1.add(&q2).scale(half);
    let a0 = crate::tri2::area(&m10, &q1, &qc);
    let a1 = crate::tri2::area(&qc, &q1, &m12);
    a0 + a1
}

// above: get scalar property
// -----------------------------------

pub fn unit_normal_area<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> ([T; 3], T)
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let n = normal(p0, p1, p2);
    let half = T::one() / (T::one() + T::one());
    let a = n.norm() * half;
    let invlen: T = half / a;
    ([n[0] * invlen, n[1] * invlen, n[2] * invlen], a)
}

/// compute cotangents of the three angles of a triangle
pub fn cot<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    assert!(p0.len() == 3 && p1.len() == 3 && p2.len() == 3);
    let v0 = [p1[0] - p2[0], p1[1] - p2[1], p1[2] - p2[2]];
    let v1 = [p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]];
    let v2 = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]];
    let half = T::one() / (T::one() + T::one());
    let onefourth = T::one() / (T::one() + T::one() + T::one() + T::one());
    let area = {
        let na = [
            v1[1] * v2[2] - v2[1] * v1[2],
            v1[2] * v2[0] - v2[2] * v1[0],
            v1[0] * v2[1] - v2[0] * v1[1],
        ];
        na.squared_norm().sqrt() * half
    };
    let tmp: T = onefourth / area;
    let l0 = v0.squared_norm();
    let l1 = v1.squared_norm();
    let l2 = v2.squared_norm();
    [
        (l1 + l2 - l0) * tmp, // cot0 = cos0/sin0 = {(l1*l1+l2*l2-l0*l0)/(2*l1*l2)} / {2*area/(l1*l2)}
        (l2 + l0 - l1) * tmp, // cot1 = cos1/sin1 = {(l2*l2+l0*l0-l1*l1)/(2*l2*l0)} / {2*area/(l2*l0)}
        (l0 + l1 - l2) * tmp, // cot2 = cos2/sin2 = {(l0*l0+l1*l1-l2*l2)/(2*l0*l1)} / {2*area/(l0*l1)}
    ]
}

pub fn emat_cotangent_laplacian<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> [[[T; 1]; 3]; 3]
where
    T: num_traits::Float,
{
    let cots = cot(p0, p1, p2);
    let half = T::one() / (T::one() + T::one());
    [
        [
            [(cots[1] + cots[2]) * half],
            [-cots[2] * half],
            [-cots[1] * half],
        ],
        [
            [-cots[2] * half],
            [(cots[2] + cots[0]) * half],
            [-cots[0] * half],
        ],
        [
            [-cots[1] * half],
            [-cots[0] * half],
            [(cots[0] + cots[1]) * half],
        ],
    ]
}

pub fn emat_graph_laplacian<T>(l: T) -> [[[T; 1]; 3]; 3]
where
    T: num_traits::Float,
{
    let vo = -T::one() * l;
    let vd = (T::one() + T::one()) * l;
    [[[vd], [vo], [vo]], [[vo], [vd], [vo]], [[vo], [vo], [vd]]]
}

// ----------------------------
// below: barycentric coordinate

/// this function is sometime used for nearest point to tri3.
/// The point is not always colinear to the triangle
pub fn to_barycentric_coords<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], q: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let n = p1.sub(p0).cross(&p2.sub(p0));
    let s = q.add(&n);
    let r0 = crate::tet::volume(p1, p2, q, &s);
    let r1 = crate::tet::volume(p2, p0, q, &s);
    let r2 = crate::tet::volume(p0, p1, q, &s);
    let tmp = T::one() / (r0 + r1 + r2);
    [r0 * tmp, r1 * tmp, r2 * tmp]
}

pub fn position_from_barycentric_coords<T>(
    p0: &[T; 3],
    p1: &[T; 3],
    p2: &[T; 3],
    bc: &[T; 3],
) -> [T; 3]
where
    T: num_traits::Float,
{
    [
        bc[0] * p0[0] + bc[1] * p1[0] + bc[2] * p2[0],
        bc[0] * p0[1] + bc[1] * p1[1] + bc[2] * p2[1],
        bc[0] * p0[2] + bc[1] * p1[2] + bc[2] * p2[2],
    ]
}

/// clamp barycentric coordinates inside a triangle
pub fn clamp_barycentric_coords<T>(r0: T, r1: T, r2: T) -> (T, T, T)
where
    T: num_traits::Float,
{
    // vertex projection
    if r0 <= T::zero() && r1 <= T::zero() {
        return (T::zero(), T::zero(), T::one());
    }
    if r1 <= T::zero() && r2 <= T::zero() {
        return (T::one(), T::zero(), T::zero());
    }
    if r2 <= T::zero() && r0 <= T::zero() {
        return (T::zero(), T::one(), T::zero());
    }
    // edge projection
    if r0 <= T::zero() {
        return (T::zero(), r1 / (r1 + r2), r2 / (r1 + r2));
    }
    if r1 <= T::zero() {
        return (r0 / (r0 + r2), T::zero(), r2 / (r0 + r2));
    }
    if r2 <= T::zero() {
        return (r0 / (r0 + r1), r1 / (r0 + r1), T::zero());
    }
    (r0, r1, r2)
}

// -----------------------------------
// below: distance, nearest

fn wdw_inverse_distance_cubic_integrated_over_wedge(x: &[f64; 3], b: f64) -> (f64, [f64; 3]) {
    let l = crate::vec3::norm(x);
    let c = 1. / (b * 0.5).tan();
    let a = (l - x[0]) * c - x[1];
    let t = {
        let t = (x[2].abs() / a).atan();
        if t > 0. { t } else { t + core::f64::consts::PI }
    };
    let signz = if x[2] < 0. { -1. } else { 1. };
    let w = t * 2. / x[2].abs();
    let d = 1.0 / (x[2] * x[2] + a * a);
    let dwdx = 2. * (1. - x[0] / l) * c * d;
    let dwdy = 2. * (1. - x[1] * c / l) * d;
    let dwdz = -t / (x[2] * x[2]) + a * d / x[2].abs() - x[2].abs() * c * d / l;
    (w, [dwdx, dwdy, dwdz * signz * 2.])
}
pub fn wdw_integral_of_inverse_distance_cubic(
    p0: &[f64; 3],
    p1: &[f64; 3],
    p2: &[f64; 3],
    q: &[f64; 3],
) -> (f64, [f64; 3]) {
    use crate::vec3::Vec3;
    let (vz, _) = unit_normal_area(p0, p1, p2);
    let z = q.sub(p0).dot(&vz);
    let u10 = p0.sub(p1).normalize();
    let u21 = p1.sub(p2).normalize();
    let u02 = p2.sub(p0).normalize();
    //
    let vy0 = vz.cross(&u02);
    let beta0 = u02.dot(&u10).acos();
    let q0 = [q.sub(p0).dot(&u02), q.sub(p0).dot(&vy0), z];
    let (w0, dw0) = wdw_inverse_distance_cubic_integrated_over_wedge(&q0, beta0);
    let dw0dq = crate::vec3::add_three(&u02.scale(dw0[0]), &vy0.scale(dw0[1]), &vz.scale(dw0[2]));
    //
    let vy1 = vz.cross(&u10);
    let beta1 = u10.dot(&u21).acos();
    let q1 = [q.sub(p1).dot(&u10), q.sub(p1).dot(&vy1), z];
    let (w1, dw1) = wdw_inverse_distance_cubic_integrated_over_wedge(&q1, beta1);
    let dw1dq = crate::vec3::add_three(&u10.scale(dw1[0]), &vy1.scale(dw1[1]), &vz.scale(dw1[2]));
    //
    let vy2 = vz.cross(&u21);
    let beta2 = u21.dot(&u02).acos();
    let q2 = [q.sub(p2).dot(&u21), q.sub(p2).dot(&vy2), z];
    let (w2, dw2) = wdw_inverse_distance_cubic_integrated_over_wedge(&q2, beta2);
    let dw2dq = crate::vec3::add_three(&u21.scale(dw2[0]), &vy2.scale(dw2[1]), &vz.scale(dw2[2]));
    //
    let w = core::f64::consts::PI * 2_f64 / z.abs() - w0 - w1 - w2;
    let signz = if z < 0. { -1. } else { 1. };
    let dwdq = crate::vec3::add_three(&dw0dq, &dw1dq, &dw2dq);
    let dw = vz
        .scale(-signz * core::f64::consts::PI * 2_f64 / (z * z))
        .sub(&dwdq);
    (w, dw)
}

#[test]
fn test_inverse_distance_cubic_gradient() {
    let integral = |q: &[f64; 3]| {
        wdw_integral_of_inverse_distance_cubic(&[0., 0., 0.], &[1., 0., 0.], &[0., 1., 0.], q)
    };
    let h = 1e-6;
    for q in [[0.23, 0.35, 0.4], [0.65, -0.2, -0.3]] {
        let (_, grad) = integral(&q);
        for i in 0..3 {
            let mut plus = q;
            let mut minus = q;
            plus[i] += h;
            minus[i] -= h;
            let fd = (integral(&plus).0 - integral(&minus).0) / (2. * h);
            assert!((fd - grad[i]).abs() < 1e-7, "{i} {fd} {}", grad[i]);
        }
    }
}

#[test]
fn test_w_inverse_distance_cubic_integrated_over_wedge() {
    use crate::vec3::Vec3;
    use rand::SeedableRng;
    let mut reng = rand_chacha::ChaChaRng::seed_from_u64(0u64);
    for _ in 0..1000 {
        let x = crate::vec3::sample_unit_cube::<_, f64>(&mut reng).sub(&[0.5, 0.5, 0.5]);
        if x[2].abs() < 0.1 {
            continue;
        }
        let b = core::f64::consts::PI * 0.5; // 90 degree
        let n_r = 200;
        let n_t = 100;
        let rad = 20.;
        //
        let mut val_nmr = 0.;
        for i_r in 0..n_r {
            for i_t in 0..n_t {
                let r = (i_r as f64 + 0.5) * rad / n_r as f64;
                let t = (i_t as f64 + 0.5) * b / n_t as f64;
                let pos = [r * t.cos(), r * t.sin(), 0.];
                let area = rad / n_r as f64 * r * b / n_t as f64;
                val_nmr += area * pos.sub(&x).norm().powi(-3);
            }
        }
        use crate::tri3::wdw_inverse_distance_cubic_integrated_over_wedge;
        let (v_anl, _) = wdw_inverse_distance_cubic_integrated_over_wedge(&x, b);
        assert!((v_anl - val_nmr).abs() < v_anl * 0.1);
        // dbg!(v_anl, val_nmr);
    }
}

// ----------------------------------------------

/// Finds the point on the triangle `(q0, q1, q2)` closest to the point `ps`.
///
/// Returns `(near_pos, r0, r1)`, where `near_pos` is the closest point and `(r0, r1)` are
/// its barycentric weights on `q0` and `q1`. The weight on `q2` is `1 - r0 - r1`.
///
/// It first projects `ps` onto the triangle's plane. If the projection falls inside the
/// triangle, that projection is the answer. Otherwise the closest point lies on the
/// boundary, so it finds the closest point on each of the three edges and returns the
/// nearest of them. In that case one of the barycentric weights is zero.
///
/// For a fast `f64` version, see [`nearest_to_point3_fast`].
pub fn nearest_to_point3<T>(q0: &[T; 3], q1: &[T; 3], q2: &[T; 3], ps: &[T; 3]) -> ([T; 3], T, T)
where
    T: num_traits::Float + std::fmt::Debug,
{
    use crate::vec3::Vec3;
    {
        let bc = to_barycentric_coords(q0, q1, q2, ps);
        if bc[0] >= T::zero() && bc[1] >= T::zero() && bc[2] >= T::zero() {
            let near_pos = position_from_barycentric_coords(q0, q1, q2, &bc);
            return (near_pos, bc[0], bc[1]);
        }
    }
    let r12 = crate::edge3::nearest_to_point3(q1, q2, ps);
    let r20 = crate::edge3::nearest_to_point3(q2, q0, ps);
    let r01 = crate::edge3::nearest_to_point3(q0, q1, ps);
    let d12 = r12.0;
    let d20 = r20.0;
    let d01 = r01.0;
    let r12 = q1.add(&q2.sub(q1).scale(r12.1));
    let r20 = q2.add(&q0.sub(q2).scale(r20.1));
    let r01 = q0.add(&q1.sub(q0).scale(r01.1));
    if d12 < d20 {
        if d12 < d01 {
            // 12 is the smallest
            let r0 = T::zero();
            let r1 = r12.sub(q2).norm() / q1.sub(q2).norm();
            return (r12, r0, r1);
        }
    } else if d20 < d01 {
        // d20 is the smallest
        let r0 = r20.sub(q2).norm() / q0.sub(q2).norm();
        let r1 = T::zero();
        return (r20, r0, r1);
    }
    let r0 = r01.sub(q1).norm() / q0.sub(q1).norm();
    let r1 = T::one() - r0;
    (r01, r0, r1)
}

// Voronoi-region method from Ericson, "Real-Time Collision Detection".
// Returns (closest_point, barycentric_coords) where `bary[i]` is the
// weight on vertex i ∈ {a, b, c}. On-edge / on-vertex tie-breaking
// follows the Ericson Voronoi-region branching.
pub fn nearest_to_point3_fast(
    a: &[f64; 3],
    b: &[f64; 3],
    c: &[f64; 3],
    p: &[f64; 3],
) -> ([f64; 3], [f64; 3]) {
    use crate::vec3::{dot, sub};
    let ab = sub(b, a);
    let ac = sub(c, a);
    let ap = sub(p, a);

    let d1 = dot(&ab, &ap);
    let d2 = dot(&ac, &ap);

    if d1 <= 0.0 && d2 <= 0.0 {
        return (*a, [1.0, 0.0, 0.0]);
    }

    let bp = sub(p, b);
    let d3 = dot(&ab, &bp);
    let d4 = dot(&ac, &bp);

    if d3 >= 0.0 && d4 <= d3 {
        return (*b, [0.0, 1.0, 0.0]);
    }

    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let denom = d1 - d3;
        let v = if denom != 0.0 { d1 / denom } else { 0.0 };
        let pt = [a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]];
        return (pt, [1.0 - v, v, 0.0]);
    }

    let cp = sub(p, c);
    let d5 = dot(&ab, &cp);
    let d6 = dot(&ac, &cp);

    if d6 >= 0.0 && d5 <= d6 {
        return (*c, [0.0, 0.0, 1.0]);
    }

    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let denom = d2 - d6;
        let w = if denom != 0.0 { d2 / denom } else { 0.0 };
        let pt = [a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]];
        return (pt, [1.0 - w, 0.0, w]);
    }

    let va = d3 * d6 - d5 * d4;
    let d4_d3 = d4 - d3;
    let d5_d6 = d5 - d6;
    if va <= 0.0 && d4_d3 >= 0.0 && d5_d6 >= 0.0 {
        let denom = d4_d3 + d5_d6;
        let w = if denom != 0.0 { d4_d3 / denom } else { 0.0 };
        let bc = sub(c, b);
        let pt = [b[0] + w * bc[0], b[1] + w * bc[1], b[2] + w * bc[2]];
        return (pt, [0.0, 1.0 - w, w]);
    }

    let denom = va + vb + vc;
    if denom == 0.0 {
        return (*a, [1.0, 0.0, 0.0]);
    }
    let v = vb / denom;
    let w = vc / denom;
    let u = 1.0 - v - w;
    let pt = [
        a[0] + v * ab[0] + w * ac[0],
        a[1] + v * ab[1] + w * ac[1],
        a[2] + v * ab[2] + w * ac[2],
    ];
    (pt, [u, v, w])
}

#[test]
pub fn test_nearest_to_point3() {
    use rand::RngExt;
    use rand::SeedableRng;
    let mut reng = rand_chacha::ChaChaRng::seed_from_u64(0);
    for _ in 0..100 {
        let p0: [f64; 3] = std::array::from_fn(|_| reng.random());
        let p1: [f64; 3] = std::array::from_fn(|_| reng.random());
        let p2: [f64; 3] = std::array::from_fn(|_| reng.random());
        let q: [f64; 3] = std::array::from_fn(|_| reng.random());
        let a = nearest_to_point3(&p0, &p1, &p2, &q);
        let b = nearest_to_point3_fast(&p0, &p1, &p2, &q);
        let diff_pos = crate::edge3::length(&a.0, &b.0);
        assert!(diff_pos < 1.0e-15);
        let diff_r0 = (a.1 - b.1[0]).abs();
        assert!(diff_r0 < 1.0e-15);
        let diff_r1 = (a.2 - b.1[1]).abs();
        assert!(diff_r1 < 1.0e-15);
    }
}

pub fn nearest_to_origin3<T>(q0: &[T; 3], q1: &[T; 3], q2: &[T; 3]) -> ([T; 3], T, T, T)
where
    T: num_traits::Float + std::fmt::Debug,
{
    let origin = &[T::zero(); 3];
    let (p, bc0, bc1) = nearest_to_point3(q0, q1, q2, origin);
    let bc2 = T::one() - bc0 - bc1;
    (p, bc0, bc1, bc2)
}

pub fn squared_distance_against_point(
    v0: &[f64; 3],
    v1: &[f64; 3],
    v2: &[f64; 3],
    p: &[f64; 3],
) -> f64 {
    use crate::vec3::{dot, sub};
    let (closest, _) = nearest_to_point3_fast(v0, v1, v2, p);
    let d = sub(p, &closest);
    dot(&d, &d)
}

pub fn tri_edge_distance_sq(t: &[[f64; 3]; 3], e: &[[f64; 3]; 2], threshold_sq: f64) -> f64 {
    let mut min_sq = f64::INFINITY;
    // Edge endpoints to triangle (2)
    for k in 0..2 {
        let d = squared_distance_against_point(&t[0], &t[1], &t[2], &e[k]);
        if d < min_sq {
            min_sq = d;
            if min_sq < threshold_sq {
                return min_sq;
            }
        }
    }
    // Triangle vertices to edge (3)
    for k in 0..3 {
        let d = crate::edge3::squared_distance_against_point(&e[0], &e[1], &t[k]);
        if d < min_sq {
            min_sq = d;
            if min_sq < threshold_sq {
                return min_sq;
            }
        }
    }
    // Triangle edges to edge (3)
    let edges = [(0usize, 1usize), (1, 2), (2, 0)];
    for ek in 0..3 {
        let (a0, a1) = (t[edges[ek].0], t[edges[ek].1]);
        let d = crate::edge3::squared_distance_against_edge(&a0, &a1, &e[0], &e[1]);
        if d < min_sq {
            min_sq = d;
            if min_sq < threshold_sq {
                return min_sq;
            }
        }
    }
    min_sq
}

// below: intersection

/// # Returns
/// position and the barycentric coordinate
pub fn intersection_plane_of_tri3_against_line<T>(
    q0: &[T; 3],
    q1: &[T; 3],
    q2: &[T; 3],
    src: &[T; 3],
    dir: &[T; 3],
) -> ([T; 3], [T; 3])
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let mut r0 = crate::tet::volume(src, &src.add(dir), q1, q2);
    let mut r1 = crate::tet::volume(src, &src.add(dir), q2, q0);
    let mut r2 = crate::tet::volume(src, &src.add(dir), q0, q1);
    let v012 = r0 + r1 + r2;
    let v012_inv = T::one() / v012;
    r0 = r0 * v012_inv;
    r1 = r1 * v012_inv;
    r2 = r2 * v012_inv;
    let p0 = crate::vec3::add_three(&q0.scale(r0), &q1.scale(r1), &q2.scale(r2));
    (p0, [r0, r1, r2])
}

/// Möller–Trumbore ray-triangle intersection algorithm
///
/// <https://en.wikipedia.org/wiki/M%C3%B6ller%E2%80%93Trumbore_intersection_algorithm>
/// <https://www.scratchapixel.com/lessons/3d-basic-rendering/ray-tracing-rendering-a-triangle/moller-trumbore-ray-triangle-intersection>
pub fn intersection_against_line<T>(
    p0: &[T; 3],
    p1: &[T; 3],
    p2: &[T; 3],
    ray_org: &[T; 3],
    ray_dir: &[T; 3],
) -> Option<(T, [T; 3])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let edge1 = p1.sub(p0);
    let edge2 = p2.sub(p0);
    let pvec = ray_dir.cross(&edge2);
    let det = edge1.dot(&pvec);
    if det == T::zero() {
        return None;
    }
    let invdet = T::one() / det;
    let tvec = ray_org.sub(p0);
    let u = invdet * tvec.dot(&pvec);
    if u < T::zero() || u > T::one() {
        return None;
    }
    let qvec = tvec.cross(&edge1);
    let v = invdet * ray_dir.dot(&qvec);
    if v < T::zero() || u + v > T::one() {
        return None;
    }
    // At this stage we can compute t to find out where the intersection point is on the line.
    let t = invdet * edge2.dot(&qvec);
    Some((t, [T::one() - u - v, u, v]))
}

/// ray triangle intersection.
/// * `dir` - any nonzero vector (not necessary to be a unit vector)
/// * `t` - ratio of `dir` vector from
/// * `u` - barycentric coordinate
/// * `v` - barycentric coordinate
///
/// `org + t * dir = (1 - u - v) * p0 + u * p1 + v * p2`
#[allow(clippy::too_many_arguments)]
#[allow(clippy::type_complexity)]
pub fn intersection_against_line_bwd_wrt_tri<Real>(
    p0: &[Real; 3],
    p1: &[Real; 3],
    p2: &[Real; 3],
    org: &[Real; 3],
    dir: &[Real; 3],
    d_t: Real,
    d_u: Real,
    d_v: Real,
) -> (Real, Real, Real, [Real; 3], [Real; 3], [Real; 3])
where
    Real: num_traits::Float,
{
    use crate::vec3::Vec3;
    let e1 = p0.sub(p1);
    let e2 = p2.sub(p0);
    let n = e1.cross(&e2);
    let n_dot_dir = n.dot(dir);
    let inv_det = Real::one() / n_dot_dir;
    let c = p0.sub(org);
    let n_dot_c = n.dot(&c);
    let t = inv_det * n_dot_c;
    let r = dir.cross(&c);
    let r_dot_e2 = r.dot(&e2);
    let u = inv_det * r_dot_e2;
    let r_dot_e1 = r.dot(&e1);
    let v = inv_det * r_dot_e1;
    // --------------
    // below: bwd
    let d_n_dot_c = d_t * inv_det;
    let d_r_dot_e2 = d_u * inv_det;
    let d_r_dot_e1 = d_v * inv_det;
    let d_inv_det = d_t * n_dot_c + d_u * r_dot_e2 + d_v * r_dot_e1;
    //
    let mut d_n = c.scale(d_n_dot_c);
    let mut d_c = n.scale(d_n_dot_c);
    let mut d_e2 = r.scale(d_r_dot_e2);
    let mut d_e1 = r.scale(d_r_dot_e1);
    let d_r = e2.scale(d_r_dot_e2).add(&e1.scale(d_r_dot_e1));
    //
    let d_n_dot_dir = -d_inv_det / n_dot_dir / n_dot_dir;
    d_n.add_in_place(&dir.scale(d_n_dot_dir));
    d_c.add_in_place(&d_r.cross(dir));
    d_e2.add_in_place(&d_n.cross(&e1));
    d_e1.add_in_place(&e2.cross(&d_n));
    //
    let d_p0 = d_e1.sub(&d_e2).add(&d_c);
    let d_p1 = d_e1.scale(-Real::one());
    let d_p2 = d_e2;
    (t, u, v, d_p0, d_p1, d_p2)
}

#[test]
fn test_dw_ray_triangle_intersection() {
    use crate::vec3::Vec3;
    type Real = f64;
    let p0: [[Real; 3]; 3] = [[-13., -5., 8.], [14., -5., 8.], [1., 3., -3.]];

    let origin = [8., 11., 10.];
    let dir = [1., 0., 2.].sub(&origin);
    // d_t, d_u, d_u are back-propagated from the loss
    let d_t = 0.7;
    let d_u = 1.3;
    let d_v = 1.1;

    let (t0, u0, v0, d_p0, d_p1, d_p2) =
        intersection_against_line_bwd_wrt_tri(&p0[0], &p0[1], &p0[2], &origin, &dir, d_t, d_u, d_v);
    {
        let (t1, bc1) = intersection_against_line(&p0[0], &p0[1], &p0[2], &origin, &dir).unwrap();
        assert!((t0 - t1).abs() < 1.0e-5);
        let qa = position_from_barycentric_coords(&p0[0], &p0[1], &p0[2], &bc1);
        use crate::vec3::Vec3;
        let qb = dir.scale(t1).add(&origin);
        assert!(bc1[0] > 0. && bc1[1] > 0. && bc1[2] > 0.);
        assert!(qa.sub(&qb).norm() < 1.0e-13);
    }

    let ha = p0[0]
        .scale(1. - u0 - v0)
        .add(&p0[1].scale(u0))
        .add(&p0[2].scale(v0));
    assert!(crate::tet::volume(&p0[0], &p0[1], &p0[2], &ha).abs() < 1.0e-8);
    let hb = crate::vec3::axpy(t0, &dir, &origin);
    assert!(ha.sub(&hb).norm() < 1.0e-6);

    let dp = [d_p0, d_p1, d_p2];

    let eps = 1.0e-5;
    for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
        let p1 = {
            let mut p1 = p0;
            p1[i_node][i_dim] += eps;
            p1
        };
        let (t1, u1, v1, _d_p0, _d_p1, _d_p2) = intersection_against_line_bwd_wrt_tri(
            &p1[0], &p1[1], &p1[2], &origin, &dir, d_t, d_u, d_v,
        );
        let dloss = ((t1 - t0) * d_t + (u1 - u0) * d_u + (v1 - v0) * d_v) / eps;
        let dloss_analytic = dp[i_node][i_dim];
        // dbg!(dloss, dloss_analytic);
        assert!(
            (dloss - dloss_analytic).abs() < 6.0e-7,
            "{} {} {}",
            dloss_analytic,
            dloss,
            dloss - dloss_analytic
        );
    }
}

pub fn intersection_against_plane3<T>(
    p0: &[T; 3],
    p1: &[T; 3],
    p2: &[T; 3],
    q0: &[T; 3],
    nq: &[T; 3],
) -> Option<([T; 3], [T; 3])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    //
    let sec = |p0: &[T; 3], p1: &[T; 3], dp0: T, dp1: T| {
        let r1 = dp0 / (dp0 - dp1);
        let r0 = T::one() - r1;
        p0.scale(r0).add(&p1.scale(r1))
    };
    let sgn = |v: T| {
        if v == T::zero() {
            1
        } else if v < T::zero() {
            0
        } else {
            2
        }
    };
    //
    let dp0 = p0.sub(q0).dot(nq);
    let dp1 = p1.sub(q0).dot(nq);
    let dp2 = p2.sub(q0).dot(nq);
    let (sp0, sp1, sp2) = (sgn(dp0), sgn(dp1), sgn(dp2));
    if sp0 == 0 && sp1 == 0 && sp2 == 0 {
        return None;
    } // all negative side
    if sp0 == 2 && sp1 == 2 && sp2 == 2 {
        return None;
    } // all positive side
    if sp0 + sp1 + sp2 == 1 || sp0 + sp1 + sp2 == 5 {
        return None;
    } // sharing point but not intersecting
    if sp0 == 1 && sp1 == 1 && sp2 == 1 {
        return None;
    } // degenerate case inside same plane
    // intersection of the lines connecting (p0,p1),(p1,p2),(p2,p0) and the plane span by (q0,q1,q2)
    let mut ap = Vec::<[T; 3]>::with_capacity(2);
    if (sp0 == 0 && sp1 == 2) || (sp0 == 2 && sp1 == 0) {
        ap.push(sec(p0, p1, dp0, dp1));
    }
    if (sp1 == 0 && sp2 == 2) || (sp1 == 2 && sp2 == 0) {
        ap.push(sec(p1, p2, dp1, dp2));
    }
    if (sp2 == 0 && sp0 == 2) || (sp2 == 2 && sp0 == 0) {
        ap.push(sec(p2, p0, dp2, dp0));
    }
    if sp0 == 1 {
        ap.push(*p0);
    }
    if sp1 == 1 {
        ap.push(*p1);
    }
    if sp2 == 1 {
        ap.push(*p2);
    }
    assert_eq!(ap.len(), 2);
    Some((ap[0], ap[1]))
}

/// if the triangle share a point, set the point as `p0` and `q0`
pub fn intersection_against_tri3<T>(
    p0: &[T; 3],
    p1: &[T; 3],
    p2: &[T; 3],
    q0: &[T; 3],
    q1: &[T; 3],
    q2: &[T; 3],
) -> Option<([T; 3], [T; 3])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let np = normal(p0, p1, p2);
    let nq = normal(q0, q1, q2);
    let (ps, pe) = intersection_against_plane3(p0, p1, p2, q0, &nq)?;
    let (qs, qe) = intersection_against_plane3(q0, q1, q2, p0, &np)?;
    // the line direction intersection of the plane (p0,p1,p2) and the plane (q0,q1,q2)
    let vz = np.cross(&nq);
    //
    let zps = ps.dot(&vz);
    let zpe = pe.dot(&vz);
    let (ps, pe, zps, zpe) = if zps > zpe {
        (pe, ps, zpe, zps)
    } else {
        (ps, pe, zps, zpe)
    };
    assert!(zps <= zpe);
    //
    let zqs = qs.dot(&vz);
    let zqe = qe.dot(&vz);
    let (qs, qe, zqs, zqe) = if zqs > zqe {
        (qe, qs, zqe, zqs)
    } else {
        (qs, qe, zqs, zqe)
    };
    assert!(zqs <= zqe);
    //
    if zps >= zqe || zqs >= zpe {
        // the intersection does not overlap
        return None;
    } // no overlap or overlap at point
    let s = if zps < zqs { qs } else { ps };
    let e = if zpe < zqe { pe } else { qe };
    Some((s, e))
}

#[allow(unused_variables)]
/// p2q0 is shared between two tris
pub fn intersection_against_tri3_sharing_vtx<T>(
    p0: &[T; 3],
    p1: &[T; 3],
    p2q0: &[T; 3],
    q1: &[T; 3],
    q2: &[T; 3],
) -> Option<([T; 3], [T; 3])>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    {
        let (v_p, bc_p) = intersection_plane_of_tri3_against_line(p0, p1, p2q0, q1, &q2.sub(q1));
        if bc_p[0] > T::zero() && bc_p[1] > T::zero() && bc_p[2] > T::zero() {
            return Some((*p2q0, v_p));
        }
    }
    {
        let (v_q, bc_q) = intersection_plane_of_tri3_against_line(p2q0, q1, q2, p0, &p1.sub(p0));
        if bc_q[0] > T::zero() && bc_q[1] > T::zero() && bc_q[2] > T::zero() {
            return Some((*p2q0, v_q));
        }
    }
    None
}

// above: intersection
// -------------------------

#[derive(Debug, Copy, Clone)]
pub struct Tri3<'a, Real> {
    pub p0: &'a [Real; 3],
    pub p1: &'a [Real; 3],
    pub p2: &'a [Real; 3],
}

impl<Real> Tri3<'_, Real>
where
    Real: num_traits::Float,
{
    pub fn intersection_against_ray(
        &self,
        ray_org: &[Real; 3],
        ray_dir: &[Real; 3],
    ) -> Option<(Real, [Real; 3])> {
        intersection_against_line(self.p0, self.p1, self.p2, ray_org, ray_dir)
            .filter(|(t, _bc)| *t >= Real::zero())
    }

    pub fn intersection_against_line(
        &self,
        line_org: &[Real; 3],
        line_dir: &[Real; 3],
    ) -> Option<(Real, [Real; 3])> {
        intersection_against_line(self.p0, self.p1, self.p2, line_org, line_dir)
    }

    /// area
    pub fn area(&self) -> Real {
        area(self.p0, self.p1, self.p2)
    }

    /// the center of gravity
    pub fn cog(&self) -> [Real; 3] {
        let one = Real::one();
        let one3rd = one / (one + one + one);
        [
            (self.p0[0] + self.p1[0] + self.p2[0]) * one3rd,
            (self.p0[1] + self.p1[1] + self.p2[1]) * one3rd,
            (self.p0[2] + self.p1[2] + self.p2[2]) * one3rd,
        ]
    }

    /// norml vector. This normal not normalized. The length of the vector is equal to double of area
    pub fn normal(&self) -> [Real; 3] {
        normal(self.p0, self.p1, self.p2)
    }

    /// unit normal
    pub fn unit_normal(&self) -> [Real; 3] {
        let n = normal(self.p0, self.p1, self.p2);
        use crate::vec3::Vec3;
        n.normalize()
    }

    /// Position from the barycentric coordinates.
    /// `r0` is the weight of `p01`, `r1` is the weight of `p1`
    pub fn position_from_barycentric_coordinates(&self, r0: Real, r1: Real) -> [Real; 3] {
        let r2 = Real::one() - r0 - r1;
        [
            r0 * self.p0[0] + r1 * self.p1[0] + r2 * self.p2[0],
            r0 * self.p0[1] + r1 * self.p1[1] + r2 * self.p2[1],
            r0 * self.p0[2] + r1 * self.p1[2] + r2 * self.p2[2],
        ]
    }
}

/// Contribution of a triangle to the (unnormalized) 3D mean value coordinates at the point `q`.
///
/// Summing the weights over a closed triangle mesh and normalizing them gives the mean value
/// coordinates. The weights are positive if `q` is behind the triangle, and negative if `q` is
/// in front of it. They are zero if `q` is on the plane of the triangle but outside the triangle.
/// Returns `None` if `q` is on the triangle (including its boundary), where the weights diverge.
///
/// This is a port of `MeanValueCoordinate_Triangle` in delfem2, based on
/// Tao Ju, Scott Schaefer, and Joe Warren. 2005.
/// "Mean value coordinates for closed triangular meshes". ACM Trans. Graph. 24, 3, 561-566.
/// The weights are computed from the mean vector (the integral of the unit normal over the
/// spherical triangle) instead of the dihedral angles to reduce the cancellation.
pub fn mean_value_weights<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3], q: &[T; 3]) -> Option<[T; 3]>
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    let (zero, one) = (T::zero(), T::one());
    let half = one / (one + one);
    let eps = T::from(16).unwrap() * T::epsilon();
    let v = [p0.sub(q), p1.sub(q), p2.sub(q)];
    let dist = v.map(|v| v.norm());
    if dist.iter().any(|d| d.is_zero()) {
        return None; // on a vertex
    }
    // triangle projected on the unit sphere around `q`
    let u: [[T; 3]; 3] = std::array::from_fn(|i| v[i].scale(one / dist[i]));
    let mut denom = one;
    let mut mean = [zero; 3];
    let mut crosses = [[zero; 3]; 3];
    for i in 0..3 {
        let (u1, u2) = (&u[(i + 1) % 3], &u[(i + 2) % 3]);
        let cross = u1.cross(u2);
        let (sin, cos) = (cross.norm(), u1.dot(u2));
        if sin <= eps && cos < zero {
            return None; // on an edge
        }
        let theta_over_sin = if sin.is_zero() {
            one
        } else {
            sin.atan2(cos) / sin
        };
        mean.add_in_place(&cross.scale(theta_over_sin * half));
        denom = denom + cos;
        crosses[i] = cross;
    }
    // the solid angle of the triangle is `2 * atan2(det, denom)`
    let det = u[0].dot(&crosses[0]);
    if denom > zero {
        // Both the weights and `det` approach zero on the plane outside the triangle.
        // Below this threshold the rounding error is larger than the weights.
        if det.abs() <= T::epsilon().sqrt() * denom {
            return Some([zero; 3]);
        }
    } else if det.abs() <= eps {
        return None; // inside the triangle
    }
    Some(std::array::from_fn(|i| {
        crosses[i].dot(&mean) / (dist[i] * det)
    }))
}

#[test]
fn test_mean_value_weights() {
    use crate::vec3::Vec3;
    let (p0, p1, p2) = ([0.1f64, 0.2, 0.3], [1.3, 0.1, 0.2], [0.4, 1.1, 0.5]);
    let nrm = normal(&p0, &p1, &p2).normalize();
    let at = |r0: f64, r1: f64, h: f64| {
        position_from_barycentric_coords(&p0, &p1, &p2, &[r0, r1, 1. - r0 - r1]).add(&nrm.scale(h))
    };
    for (r0, r1, h) in [
        (0.3, 0.3, -0.5),
        (0.3, 0.3, 0.5),
        (0.2, 0.7, -0.01),
        (1.5, 0.3, -0.2),
        (-0.5, 0.3, 0.1),
    ] {
        let q = at(r0, r1, h);
        let w = mean_value_weights(&p0, &p1, &p2, &q).unwrap();
        // formula in the paper using the dihedral angles
        let u = [p0, p1, p2].map(|p| p.sub(&q).normalize());
        let d = [p0, p1, p2].map(|p| p.sub(&q).norm());
        let t: [f64; 3] =
            std::array::from_fn(|i| 2. * (u[(i + 1) % 3].sub(&u[(i + 2) % 3]).norm() * 0.5).asin());
        let hh = (t[0] + t[1] + t[2]) * 0.5;
        let c: [f64; 3] = std::array::from_fn(|i| {
            2. * hh.sin() * (hh - t[i]).sin() / (t[(i + 1) % 3].sin() * t[(i + 2) % 3].sin()) - 1.
        });
        let sign = u[0].dot(&u[1].cross(&u[2])).signum();
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            // delfem2 omits the factor 1/2
            let w1 = 0.5 * (t[i] - c[k] * t[j] - c[j] * t[k])
                / (d[i] * t[j].sin() * sign * (1. - c[k] * c[k]).sqrt());
            assert!((w[i] - w1).abs() < 1.0e-8 * (1. + w1.abs()), "{w:?} {w1}");
        }
        assert_eq!(h < 0., w.iter().sum::<f64>() > 0.);
    }
    // on the triangle
    assert!(mean_value_weights(&p0, &p1, &p2, &p1).is_none());
    assert!(mean_value_weights(&p0, &p1, &p2, &at(0.3, 0.7, 0.)).is_none());
    assert!(mean_value_weights(&p0, &p1, &p2, &at(0.2, 0.3, 0.)).is_none());
    // on the plane outside the triangle
    for (r0, r1) in [(1.5, 0.3), (-0.2, 0.6), (2.0, -1.0)] {
        let w = mean_value_weights(&p0, &p1, &p2, &at(r0, r1, 0.)).unwrap();
        assert_eq!(w, [0.; 3]);
    }
    // near the triangle, the ratio of the weights approaches the barycentric coordinates
    let w = mean_value_weights(&p0, &p1, &p2, &at(0.2, 0.3, -1.0e-9)).unwrap();
    let sum: f64 = w.iter().sum();
    assert!((w[0] / sum - 0.2).abs() < 1.0e-6);
    assert!((w[1] / sum - 0.3).abs() < 1.0e-6);
}

/// Circumcenter of a triangle in 3D (the center of the circle through the three
/// vertices, lying on the plane of the triangle).
pub fn circumcenter<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> [T; 3]
where
    T: num_traits::Float,
{
    use crate::vec3::Vec3;
    // barycentric weights a_i * (a_j + a_k - a_i), where a_i is the squared length
    // of the edge opposite to the vertex i
    let a0 = p1.sub(p2).squared_norm();
    let a1 = p2.sub(p0).squared_norm();
    let a2 = p0.sub(p1).squared_norm();
    let b0 = a0 * (a1 + a2 - a0);
    let b1 = a1 * (a0 + a2 - a1);
    let b2 = a2 * (a0 + a1 - a2);
    let sum = T::one() / (b0 + b1 + b2);
    let (c0, c1, c2) = (b0 * sum, b1 * sum, b2 * sum);
    std::array::from_fn(|i| p0[i] * c0 + p1[i] * c1 + p2[i] * c2)
}

#[test]
fn test_circumcenter() {
    use crate::vec3::Vec3;
    let p0 = [1.3f64, 2.1, -0.4];
    let p1 = [3.2, 2.1, 0.7];
    let p2 = [1.5, 2.5, 1.9];
    let cc = circumcenter(&p0, &p1, &p2);
    let d0 = cc.sub(&p0).norm();
    assert!((cc.sub(&p1).norm() - d0).abs() < 1.0e-10);
    assert!((cc.sub(&p2).norm() - d0).abs() < 1.0e-10);
    // on the plane of the triangle
    let n = p1.sub(&p0).cross(&p2.sub(&p0));
    assert!(cc.sub(&p0).dot(&n).abs() < 1.0e-10);
    // agrees with the 2D version for a triangle on the z = 0 plane
    let q = [[1.3f64, 2.1], [3.2, 2.1], [1.5, 2.5]];
    let cc2 = crate::tri2::circumcenter(&q[0], &q[1], &q[2]);
    let cc3 = circumcenter(
        &[q[0][0], q[0][1], 0.],
        &[q[1][0], q[1][1], 0.],
        &[q[2][0], q[2][1], 0.],
    );
    assert!((cc3[0] - cc2[0]).abs() < 1.0e-10 && (cc3[1] - cc2[1]).abs() < 1.0e-10);
    assert_eq!(cc3[2], 0.);
}

/// MIPS (Most Isometric Parametrizations) energy and its 1st and 2nd derivatives
///
/// The energy is `A * (s0 / s1 + s1 / s0) * (s0 * s1 + 1 / (s0 * s1))`, where `s0` and `s1` are
/// the principal stretches and `A` is the undeformed area. This takes the minimum `4 * A`
/// for the isometric deformation, and becomes infinite when the deformed triangle is degenerate.
///
/// This is based on `WdWddW_MIPS` in delfem2, but the energy is different: the conformal part in
/// delfem2 is not divided by the deformed area, so its minimum is not the isometric deformation.
///
/// * `p_ini` - undeformed vertex positions
/// * `p_def` - deformed vertex positions
///
/// # return
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient w.r.t. `p_def`
/// * `ddw[i_node][j_node]` - hessian w.r.t. `p_def` (column-major 3x3 matrix)
#[allow(clippy::type_complexity)]
pub fn wdwddw_mips<T>(
    p_ini: &[[T; 3]; 3],
    p_def: &[[T; 3]; 3],
) -> (T, [[T; 3]; 3], [[[T; 9]; 3]; 3])
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::{add_in_place_scaled_outer_product, from_vec3_to_skew_mat};
    use crate::vec3::Vec3;
    let zero = T::zero();
    let one = T::one();
    let two = one + one;
    let half = one / two;
    let four = two + two;
    // edge vector opposite to each vertex
    let opposite_edges = |p: &[[T; 3]; 3]| [p[2].sub(&p[1]), p[0].sub(&p[2]), p[1].sub(&p[0])];
    let area_ini = area(&p_ini[0], &p_ini[1], &p_ini[2]);
    let sqlen_ini = opposite_edges(p_ini).map(|e| e.squared_norm());
    let e = opposite_edges(p_def);
    let n = normal(&p_def[0], &p_def[1], &p_def[2]);
    let area_def = n.norm() * half;

    // conformal part: `ec = 0.5 * sum_ij t[i][j] * p_def[i].dot(p_def[j])`
    let t: [[T; 3]; 3] = {
        let [l0, l1, l2] = sqlen_ini;
        let tmp = one / (four * area_ini);
        let t01 = (l2 - l0 - l1) * tmp;
        let t02 = (l1 - l2 - l0) * tmp;
        let t12 = (l0 - l1 - l2) * tmp;
        [
            [two * l0 * tmp, t01, t02],
            [t01, two * l1 * tmp, t12],
            [t02, t12, two * l2 * tmp],
        ]
    };
    // The coordinates are taken from `p_def[0]` to reduce the cancellation, as `sum_j t[i][j] = 0`
    let q = p_def.map(|p| p.sub(&p_def[0]));
    let dec = t.map(|ti| crate::vec3::add(&q[1].scale(ti[1]), &q[2].scale(ti[2])));
    let ec = (dec[1].dot(&q[1]) + dec[2].dot(&q[2])) * half;

    // The energy is `ec * ea`, where `ec = area_ini * (s0^2 + s1^2)` and
    // `ea = (area_ini / area_def) * (area_ini / area_def + area_def / area_ini)`
    let sqratio = (area_ini / area_def).powi(2);
    let ea = one + sqratio;
    let dea = -two * sqratio / area_def;
    let ddea = (four + two) * sqratio / (area_def * area_def);

    // derivative of `area_def`
    let darea = e.map(|ei| n.cross(&ei).scale(one / (four * area_def)));

    let w = ec * ea;
    let dw = std::array::from_fn(|i| darea[i].scale(ec * dea).add(&dec[i].scale(ea)));
    let skew_n = from_vec3_to_skew_mat(&n);
    let mut ddw = [[[zero; 9]; 3]; 3];
    for (i, j) in itertools::iproduct!(0..3, 0..3) {
        let m = &mut ddw[i][j];
        // coefficient of the hessian of the area
        let c = ec * dea / (four * area_def);
        let diag = c * e[i].dot(&e[j]) + ea * t[i][j];
        m[0] = diag;
        m[4] = diag;
        m[8] = diag;
        add_in_place_scaled_outer_product(m, -c, &e[j], &e[i]);
        if i != j {
            let sign = if j == (i + 1) % 3 { -one } else { one };
            for k in 0..9 {
                m[k] = m[k] + sign * c * skew_n[k];
            }
        }
        add_in_place_scaled_outer_product(m, ec * ddea - four * c, &darea[i], &darea[j]);
        add_in_place_scaled_outer_product(m, dea, &darea[i], &dec[j]);
        add_in_place_scaled_outer_product(m, dea, &dec[i], &darea[j]);
    }
    (w, dw, ddw)
}

#[test]
fn test_wdwddw_mips() {
    use crate::vec3::Vec3;
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    let mut sample_tri = || -> [[f64; 3]; 3] {
        loop {
            let p: [[f64; 3]; 3] = std::array::from_fn(|_| crate::vec3::sample_unit_cube(&mut rng));
            let l = [p[0].sub(&p[1]), p[1].sub(&p[2]), p[2].sub(&p[0])].map(|e| e.norm());
            if l.iter().all(|&l| l > 0.1) && area(&p[0], &p[1], &p[2]) > 0.05 {
                return p;
            }
        }
    };
    let rot = crate::vec3_axisangle::to_mat3(&[0.3, 1.0, 0.5]);
    let eps = 1.0e-5;
    let assert_close = |num: f64, ana: f64| {
        assert!(
            (num - ana).abs() < 1.0e-4 * (1.0 + ana.abs()),
            "{num} {ana}"
        );
    };
    for _itr in 0..100 {
        let p_ini = sample_tri();
        let area_ini = area(&p_ini[0], &p_ini[1], &p_ini[2]);
        // isometric deformation gives the minimum
        let p_rot = p_ini.map(|p| crate::mat3_col_major::mult_vec(&rot, &p));
        let (w, dw, _) = wdwddw_mips(&p_ini, &p_rot);
        assert!((w - 4. * area_ini).abs() < 1.0e-10);
        assert!(dw.iter().all(|v| v.norm() < 1.0e-10));
        for scale in [0.5, 0.9, 1.1, 2.0] {
            let (w, _, _) = wdwddw_mips(&p_ini, &p_rot.map(|p| p.scale(scale)));
            let w_ana = 2. * area_ini * (scale.powi(2) + 1. / scale.powi(2));
            assert!((w - w_ana).abs() < 1.0e-10);
        }
        let p_general = sample_tri();
        assert!(wdwddw_mips(&p_ini, &p_general).0 > 4. * area_ini);
        for p_def in [p_rot, p_general] {
            let (w0, dw0, ddw0) = wdwddw_mips(&p_ini, &p_def);
            {
                // compare with the definition using cotangents
                let sq = |a: &[f64; 3], b: &[f64; 3]| a.sub(b).squared_norm();
                let cots = cot(&p_def[0], &p_def[1], &p_def[2]);
                let area_def = area(&p_def[0], &p_def[1], &p_def[2]);
                let ec = (cots[0] * sq(&p_ini[1], &p_ini[2])
                    + cots[1] * sq(&p_ini[2], &p_ini[0])
                    + cots[2] * sq(&p_ini[0], &p_ini[1]))
                    / 2.;
                let ea = area_ini / area_def + area_def / area_ini;
                assert!((w0 - ec * ea).abs() < 1.0e-10 * (1. + w0));
            }
            for (j_node, j_dim) in itertools::iproduct!(0..3, 0..3) {
                let (mut pp, mut pm) = (p_def, p_def);
                pp[j_node][j_dim] += eps;
                pm[j_node][j_dim] -= eps;
                let (wp, dwp, _) = wdwddw_mips(&p_ini, &pp);
                let (wm, dwm, _) = wdwddw_mips(&p_ini, &pm);
                assert_close((wp - wm) / (2. * eps), dw0[j_node][j_dim]);
                for (i_node, i_dim) in itertools::iproduct!(0..3, 0..3) {
                    let num = (dwp[i_node][i_dim] - dwm[i_node][i_dim]) / (2. * eps);
                    assert_close(num, ddw0[i_node][j_node][i_dim + 3 * j_dim]);
                }
            }
        }
    }
}

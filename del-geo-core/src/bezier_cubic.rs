//! methods for cubic Bezier curve

use num_traits::AsPrimitive;

pub struct ControlPoints<'a, Real, const N: usize> {
    pub p0: &'a [Real; N],
    pub p1: &'a [Real; N],
    pub p2: &'a [Real; N],
    pub p3: &'a [Real; N],
}

pub fn eval<Real, const N: usize>(
    p0: &[Real; N],
    p1: &[Real; N],
    p2: &[Real; N],
    p3: &[Real; N],
    t0: Real,
) -> [Real; N]
where
    Real: num_traits::Float,
{
    let one = Real::one();
    let three = one + one + one;
    let t1 = one - t0;
    use crate::vecn::VecN;
    crate::vecn::add_four(
        &p0.scale(t1 * t1 * t1),
        &p1.scale(three * t0 * t1 * t1),
        &p2.scale(three * t0 * t0 * t1),
        &p3.scale(t0 * t0 * t0),
    )
}

/// derivative of the position with respect to the parameter `t0` (i.e., unnormalized tangent)
pub fn eval_derivative<Real, const N: usize>(
    p0: &[Real; N],
    p1: &[Real; N],
    p2: &[Real; N],
    p3: &[Real; N],
    t0: Real,
) -> [Real; N]
where
    Real: num_traits::Float,
{
    let one = Real::one();
    let two = one + one;
    let three = two + one;
    let t1 = one - t0;
    use crate::vecn::VecN;
    crate::vecn::add_four(
        &p0.scale(-three * t1 * t1),
        &p1.scale(three * t1 * (t1 - two * t0)),
        &p2.scale(three * t0 * (two * t1 - t0)),
        &p3.scale(three * t0 * t0),
    )
}

/// split the curve at the parameter `t0` into two cubic Bezier curves (de Casteljau's algorithm)
/// # Return
/// control points of the curves for the parameter ranges `[0, t0]` and `[t0, 1]`.
/// The last point of the first curve is identical to the first point of the second curve.
pub fn split<Real, const N: usize>(
    p0: &[Real; N],
    p1: &[Real; N],
    p2: &[Real; N],
    p3: &[Real; N],
    t0: Real,
) -> ([[Real; N]; 4], [[Real; N]; 4])
where
    Real: num_traits::Float,
{
    use crate::vecn::VecN;
    let lerp = |a: &[Real; N], b: &[Real; N]| a.scale(Real::one() - t0).add(&b.scale(t0));
    let p01 = lerp(p0, p1);
    let p12 = lerp(p1, p2);
    let p23 = lerp(p2, p3);
    let p012 = lerp(&p01, &p12);
    let p123 = lerp(&p12, &p23);
    let p0123 = lerp(&p012, &p123);
    ([*p0, p01, p012, p0123], [p0123, p123, p23, *p3])
}

/// How many times the curve should be recursively split in half
/// until the distance between each piece and its chord gets smaller than `tolerance`.
/// The return value is at most 10.
pub fn subdivision_depth<Real, const N: usize>(
    p0: &[Real; N],
    p1: &[Real; N],
    p2: &[Real; N],
    p3: &[Real; N],
    tolerance: Real,
) -> usize
where
    Real: num_traits::Float,
{
    use crate::vecn::VecN;
    const MAX_DEPTH: usize = 10;
    let two = Real::one() + Real::one();
    let second_difference = |a: &[Real; N], b: &[Real; N], c: &[Real; N]| {
        crate::vecn::add_three(a, &b.scale(-two), c).norm()
    };
    // the second derivative is at most six times the second difference, and
    // the distance to the chord is at most 1/8 of the second derivative.
    let dist = second_difference(p0, p1, p2).max(second_difference(p1, p2, p3))
        * Real::from(0.75).unwrap();
    if dist <= tolerance {
        return 0;
    }
    // the distance gets 1/4 by splitting the curve in half
    let depth = ((dist / tolerance).log2() / two).ceil();
    depth.to_usize().unwrap_or(MAX_DEPTH).min(MAX_DEPTH)
}

pub fn sample_uniform_param<Real, const N: usize>(
    ndiv: usize,
    p0: &[Real; N],
    p1: &[Real; N],
    p2: &[Real; N],
    p3: &[Real; N],
    is_include_endpoint_start: bool,
    is_include_endpoint_end: bool,
) -> Vec<[Real; N]>
where
    Real: Copy + 'static + num_traits::Float,
    usize: AsPrimitive<Real>,
{
    let mut ret: Vec<[Real; N]> = vec![];
    if is_include_endpoint_start {
        ret.push(*p0);
    }
    for idiv in 1..ndiv {
        let t0: Real = idiv.as_() / ndiv.as_();
        let p0 = eval(p0, p1, p2, p3, t0);
        ret.push(p0);
    }
    if is_include_endpoint_end {
        ret.push(*p3);
    }
    ret
}

pub fn arclength_from_vtx2vecn<T, const N: usize>(vtxs: &[[T; N]]) -> T
where
    T: num_traits::Float,
{
    use crate::vecn::VecN;
    if vtxs.len() < 2 {
        return T::zero();
    }
    let mut len: T = T::zero();
    for ip0 in 0..vtxs.len() - 1 {
        len = len + vtxs[ip0].sub(&vtxs[ip0 + 1]).norm();
    }
    len
}
pub fn sample_uniform_length<Real, const N: usize>(
    cps: ControlPoints<Real, N>,
    target_edge_length: Real,
    is_include_endpoint_start: bool,
    is_include_endpoint_end: bool,
    ndiv_sample: usize,
) -> Vec<[Real; N]>
where
    Real: 'static + num_traits::Float + AsPrimitive<usize> + std::fmt::Debug + std::fmt::Display,
    usize: AsPrimitive<Real>,
    f64: AsPrimitive<Real>,
{
    use crate::vecn::VecN;
    let mut ret: Vec<[Real; N]> = vec![];
    if is_include_endpoint_start {
        ret.push(*cps.p0);
    }
    let ps = sample_uniform_param(ndiv_sample, cps.p0, cps.p1, cps.p2, cps.p3, true, true);
    assert_eq!(ps.len(), ndiv_sample + 1);
    let len = arclength_from_vtx2vecn(&ps);
    let ndiv_out: usize = (len / target_edge_length).ceil().as_();
    let elen: Real = len / ndiv_out.as_();
    // dbg!(len, ndiv_out, elen, target_edge_length);
    let mut len_to_go = elen;
    let mut traveled_len_in_edge = Real::zero();
    let mut i_div = 0;
    loop {
        if is_include_endpoint_start {
            if ret.len() == ndiv_out {
                break;
            }
        } else if ret.len() == ndiv_out - 1 {
            break;
        }
        if i_div == ps.len() - 1 {
            break;
        }
        let len_edge = ps[i_div + 1].sub(&ps[i_div]).norm();
        // println!("{} {} {} {} {}", i_div, len_to_go, traveled_len_in_edge, elen, len_edge);
        assert!(len_edge > traveled_len_in_edge);
        if len_edge - traveled_len_in_edge >= len_to_go {
            // there is a sampled point in this edge
            (traveled_len_in_edge, len_to_go) = (traveled_len_in_edge + len_to_go, elen);
            {
                // output point
                let r0 = traveled_len_in_edge / len_edge;
                assert!(r0 >= Real::zero() && r0 <= Real::one(), "{}", r0);
                let t = (i_div.as_() + r0) / ndiv_sample.as_();
                assert!(
                    t < Real::one(),
                    "t={t} idiv={i_div} ndiv_sample={ndiv_sample} r0={r0}"
                );
                assert!(t > Real::zero(), "t={t}");
                let q = eval(cps.p0, cps.p1, cps.p2, cps.p3, t);
                ret.push(q);
            }
        } else {
            // move next edge
            len_to_go = len_to_go - (len_edge - traveled_len_in_edge);
            traveled_len_in_edge = Real::zero();
            i_div += 1;
        }
    }
    if is_include_endpoint_end {
        ret.push(*cps.p3);
    }
    ret
}

#[test]
fn test() {
    use crate::vec2::Vec2;
    let p0 = [0.1f32, 0.2];
    let p1 = [0.4, 0.3];
    let p2 = [1.1, 1.3];
    let p3 = [1.3, 0.8];
    let elen_trg = 0.1;
    let ps = sample_uniform_length(
        ControlPoints {
            p0: &p0,
            p1: &p1,
            p2: &p2,
            p3: &p3,
        },
        elen_trg,
        true,
        true,
        30,
    );
    for ip in 0..ps.len() - 1 {
        let q0 = ps[ip];
        let q1 = ps[ip + 1];
        let elen = q0.sub(&q1).norm();
        let dev = (elen - elen_trg).abs();
        // println!("{} {}", ip, dev);
        assert!(dev < 0.007, "{}", dev);
    }
}

#[test]
fn test_eval_derivative() {
    use crate::vec3::Vec3;
    let p0 = [0.1f64, 0.2, -0.3];
    let p1 = [0.4, 0.3, 0.5];
    let p2 = [1.1, 1.3, 0.2];
    let p3 = [1.3, 0.8, -0.7];
    let eps = 1.0e-5;
    for i in 0..=10 {
        let t = i as f64 / 10.;
        let dpdt = eval_derivative(&p0, &p1, &p2, &p3, t);
        let q0 = eval(&p0, &p1, &p2, &p3, t - eps);
        let q1 = eval(&p0, &p1, &p2, &p3, t + eps);
        let dpdt_diff = q1.sub(&q0).scale(0.5 / eps);
        assert!(
            dpdt.sub(&dpdt_diff).norm() < 1.0e-8,
            "{dpdt:?} {dpdt_diff:?}"
        );
    }
}

#[test]
fn test_split() {
    use crate::vec3::Vec3;
    let p0 = [0.1f64, 0.2, -0.3];
    let p1 = [0.4, 0.3, 0.5];
    let p2 = [1.1, 1.3, 0.2];
    let p3 = [1.3, 0.8, -0.7];
    for t0 in [0., 0.3, 0.5, 1.] {
        let (a, b) = split(&p0, &p1, &p2, &p3, t0);
        assert_eq!((a[0], a[3], b[3]), (p0, b[0], p3));
        for i in 0..=10 {
            let s = i as f64 / 10.;
            // the split curves trace the original curve
            let qa = eval(&a[0], &a[1], &a[2], &a[3], s);
            let ra = eval(&p0, &p1, &p2, &p3, s * t0);
            assert!(qa.sub(&ra).norm() < 1.0e-12, "{qa:?} {ra:?}");
            let qb = eval(&b[0], &b[1], &b[2], &b[3], s);
            let rb = eval(&p0, &p1, &p2, &p3, t0 + s * (1. - t0));
            assert!(qb.sub(&rb).norm() < 1.0e-12, "{qb:?} {rb:?}");
        }
    }
}

#[test]
fn test_subdivision_depth() {
    use crate::vec3::Vec3;
    let cps = [[0., 0., 0.], [1., 2., 0.], [2., -1., 1.], [3., 0., 0f64]];
    for tolerance in [1.0e-1, 1.0e-2, 1.0e-3] {
        let depth = subdivision_depth(&cps[0], &cps[1], &cps[2], &cps[3], tolerance);
        let mut pieces = vec![cps];
        for _ in 0..depth {
            pieces = pieces
                .iter()
                .flat_map(|c| {
                    let (a, b) = split(&c[0], &c[1], &c[2], &c[3], 0.5);
                    [a, b]
                })
                .collect();
        }
        for c in &pieces {
            for i in 0..=10 {
                let t = i as f64 / 10.;
                let p = eval(&c[0], &c[1], &c[2], &c[3], t);
                let q = crate::edge3::lerp(&c[0], &c[3], t);
                assert!(p.sub(&q).norm() <= tolerance);
            }
        }
    }
    // straight line
    let depth = subdivision_depth(&[0., 0.], &[1., 0.], &[2., 0.], &[3., 0f64], 1.0e-3);
    assert_eq!(depth, 0);
}

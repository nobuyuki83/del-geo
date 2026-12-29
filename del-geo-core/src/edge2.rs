//! methods for 2D edge (line segment)

use num_traits::AsPrimitive;

pub fn length<T>(ps: &[T; 2], pe: &[T; 2]) -> T
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let [dx, dy] = ps.sub(pe);
    (dx * dx + dy * dy).sqrt()
}

pub fn squared_length<T>(ps: &[T; 2], pe: &[T; 2]) -> T
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let [dx, dy] = ps.sub(pe);
    dx * dx + dy * dy
}

pub fn unit_edge_vector<T>(ps: &[T; 2], pe: &[T; 2]) -> [T; 2]
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let [dx, dy] = pe.sub(ps);
    let linv: T = T::one() / (dx * dx + dy * dy).sqrt();
    [dx * linv, dy * linv]
}

/// `ratio==0` should output `p0`
pub fn position_from_ratio<T>(p0: &[T; 2], p1: &[T; 2], ratio: T) -> [T; 2]
where
    T: num_traits::Float,
{
    let one = T::one();
    [
        (one - ratio) * p0[0] + ratio * p1[0],
        (one - ratio) * p0[1] + ratio * p1[1],
    ]
}

pub fn culling_intersection<T>(
    po_s0: &[T; 2],
    po_e0: &[T; 2],
    po_s1: &[T; 2],
    po_e1: &[T; 2],
) -> bool
where
    T: num_traits::Float,
{
    let min0x = po_s0[0].min(po_e0[0]);
    let max0x = po_s0[0].max(po_e0[0]);
    let min1x = po_s1[0].min(po_e1[0]);
    let max1x = po_s1[0].max(po_e1[0]);
    let min0y = po_s0[1].min(po_e0[1]);
    let max0y = po_s0[1].max(po_e0[1]);
    let min1y = po_s1[1].min(po_e1[1]);
    let max1y = po_s1[1].max(po_e1[1]);
    let len =
        ((max0x - min0x) + (max0y - min0y) + (max1x - min1x) + (max1y - min1y)) * T::epsilon();
    if max1x + len < min0x {
        return false;
    }
    if max0x + len < min1x {
        return false;
    }
    if max1y + len < min0y {
        return false;
    }
    if max0y + len < min1y {
        return false;
    }
    true
}

///
/// * Return
///
/// Some((r0,r1)): ratio of edge
///
/// r0 * s0 + (1-r0) * e0 == r1 * s1 + (1-r1) * e1
pub fn intersection_edge2<T>(s0: &[T; 2], e0: &[T; 2], s1: &[T; 2], e1: &[T; 2]) -> Option<(T, T)>
where
    T: num_traits::Float,
{
    let area1 = crate::tri2::area(s0, e0, s1);
    let area2 = crate::tri2::area(s0, e0, e1);
    let area3 = crate::tri2::area(s1, e1, s0);
    let area4 = crate::tri2::area(s1, e1, e0);
    if area1 * area2 > T::zero() {
        return None;
    }
    if area3 * area4 > T::zero() {
        return None;
    }
    let r1 = area1 / (area1 - area2);
    let r0 = area3 / (area3 - area4);
    Some((r0, r1))
}

#[test]
fn test_intersection_edge2() {
    let s0 = [0f32, 0.];
    let e0 = [1., 0.];
    let s1 = [0., -0.1];
    let e1 = [0.2, 0.1];
    let Some((r0, r1)) = intersection_edge2(&s0, &e0, &s1, &e1) else {
        panic!()
    };
    use crate::vec2::Vec2;
    let p0 = crate::vec2::axpy(r0, &e0.sub(&s0), &s0);
    let p1 = crate::vec2::axpy(r1, &e1.sub(&s1), &s1);
    assert!(length(&p0, &[0.1, 0.0]) < 1.0e-5);
    assert!(length(&p1, &[0.1, 0.0]) < 1.0e-5);
    assert!((r0 - 0.1).abs() < 1e-5f32);
    assert!((r1 - 0.5).abs() < 1e-5f32);
}

/// Intersection between the infinite extension of the edge `(ps, pe)`
/// and the line with the origin `lo` and the direction `ld`.
///
/// Returns `Some((ratio, t))` such that `(1-ratio) * ps + ratio * pe == lo + t * ld`.
/// The line hits the edge if `0 <= ratio <= 1`, and it is in front of `lo` if `t > 0`.
/// Returns `None` if they are parallel.
pub fn intersection_line<T>(ps: &[T; 2], pe: &[T; 2], lo: &[T; 2], ld: &[T; 2]) -> Option<(T, T)>
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let v0 = ps.sub(lo);
    let v1 = pe.sub(lo);
    let c0 = ld.cross(&v0);
    let c1 = ld.cross(&v1);
    let denom = c0 - c1;
    if denom.is_zero() {
        return None;
    }
    Some((c0 / denom, v1.cross(&v0) / denom))
}

#[test]
fn test_intersection_line() {
    let (ps, pe) = ([1f64, -1.], [2., 3.]);
    let (lo, ld) = ([-0.5, 0.2], [0.7, 0.1]);
    let (ratio, t) = intersection_line(&ps, &pe, &lo, &ld).unwrap();
    assert!(ratio > 0. && ratio < 1. && t > 0.);
    let p = position_from_ratio(&ps, &pe, ratio);
    let q = crate::vec2::axpy(t, &ld, &lo);
    assert!(length(&p, &q) < 1.0e-12);
    // opposite direction
    let (ratio1, t1) = intersection_line(&ps, &pe, &lo, &[-0.7, -0.1]).unwrap();
    assert!((ratio - ratio1).abs() < 1.0e-12 && (t + t1).abs() < 1.0e-12);
    assert!(intersection_line(&ps, &pe, &lo, &[1., 4.]).is_none());
}

/// # return
///
///  `(dls0: [T;2], dle0: [T;2], dlds1: [T;2], dlde1: [T;2])`
pub fn dldw_intersection_edge2<T>(
    s0: &[T; 2],
    e0: &[T; 2],
    s1: &[T; 2],
    e1: &[T; 2],
    dldr0: T,
    dldr1: T,
) -> ([T; 2], [T; 2], [T; 2], [T; 2])
where
    T: num_traits::Float + std::fmt::Debug,
{
    let one = T::one();
    let a1 = crate::tri2::area(s0, e0, s1);
    let a2 = crate::tri2::area(s0, e0, e1);
    let a3 = crate::tri2::area(s1, e1, s0);
    let a4 = crate::tri2::area(s1, e1, e0);
    //let r1 = a1 / (a1 - a2);
    //let r0 = a3 / (a3 - a4);
    let dlda1 = dldr1 * (one / (a1 - a2) - a1 / (a1 - a2).powi(2));
    let dlda2 = dldr1 * (a1 / (a1 - a2).powi(2));
    let dlda3 = dldr0 * (one / (a3 - a4) - a3 / (a3 - a4).powi(2));
    let dlda4 = dldr0 * (a3 / (a3 - a4).powi(2));
    let (dlds0_1, dlde0_1, dlds1_1) = crate::tri2::dldw_area(s0, e0, s1, dlda1);
    let (dlds0_2, dlde0_2, dlde1_2) = crate::tri2::dldw_area(s0, e0, e1, dlda2);
    let (dlds1_3, dlde1_3, dlds0_3) = crate::tri2::dldw_area(s1, e1, s0, dlda3);
    let (dlds1_4, dlde1_4, dlde0_4) = crate::tri2::dldw_area(s1, e1, e0, dlda4);
    use crate::vec2::Vec2;
    (
        dlds0_1.add(&dlds0_2).add(&dlds0_3),
        dlde0_1.add(&dlde0_2).add(&dlde0_4),
        dlds1_1.add(&dlds1_3).add(&dlds1_4),
        dlde1_2.add(&dlde1_3).add(&dlde1_4),
    )
}

#[test]
fn test_dldw_intersection_edge2() {
    let dldr0 = 0.3f64;
    let dldr1 = 0.65;
    let p0 = [[0.01, 0.03], [1.02, 0.05], [0.03, -0.102], [0.203, 0.105]];
    let (r0_0, r1_0) = intersection_edge2(&p0[0], &p0[1], &p0[2], &p0[3]).unwrap();
    let l0 = dldr0 * r0_0 + dldr1 * r1_0;
    let dl = dldw_intersection_edge2(&p0[0], &p0[1], &p0[2], &p0[3], dldr0, dldr1);
    let dl = [dl.0, dl.1, dl.2, dl.3];
    let eps = 1.0e-6;
    for inode in 0..4 {
        for idim in 0..2 {
            let p1 = {
                let mut p1 = p0;
                p1[inode][idim] += eps;
                p1
            };
            let (r0_1, r1_1) = intersection_edge2(&p1[0], &p1[1], &p1[2], &p1[3]).unwrap();
            let l1 = dldr0 * r0_1 + dldr1 * r1_1;
            let diff_num = (l1 - l0) / eps;
            let diff_ana = dl[inode][idim];
            let diff_abs = (diff_num - diff_ana).abs();
            assert!(diff_abs < 2.0e-5, "{}", diff_abs);
        }
    }
}

pub fn winding_number<T>(ps: &[T; 2], pe: &[T; 2], po: &[T; 2]) -> T
where
    T: num_traits::Float + num_traits::FloatConst,
{
    use crate::vec2::Vec2;
    let half = T::one() / (T::one() + T::one());
    let p0 = ps.sub(po);
    let p1 = pe.sub(po);
    let y: T = p1[1] * p0[0] - p1[0] * p0[1];
    let x: T = p0[0] * p1[0] + p0[1] * p1[1];
    y.atan2(x) * T::FRAC_1_PI() * half
}

/// Contribution of an edge to the (unnormalized) 2D mean value coordinates at the point `po`.
///
/// Returns `[tan(theta/2)/|ps-po|, tan(theta/2)/|pe-po|]`, where `theta` is the signed angle
/// from `ps` to `pe` seen from `po`. Returns `None` if `po` is on the edge (including its end points),
/// where the weights diverge.
pub fn mean_value_weights<T>(ps: &[T; 2], pe: &[T; 2], po: &[T; 2]) -> Option<[T; 2]>
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let v0 = ps.sub(po);
    let v1 = pe.sub(po);
    let l0 = v0.norm();
    let l1 = v1.norm();
    let l01 = l0 * l1;
    let dot = v0.dot(&v1);
    let cross = v0.cross(&v1);
    // choose the expression of `tan(theta/2)` without cancellation
    let t = if dot > T::zero() {
        cross / (l01 + dot)
    } else {
        let four = T::from(4).unwrap();
        if cross.abs() <= four * T::epsilon() * l01 {
            return None;
        }
        (l01 - dot) / cross
    };
    Some([t / l0, t / l1])
}

#[test]
fn test_mean_value_weights() {
    let po = [0.3f64, -0.2];
    for i in -17..18 {
        // `theta` is between -170 and 170 degrees
        let theta = (i as f64 * 10.0).to_radians();
        let ps = [po[0] + 2.0, po[1]];
        let pe = [po[0] + 3.0 * theta.cos(), po[1] + 3.0 * theta.sin()];
        let [w0, w1] = mean_value_weights(&ps, &pe, &po).unwrap();
        let t = (theta * 0.5).tan();
        assert!((w0 - t / 2.0).abs() < 1.0e-10);
        assert!((w1 - t / 3.0).abs() < 1.0e-10);
    }
    let (ps, pe) = ([0f64, 0.], [2., 0.]);
    assert!(mean_value_weights(&ps, &pe, &[0.5, 0.]).is_none());
    assert!(mean_value_weights(&ps, &pe, &ps).is_none());
    assert!(mean_value_weights(&ps, &pe, &pe).is_none());
    // on the extension of the edge
    assert_eq!(mean_value_weights(&ps, &pe, &[3., 0.]), Some([0., 0.]));
}

/// Find the nearest point on a line segment to the origin(0,0)
/// Returns (k,v), where k is the coeffcient between `[0,1]`, v is the point
pub fn nearest_origin<T>(ps: &[T; 2], pe: &[T; 2]) -> (T, [T; 2])
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let one = T::one();
    let half = one / (one + one);
    let d = pe.sub(ps);
    let a = d.squared_norm();
    if a.is_zero() {
        return (half, std::array::from_fn(|i| (ps[i] + pe[i]) * half));
    }
    let b = d.dot(ps);
    let r0 = (-b / a).clamp(T::zero(), T::one());
    (
        r0,
        std::array::from_fn(|i| (-r0 + T::one()) * ps[i] + r0 * pe[i]),
    )
}

#[test]
fn test_nearest_origin() {
    let (_r, pm) = nearest_origin(&[-0.1, 1.0], &[1.0, 1.0]);
    use crate::vec2::Vec2;
    assert!(pm.sub(&[0., 1.]).norm() < 1.0e-5);
}

/// Find the nearest point on a line segment to point p
/// Returns (k,v), where k is the coeffcient, v is the point
pub fn nearest_to_point<T>(
    s: &[T; 2], // source
    e: &[T; 2], // end
    p: &[T; 2],
) -> (T, [T; 2])
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let (r, p0) = nearest_origin(&s.sub(p), &e.sub(p));
    (r, [p0[0] + p[0], p0[1] + p[1]])
}

#[test]
fn test_nearest_point2() {
    let (_r, pm) = nearest_to_point(&[-0.1, 1.0], &[1.0, 1.0], &[0.0, 0.3]);
    use crate::vec2::Vec2;
    assert!(pm.sub(&[0., 1.]).norm() < 1.0e-5);
}

pub fn intersection_length_against_aabb2(ps: &[f32; 2], pe: &[f32; 2], aabb2: &[f32; 4]) -> f32 {
    // 0 min, 1 max
    let edge_range_x = [ps[0].min(pe[0]), ps[0].max(pe[0])];
    let aabb_range_x = [aabb2[0], aabb2[2]];
    let Some(dx) = crate::range::intersection_length(&aabb_range_x, &edge_range_x) else {
        return 0f32;
    };
    //
    let edge_range_y = [ps[1].min(pe[1]), ps[1].max(pe[1])];
    let aabb_range_y = [aabb2[1], aabb2[3]];
    let Some(dy) = crate::range::intersection_length(&aabb_range_y, &edge_range_y) else {
        return 0f32;
    };
    //
    (dx * dx + dy * dy).sqrt()
}

#[test]
fn test_intersection_length_against_aabb2() {
    use std::f32::consts::SQRT_2;
    // inside AABB
    let ps = [1.0, 1.0];
    let pe = [2.0, 2.0];
    let aabb = [0.0, 0.0, 3.0, 3.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert!((length - SQRT_2).abs() < 1e-6);

    // outside AABB
    let ps = [0.0, 0.0];
    let pe = [0.5, 0.5];
    let aabb = [2.0, 2.0, 3.0, 3.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert_eq!(length, 0.0);

    // outside AABB
    let ps = [2.0, 0.0];
    let pe = [3.0, 0.5];
    let aabb = [2.0, 2.0, 3.0, 3.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert_eq!(length, 0.0);

    // partially inside AABB
    let ps = [0.0, 0.0];
    let pe = [2.0, 2.0];
    let aabb = [1.0, 1.0, 3.0, 3.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert!((length - SQRT_2).abs() < 1e-6);

    // segment with coordinates in reverse order
    let ps = [3.0, 3.0];
    let pe = [1.0, 1.0];
    let aabb = [0.0, 0.0, 2.0, 2.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert!((length - SQRT_2).abs() < 1e-6);

    // zero-length segment
    let ps = [1.0, 1.0];
    let pe = [1.0, 1.0];
    let aabb = [0.0, 0.0, 2.0, 2.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert_eq!(length, 0.0);

    // segment crossing aabb diagonally
    let ps = [0.0, 0.0];
    let pe = [3.0, 3.0];
    let aabb = [1.0, 1.0, 2.0, 2.0];
    let length = intersection_length_against_aabb2(&ps, &pe, &aabb);
    assert!((length - SQRT_2).abs() < 1e-6);
}

/// Pixels in the image on the line segment, one for each column or row
///
/// This includes the pixel next to the end of the segment to make the polyline connected.
/// The result is empty if the length of the segment is zero because the direction is not defined.
pub fn overlapping_pixels_dda<Real>(
    (img_width, img_height): (usize, usize),
    p0: &[Real; 2],
    p1: &[Real; 2],
) -> Vec<usize>
where
    Real: num_traits::Float + 'static + Copy + AsPrimitive<usize> + std::fmt::Debug,
    usize: AsPrimitive<Real>,
{
    let width_f: Real = img_width.as_();
    let height_f: Real = img_height.as_();
    let zero = Real::zero();
    let dx = p1[0] - p0[0];
    let dy = p1[1] - p0[1];
    let step = dx.abs().max(dy.abs());
    let mut res = vec![];
    if step.is_nan() || step <= zero {
        return res;
    }
    let slope_y = dy / step;
    let slope_x = dx / step;
    let mut x = p0[0];
    let mut y = p0[1];
    let mut push_if_in_image = |x: Real, y: Real| {
        if x >= zero && x < width_f && y >= zero && y < height_f {
            let ix: usize = x.as_();
            let iy: usize = y.as_();
            res.push(iy * img_width + ix);
        }
    };
    let eps = Real::epsilon();
    loop {
        if x < p0[0].min(p1[0]) - eps || x > p0[0].max(p1[0]) + eps {
            break;
        }
        if y < p0[1].min(p1[1]) - eps || y > p0[1].max(p1[1]) + eps {
            break;
        }
        push_if_in_image(x, y);
        x = x + slope_x;
        y = y + slope_y;
    }
    // while this is outside the segment, it was necessary to make the polyline connected
    push_if_in_image(x, y);
    res
}

#[test]
fn test_overlapping_pixels_dda() {
    let shape = (8, 4);
    // the pixel next to the end is included
    let pix = overlapping_pixels_dda(shape, &[1.5f32, 1.5], &[3.5, 1.5]);
    assert_eq!(pix, [9, 10, 11, 12]);
    // the pixels outside the image are not included
    let pix = overlapping_pixels_dda(shape, &[5.5f32, 1.5], &[7.5, 1.5]);
    assert_eq!(pix, [13, 14, 15]);
    let pix = overlapping_pixels_dda(shape, &[2.5f32, 1.5], &[0.5, 1.5]);
    assert_eq!(pix, [10, 9, 8]);
    let pix = overlapping_pixels_dda(shape, &[2.5f32, 1.5], &[2.5, 3.5]);
    assert_eq!(pix, [10, 18, 26]);
    let pix = overlapping_pixels_dda(shape, &[20.5f32, 9.5], &[25.5, 12.5]);
    assert!(pix.is_empty());
    // zero-length segment
    let pix = overlapping_pixels_dda(shape, &[1.5f32, 1.5], &[1.5, 1.5]);
    assert!(pix.is_empty());
}

pub fn ratio_from_position<T>(ps: &[T; 2], pe: &[T; 2], q: &[T; 2]) -> T
where
    T: num_traits::Float + Copy,
{
    use crate::vec2::Vec2;
    let v = pe.sub(ps);
    let t = v.dot(q);
    let s = v.dot(&v);
    t / s.sqrt()
}

/// elastic energy of a 2D rod element made of two consecutive edges `(p0,p1)` and `(p1,p2)`
///
/// `w = 0.5*k01*(|p1-p0|-l01)^2 + 0.5*k12*(|p2-p1|-l12)^2 + 0.5*kb*tan(theta/2)^2`,
/// where `theta` is the angle between the two edges (i.e., the rest shape is straight)
///
/// * `node2xy` - positions of the three points
/// * `edge2len` - rest lengths `[l01, l12]`
/// * `edge2stiff` - stretch stiffness `[k01, k12]`
/// * `stiff_bend` - bending stiffness `kb`
///
/// # return
///
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dim]` - gradient
/// * `ddw[i_node][j_node]` - Gauss-Newton approximation of the hessian (column-major 2x2 matrix).
///   It is always positive semi-definite, and it is exact when `w == 0`.
#[allow(clippy::type_complexity)]
pub fn wdwddw_elastic_rod<T>(
    node2xy: &[[T; 2]; 3],
    edge2len: &[T; 2],
    edge2stiff: &[T; 2],
    stiff_bend: T,
) -> (T, [[T; 2]; 3], [[[T; 4]; 3]; 3])
where
    T: num_traits::Float,
{
    use crate::mat2_col_major::{Mat2ColMajor, from_outer_product};
    use crate::vec2::{Vec2, rotate90};
    let zero = T::zero();
    let one = T::one();
    let half = one / (one + one);
    let [p0, p1, p2] = node2xy;
    let len01 = length(p0, p1);
    let len12 = length(p1, p2);
    let u01 = p1.sub(p0).scale(one / len01);
    let u12 = p2.sub(p1).scale(one / len12);
    // `sin(theta) / (1 + cos(theta)) == tan(theta/2)`, whose derivative is `1 / (1 + cos(theta))`
    let dbend_dtheta = one / (one + u01.dot(&u12));
    let bend = u01.cross(&u12) * dbend_dtheta;
    let dbend_dp0 = rotate90(&u01).scale(dbend_dtheta / len01);
    let dbend_dp2 = rotate90(&u12).scale(dbend_dtheta / len12);
    let dbend_dp1 = dbend_dp0.add(&dbend_dp2).scale(-one);
    // (stiffness, strain, derivative of the strain)
    let terms = [
        (
            edge2stiff[0],
            len01 - edge2len[0],
            [u01.scale(-one), u01, [zero; 2]],
        ),
        (
            edge2stiff[1],
            len12 - edge2len[1],
            [[zero; 2], u12.scale(-one), u12],
        ),
        (stiff_bend, bend, [dbend_dp0, dbend_dp1, dbend_dp2]),
    ];
    let mut w = zero;
    let mut dw = [[zero; 2]; 3];
    let mut ddw = [[[zero; 4]; 3]; 3];
    for (k, t, dt) in &terms {
        w = w + half * *k * *t * *t;
        for i_node in 0..3 {
            dw[i_node].add_in_place(&dt[i_node].scale(*k * *t));
            for j_node in 0..3 {
                let dtdt = from_outer_product(&dt[i_node], &dt[j_node]);
                ddw[i_node][j_node].add_in_place(&dtdt.scale(*k));
            }
        }
    }
    (w, dw, ddw)
}

#[test]
fn test_wdwddw_elastic_rod() {
    let eps = 1.0e-5;
    let perturb = |p: &[[f64; 2]; 3], i_node: usize, i_dim: usize, d: f64| {
        let mut p = *p;
        p[i_node][i_dim] += d;
        p
    };
    let bent = [[0.1, 0.2], [1.2, 0.5], [1.6, 1.7]];
    {
        // energy value for the right angle where `tan(theta/2) == 1`
        let p = [[0f64, 0.], [2., 0.], [2., 3.]];
        let (w, _, _) = wdwddw_elastic_rod(&p, &[1.5, 2.0], &[3.0, 5.0], 7.0);
        assert!((w - 0.5 * (3.0 * 0.25 + 5.0 + 7.0)).abs() < 1.0e-12);
    }
    // gradient, for left and right turns
    for p in [bent, [bent[2], bent[1], bent[0]]] {
        let energy = |p: &[[f64; 2]; 3]| wdwddw_elastic_rod(p, &[0.9, 1.4], &[3.0, 5.0], 7.0).0;
        let (_, dw, _) = wdwddw_elastic_rod(&p, &[0.9, 1.4], &[3.0, 5.0], 7.0);
        for i_node in 0..3 {
            for i_dim in 0..2 {
                let wp = energy(&perturb(&p, i_node, i_dim, eps));
                let wm = energy(&perturb(&p, i_node, i_dim, -eps));
                let diff_num = (wp - wm) / (2.0 * eps);
                assert!((diff_num - dw[i_node][i_dim]).abs() < 1.0e-7);
            }
        }
    }
    // for a single energy term `0.5*k*t^2`, the Gauss-Newton hessian satisfies `2*w*ddw == dw*dw^T`
    for (edge2stiff, stiff_bend) in [([3.0, 0.0], 0.0), ([0.0, 5.0], 0.0), ([0.0, 0.0], 7.0)] {
        let (w, dw, ddw) = wdwddw_elastic_rod(&bent, &[0.9, 1.4], &edge2stiff, stiff_bend);
        assert!(w > 1.0e-3);
        for i in 0..6 {
            for j in 0..6 {
                let a = 2.0 * w * ddw[i / 2][j / 2][i % 2 + 2 * (j % 2)];
                let b = dw[i / 2][i % 2] * dw[j / 2][j % 2];
                assert!((a - b).abs() < 1.0e-10);
            }
        }
    }
    {
        // the hessian is exact at the rest shape
        let p = [[0.1, 0.2], [0.7, 1.0], [1.9, 2.6]]; // straight, lengths are 1 and 2
        let grad = |p: &[[f64; 2]; 3]| wdwddw_elastic_rod(p, &[1.0, 2.0], &[3.0, 5.0], 7.0).1;
        let (w, _, ddw) = wdwddw_elastic_rod(&p, &[1.0, 2.0], &[3.0, 5.0], 7.0);
        assert!(w < 1.0e-20);
        for j in 0..6 {
            let dwp = grad(&perturb(&p, j / 2, j % 2, eps));
            let dwm = grad(&perturb(&p, j / 2, j % 2, -eps));
            for i in 0..6 {
                let diff_num = (dwp[i / 2][i % 2] - dwm[i / 2][i % 2]) / (2.0 * eps);
                let diff_ana = ddw[i / 2][j / 2][i % 2 + 2 * (j % 2)];
                assert!((diff_num - diff_ana).abs() < 1.0e-6);
            }
        }
    }
}

/// elastic energy of a linear 2D Euler-Bernoulli (i.e., Kirchhoff) beam element
///
/// Each node has three degrees of freedom `[ux, uy, theta]`: the displacement and
/// the counter-clockwise rotation. The deflection is interpolated with the cubic Hermite function.
/// The displacement and the rotation are assumed to be infinitesimal.
/// For the large deformation without the rotation, see [`wdwddw_elastic_rod`].
///
/// This is a port of `dWddW_Beam2` in delfem2.
///
/// * `node2xy` - undeformed positions of the two points
/// * `node2disp` - `[ux, uy, theta]` for each point
/// * `stiff_bend` - bending stiffness `EI`
/// * `stiff_axial` - axial stiffness `EA`
///
/// # return
///
/// `(w, dw, ddw)`
/// * `dw[i_node][i_dof]` - gradient
/// * `ddw[i_node][j_node]` - hessian (column-major 3x3 matrix), which is constant w.r.t. `node2disp`
#[allow(clippy::type_complexity)]
pub fn wdwddw_euler_bernoulli_beam<T>(
    node2xy: &[[T; 2]; 2],
    node2disp: &[[T; 3]; 2],
    stiff_bend: T,
    stiff_axial: T,
) -> (T, [[T; 3]; 2], [[[T; 9]; 2]; 2])
where
    T: num_traits::Float,
{
    use crate::mat3_col_major::add_in_place_scaled_outer_product;
    use crate::vec3::Vec3;
    let zero = T::zero();
    let one = T::one();
    let half = one / (one + one);
    let twelve = T::from(12).unwrap();
    let [p0, p1] = node2xy;
    let len = length(p0, p1);
    let inv_len = one / len;
    // `(c, s)` is the direction of the edge, and `(-s, c)` is the direction of the deflection
    let c = (p1[0] - p0[0]) * inv_len;
    let s = (p1[1] - p0[1]) * inv_len;
    // The energy is decoupled into three terms `0.5 * stiffness * strain^2`
    // (stiffness, derivative of the strain)
    let terms: [(T, [[T; 3]; 2]); 3] = [
        // elongation
        (stiff_axial * inv_len, [[-c, -s, zero], [c, s, zero]]),
        // difference of the rotations (constant curvature)
        (
            stiff_bend * inv_len,
            [[zero, zero, -one], [zero, zero, one]],
        ),
        // average of the rotations relative to the rotation of the edge (linear curvature)
        (
            twelve * stiff_bend * inv_len,
            [
                [-s * inv_len, c * inv_len, half],
                [s * inv_len, -c * inv_len, half],
            ],
        ),
    ];
    let mut w = zero;
    let mut dw = [[zero; 3]; 2];
    let mut ddw = [[[zero; 9]; 2]; 2];
    for (k, dt) in &terms {
        let t = dt[0].dot(&node2disp[0]) + dt[1].dot(&node2disp[1]);
        w = w + half * *k * t * t;
        for i_node in 0..2 {
            dw[i_node].add_in_place(&dt[i_node].scale(*k * t));
            for j_node in 0..2 {
                add_in_place_scaled_outer_product(
                    &mut ddw[i_node][j_node],
                    *k,
                    &dt[i_node],
                    &dt[j_node],
                );
            }
        }
    }
    (w, dw, ddw)
}

#[test]
fn test_wdwddw_euler_bernoulli_beam() {
    use rand::RngExt;
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaCha8Rng::seed_from_u64(0);
    let assert_close = |a: f64, b: f64, tol: f64| {
        assert!((a - b).abs() < tol * (1.0 + b.abs()), "{a} {b}");
    };
    for _itr in 0..100 {
        let p: [[f64; 2]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-1f64..1f64)));
        let len = length(&p[0], &p[1]);
        if len < 0.3 {
            continue;
        }
        let [c, s] = unit_edge_vector(&p[0], &p[1]);
        let ei = rng.random_range(0.1..1.0);
        let ea = rng.random_range(0.1..1.0);
        let eval = |u: &[[f64; 3]; 2]| wdwddw_euler_bernoulli_beam(&p, u, ei, ea);
        // displacement from the axial displacement `a`, deflection `d`, and the rotation `r`
        let to_xy = |[a, d, r]: [f64; 3]| [a * c - d * s, a * s + d * c, r];
        {
            // compare with the stiffness matrix in the textbook, which is used in delfem2
            let (k1, k2, l) = (ei / len.powi(3), ea / len, len);
            let k_lcl = [
                [k2, 0., 0., -k2, 0., 0.],
                [0., 12. * k1, 6. * l * k1, 0., -12. * k1, 6. * l * k1],
                [
                    0.,
                    6. * l * k1,
                    4. * l * l * k1,
                    0.,
                    -6. * l * k1,
                    2. * l * l * k1,
                ],
                [-k2, 0., 0., k2, 0., 0.],
                [0., -12. * k1, -6. * l * k1, 0., 12. * k1, -6. * l * k1],
                [
                    0.,
                    6. * l * k1,
                    2. * l * l * k1,
                    0.,
                    -6. * l * k1,
                    4. * l * l * k1,
                ],
            ];
            let rot = [[c, -s, 0.], [s, c, 0.], [0., 0., 1.]];
            let (_, _, ddw) = eval(&[[0.; 3]; 2]);
            for (i_node, j_node, i, j) in itertools::iproduct!(0..2, 0..2, 0..3, 0..3) {
                let k: f64 = itertools::iproduct!(0..3, 0..3)
                    .map(|(n, m)| rot[i][n] * k_lcl[i_node * 3 + n][j_node * 3 + m] * rot[j][m])
                    .sum();
                assert_close(ddw[i_node][j_node][i + 3 * j], k, 1.0e-10);
            }
        }
        {
            // gradient and hessian
            let eps = 1.0e-4;
            let u0: [[f64; 3]; 2] =
                std::array::from_fn(|_| std::array::from_fn(|_| rng.random_range(-0.5..0.5)));
            let (_, dw0, ddw0) = eval(&u0);
            for (j_node, j_dof) in itertools::iproduct!(0..2, 0..3) {
                let (mut up, mut um) = (u0, u0);
                up[j_node][j_dof] += eps;
                um[j_node][j_dof] -= eps;
                let (wp, dwp, _) = eval(&up);
                let (wm, dwm, _) = eval(&um);
                assert_close((wp - wm) / (2. * eps), dw0[j_node][j_dof], 1.0e-6);
                for (i_node, i_dof) in itertools::iproduct!(0..2, 0..3) {
                    let num = (dwp[i_node][i_dof] - dwm[i_node][i_dof]) / (2. * eps);
                    assert_close(num, ddw0[i_node][j_node][i_dof + 3 * j_dof], 1.0e-6);
                }
            }
        }
        {
            // infinitesimal rigid motion
            let r = 0.7;
            let (w, _, _) = eval(&p.map(|[x, y]| [0.2 - r * y, -0.4 + r * x, r]));
            assert_close(w, 0., 1.0e-12);
        }
        {
            // cantilever pulled by the axial force `f` and the transverse force `q` at the tip
            let (f, q) = (0.3, 0.6);
            let tip = [
                f * len / ea,
                q * len.powi(3) / (3. * ei),
                q * len.powi(2) / (2. * ei),
            ];
            let (w, dw, _) = eval(&[[0.; 3], to_xy(tip)]);
            assert_close(w, 0.5 * (f * tip[0] + q * tip[1]), 1.0e-10);
            let reaction = [to_xy([-f, -q, -q * len]), to_xy([f, q, 0.])];
            for (i_node, i_dof) in itertools::iproduct!(0..2, 0..3) {
                assert_close(dw[i_node][i_dof], reaction[i_node][i_dof], 1.0e-10);
            }
        }
    }
}

/// Barrier potential that keeps a point `p` away from the edge `(ps, pe)`, i.e., the
/// Incremental Potential Contact barrier [Li et al. 2020] for a point-edge pair in 2D.
///
/// The energy is `-stiff * (d - dhat)^2 * ln(d / dhat)` if `d < dhat`, where `d` is the distance
/// between the point and the edge. The magnitude of the contact force is `|dw[0]|`.
///
/// * `dhat` - distance where the contact force starts
/// * `stiff` - stiffness of the barrier
///
/// # return
/// `(w, dw, ddw)` for the nodes in the order of `[p, ps, pe]`, where a block of `ddw` is a
/// column-major 2x2 matrix. The second derivative of the distance is omitted in `ddw` to make it
/// positive semi-definite. `None` if the point is farther than `dhat`, where the energy is zero.
/// The energy is infinite if the point is on the edge.
#[allow(clippy::type_complexity)]
pub fn wdwddw_barrier_point<T>(
    p: &[T; 2],
    ps: &[T; 2],
    pe: &[T; 2],
    dhat: T,
    stiff: T,
) -> Option<(T, [[T; 2]; 3], [[[T; 4]; 3]; 3])>
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let (zero, one) = (T::zero(), T::one());
    let two = one + one;
    let (ratio, q) = nearest_to_point(ps, pe, p);
    let v = p.sub(&q);
    let d = v.norm();
    if d >= dhat {
        return None;
    }
    if d <= zero {
        return Some((T::infinity(), [[zero; 2]; 3], [[[zero; 4]; 3]; 3]));
    }
    let n = v.scale(one / d);
    let (s, ln) = (d - dhat, (d / dhat).ln());
    let w = -stiff * s * s * ln;
    let dw = -stiff * s * (two * ln + s / d);
    let ddw = -stiff * (two * ln + two * two * s / d - s * s / (d * d));
    // gradient of the distance is `node2coeff[i_node] * n`
    let node2coeff = [one, ratio - one, -ratio];
    let ddw = node2coeff.map(|ci| {
        node2coeff.map(|cj| std::array::from_fn(|ij| ddw * ci * cj * n[ij % 2] * n[ij / 2]))
    });
    Some((w, node2coeff.map(|c| n.scale(dw * c)), ddw))
}

#[test]
fn test_wdwddw_barrier_point() {
    let (dhat, stiff) = (0.4f64, 2.0);
    let eval = |x: &[[f64; 2]; 3]| wdwddw_barrier_point(&x[0], &x[1], &x[2], dhat, stiff);
    let (ps, pe) = ([0.1, -0.2], [1.2, 0.3]);
    assert!(eval(&[[0.5, 0.6], ps, pe]).is_none());
    assert_eq!(eval(&[ps, ps, pe]).unwrap().0, f64::INFINITY);
    let eps = 1.0e-6;
    // the nearest point is inside the edge (both sides) and on the end points
    for p in [[0.5, 0.2], [0.8, -0.1], [-0.05, -0.3], [1.4, 0.4]] {
        let x = [p, ps, pe];
        let (w, dw, ddw) = eval(&x).unwrap();
        assert!(w > 0.);
        for (i_node, i_dim) in itertools::iproduct!(0..3, 0..2) {
            let (mut xp, mut xm) = (x, x);
            xp[i_node][i_dim] += eps;
            xm[i_node][i_dim] -= eps;
            let num = (eval(&xp).unwrap().0 - eval(&xm).unwrap().0) / (2. * eps);
            assert!((num - dw[i_node][i_dim]).abs() < 1.0e-7);
        }
        // The distance is linear when the point moves along the normal, so the hessian is exact
        let n = crate::vec2::normalize(&dw[0]);
        let slope = |s: f64| {
            let (_, dw, _) = eval(&[crate::vec2::axpy(s, &n, &p), ps, pe]).unwrap();
            crate::vec2::dot(&dw[0], &n)
        };
        let num = (slope(eps) - slope(-eps)) / (2. * eps);
        let ddw_p = crate::mat2_col_major::mult_vec(&ddw[0][0], &n);
        assert!((num - crate::vec2::dot(&ddw_p, &n)).abs() < 1.0e-5);
        // no force for a translation
        for (i_node, i) in itertools::iproduct!(0..3, 0..4) {
            assert!((0..3).map(|j| ddw[i_node][j][i]).sum::<f64>().abs() < 1.0e-10);
        }
    }
}

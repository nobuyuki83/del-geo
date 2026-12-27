//! methods for 2D Continuous Collision Detection (CCD)

use num_traits::AsPrimitive;

pub struct ThreePoints<'a, T> {
    pub p0: &'a [T; 2],
    pub p1: &'a [T; 2],
    pub p2: &'a [T; 2],
}

/// compute time when four points gets co-planar
pub fn coplanar_time<T>(s: ThreePoints<T>, e: ThreePoints<T>) -> Option<[T; 2]>
where
    T: Copy + num_traits::Float + 'static + std::fmt::Debug,
    i64: AsPrimitive<T>,
{
    use crate::vec2::Vec2;
    let x1 = s.p1.sub(s.p0);
    let x2 = s.p2.sub(s.p0);
    let v1 = e.p1.sub(e.p0).sub(&x1);
    let v2 = e.p2.sub(e.p0).sub(&x2);
    // a = (x1 + t*v1).cross(x2+t*v2)
    //   = x1.cross(x2) + t * { v1.cross(x2) + x1.cross(v2) } + t*t v1.cross(v2)

    // compute coefficient for cubic function
    use crate::vec2::area_quadrilateral;
    let c0 = area_quadrilateral(&x1, &x2); // constant
    let c1 = area_quadrilateral(&x1, &x2) + area_quadrilateral(&v1, &x2); // linear
    let c2 = area_quadrilateral(&v1, &v2);
    // cubic function is f(x) = c0 + c1*t + c2*t^2
    crate::polynomial_root::quadratic_root(c0, c1, c2)
}

pub struct EdgeVertex<'a, T> {
    pub e0: &'a [T; 2],
    pub e1: &'a [T; 2],
    pub v: &'a [T; 2],
}

pub fn intersecting_time_ev<T>(s: EdgeVertex<T>, e: EdgeVertex<T>) -> Option<T>
where
    T: num_traits::Float + 'static + std::fmt::Debug,
    i64: AsPrimitive<T>,
    f64: AsPrimitive<T>,
{
    use crate::vec2::Vec2;
    let list_te = coplanar_time(
        ThreePoints {
            p0: s.e0,
            p1: s.e1,
            p2: s.v,
        },
        ThreePoints {
            p0: e.e0,
            p1: e.e1,
            p2: e.v,
        },
    );
    let list_te = list_te?; // return None if none
    assert!(list_te[0] <= list_te[1]);
    for te in list_te {
        let ts = T::one() - te;
        let e0 = s.e0.scale(ts).add(&e.e0.scale(te));
        let e1 = s.e1.scale(ts).add(&e.e1.scale(te));
        let v = s.v.scale(ts).add(&e.v.scale(te));
        let coord = crate::edge2::ratio_from_position(&e0, &e1, &v);
        if coord >= T::zero() && coord <= T::one() {
            return Some(te);
        }
    }
    None
}

/// Time until which a moving point and a moving edge are guaranteed not to intersect.
///
/// The conservative advancement of the distance [Li et al. 2021, "Codimensional Incremental
/// Potential Contact"]. Unlike [`intersecting_time_ev`], it is robust for any motion including
/// a translation.
///
/// * `s`, `e` - positions at the time zero and one. They move linearly in between
/// * `ratio` - the pair stops when the distance is `ratio` times the initial one (`0 < ratio < 1`)
///
/// # return
/// time in `[0, 1]`. It is one if the pair does not get closer than the above distance
pub fn conservative_time_ev<T>(s: EdgeVertex<T>, e: EdgeVertex<T>, ratio: T) -> T
where
    T: num_traits::Float,
{
    use crate::vec2::Vec2;
    let one = T::one();
    // motion of the edge relative to the point
    let (s0, s1) = (s.e0.sub(s.v), s.e1.sub(s.v));
    let (d0, d1) = (e.e0.sub(e.v).sub(&s0), e.e1.sub(e.v).sub(&s1));
    let speed = d0.norm().max(d1.norm());
    let distance = |t: T| {
        let (_, q) = crate::edge2::nearest_origin(&s0.add(&d0.scale(t)), &s1.add(&d1.scale(t)));
        q.norm()
    };
    let gap = distance(T::zero()) * ratio;
    let tol = gap * T::from(0.1).unwrap();
    let mut t = T::zero();
    loop {
        // the distance changes slower than `speed`
        let margin = distance(t) - gap;
        if margin >= speed * (one - t) {
            return one;
        }
        if margin <= tol {
            return t;
        }
        t = t + margin / speed;
    }
}

#[test]
fn test_conservative_time_ev() {
    let time = |s: [[f64; 2]; 3], e: [[f64; 2]; 3]| {
        let [s, e] = [&s, &e].map(|[e0, e1, v]| EdgeVertex { e0, e1, v });
        conservative_time_ev(s, e, 0.1)
    };
    let (e0, e1) = ([0., 0.], [1., 0.]);
    // the point hits the edge at 0.5
    let t = time([e0, e1, [0.5, 1.]], [e0, e1, [0.5, -1.]]);
    assert!(t < 0.45 + 1.0e-10 && t > 0.44, "{t}");
    // the point passes by the edge
    assert_eq!(time([e0, e1, [1.5, 1.]], [e0, e1, [1.5, -1.]]), 1.);
    // no relative motion
    let trans = [[3., -5.], [4., -5.], [3.5, -4.9]];
    assert_eq!(time([e0, e1, [0.5, 0.1]], trans), 1.);
    // compare with the exact intersection for random motions
    use rand::RngExt;
    let mut rng = rand::rng();
    for _ in 0..1000 {
        let [s, e]: [[[f64; 2]; 3]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| rng.random()));
        let t = time(s, e);
        let distance = |t: f64| {
            let x: [_; 3] = std::array::from_fn(|i| {
                crate::vec2::axpy(t, &crate::vec2::sub(&e[i], &s[i]), &s[i])
            });
            let (_, q) = crate::edge2::nearest_to_point(&x[0], &x[1], &x[2]);
            crate::edge2::length(&q, &x[2])
        };
        let gap = 0.1 * distance(0.);
        assert!((0..=100).all(|i| distance(t * i as f64 * 0.01) > 0.999 * gap));
        assert!(t == 1. || distance(t) < 1.11 * gap);
    }
}

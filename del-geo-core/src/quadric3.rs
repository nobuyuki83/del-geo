//! Quadric error function in 3D, i.e., the weighted sum of the squared distances to planes
//!
//! Garland and Heckbert, "Surface Simplification Using Quadric Error Metrics", SIGGRAPH 1997
//!
//! The function `x^T * A * x + 2 * b^T * x + c` is stored as 10 values, where the first six are
//! the symmetric matrix `A` in the order of [`crate::mat3_sym`], the next three are `b`,
//! and the last one is `c`.

/// squared distance to the plane passing through `p` with the unit normal `n`, times `weight`
pub fn from_plane<T>(p: &[T; 3], n: &[T; 3], weight: T) -> [T; 10]
where
    T: num_traits::Float,
{
    let d = -crate::vec3::dot(p, n);
    [
        n[0] * n[0],
        n[1] * n[1],
        n[2] * n[2],
        n[1] * n[2],
        n[0] * n[2],
        n[0] * n[1],
        n[0] * d,
        n[1] * d,
        n[2] * d,
        d * d,
    ]
    .map(|v| v * weight)
}

/// squared distance to the plane of a triangle, times the area of the triangle.
/// This is zero for a degenerate triangle.
pub fn from_tri3<T>(p0: &[T; 3], p1: &[T; 3], p2: &[T; 3]) -> [T; 10]
where
    T: num_traits::Float,
{
    if crate::tri3::area(p0, p1, p2) <= T::zero() {
        return [T::zero(); 10];
    }
    let (n, area) = crate::tri3::unit_normal_area(p0, p1, p2);
    from_plane(p0, &n, area)
}

pub fn add<T>(q0: &[T; 10], q1: &[T; 10]) -> [T; 10]
where
    T: num_traits::Float,
{
    std::array::from_fn(|i| q0[i] + q1[i])
}

pub fn eval<T>(q: &[T; 10], x: &[T; 3]) -> T
where
    T: num_traits::Float,
{
    let two = T::one() + T::one();
    q[0] * x[0] * x[0]
        + q[1] * x[1] * x[1]
        + q[2] * x[2] * x[2]
        + two * (q[3] * x[1] * x[2] + q[4] * x[0] * x[2] + q[5] * x[0] * x[1])
        + two * (q[6] * x[0] + q[7] * x[1] + q[8] * x[2])
        + q[9]
}

/// position where the quadric error is the minimum
///
/// # Return
/// `None` if the position is not unique, e.g., the planes are (almost) parallel to one line
pub fn minimizer<T>(q: &[T; 10]) -> Option<[T; 3]>
where
    T: num_traits::Float,
{
    let sm = [q[0], q[1], q[2], q[3], q[4], q[5]];
    let det = crate::mat3_sym::determinant(&sm);
    let trace = crate::mat3_sym::trace(&sm);
    // `NaN` is also rejected
    let is_regular = det > trace * trace * trace * T::epsilon().sqrt();
    if !is_regular {
        return None;
    }
    // solve `A * x = -b` using the cofactors
    let c00 = sm[1] * sm[2] - sm[3] * sm[3];
    let c11 = sm[0] * sm[2] - sm[4] * sm[4];
    let c22 = sm[0] * sm[1] - sm[5] * sm[5];
    let c12 = sm[4] * sm[5] - sm[0] * sm[3];
    let c02 = sm[3] * sm[5] - sm[1] * sm[4];
    let c01 = sm[3] * sm[4] - sm[2] * sm[5];
    let b = [q[6], q[7], q[8]];
    Some([
        -(c00 * b[0] + c01 * b[1] + c02 * b[2]) / det,
        -(c01 * b[0] + c11 * b[1] + c12 * b[2]) / det,
        -(c02 * b[0] + c12 * b[1] + c22 * b[2]) / det,
    ])
}

#[test]
fn test_eval() {
    use crate::vec3::Vec3;
    let tri = [[0.1f64, 0.3, -0.2], [1.2, 0.1, 0.4], [0.3, 0.9, 0.7]];
    let q = from_tri3(&tri[0], &tri[1], &tri[2]);
    let (n, area) = crate::tri3::unit_normal_area(&tri[0], &tri[1], &tri[2]);
    let x = [0.7, -0.4, 1.3];
    let height = x.sub(&tri[0]).dot(&n);
    assert!((eval(&q, &x) - area * height * height).abs() < 1.0e-12);
    assert!(tri.iter().all(|p| eval(&q, p).abs() < 1.0e-12));
}

#[test]
fn test_minimizer() {
    use crate::vec3::Vec3;
    let p = [0.3f64, -0.7, 1.1];
    let ns = [[1., 0.2, 0.1], [-0.3, 1., 0.4], [0.1, -0.5, 1.]].map(|n: [f64; 3]| n.normalize());
    // three planes intersect at one point
    let q01 = add(&from_plane(&p, &ns[0], 1.), &from_plane(&p, &ns[1], 2.));
    assert!(minimizer(&q01).is_none());
    let q = add(&q01, &from_plane(&p, &ns[2], 0.5));
    let x = minimizer(&q).unwrap();
    assert!(x.sub(&p).norm() < 1.0e-10);
    // over-constrained by another plane: the gradient is zero at the minimizer
    let q = add(&q, &from_plane(&[0., 0., 0.], &ns[0], 1.));
    let x = minimizer(&q).unwrap();
    let w = eval(&q, &x);
    assert!(w > 1.0e-3);
    let eps = 1.0e-4;
    for i in 0..3 {
        let (mut x0, mut x1) = (x, x);
        x0[i] -= eps;
        x1[i] += eps;
        let (w0, w1) = (eval(&q, &x0), eval(&q, &x1));
        assert!(w0 > w && w1 > w);
        assert!((w1 - w0).abs() / (2. * eps) < 1.0e-8);
    }
}

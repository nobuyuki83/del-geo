//! Exact arithmetic for the sign of a polynomial
//!
//! A value is represented exactly by an "expansion", which is the sum of floating-point numbers
//! that do not overlap, in the ascending order of the magnitude without zeros. See Shewchuk,
//! "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates", 1997.
//!
//! The result is exact unless there is an overflow or an underflow.

/// `a + b = x + y`, where `x` is the rounded sum
fn two_sum<T: num_traits::Float>(a: T, b: T) -> (T, T) {
    let x = a + b;
    let bb = x - a;
    (x, (a - (x - bb)) + (b - bb))
}

/// `a * b = x + y`, where `x` is the rounded product
fn two_prod<T: num_traits::Float>(a: T, b: T) -> (T, T) {
    let x = a * b;
    (x, a.mul_add(b, -x))
}

#[derive(Clone)]
pub(crate) struct Expansion<T>(Vec<T>);

impl<T: num_traits::Float> Expansion<T> {
    /// `a - b`
    pub(crate) fn from_diff(a: T, b: T) -> Self {
        let (x, y) = two_sum(a, -b);
        Self([y, x].into_iter().filter(|v| !v.is_zero()).collect())
    }

    pub(crate) fn add(&self, other: &Self) -> Self {
        let (e, f) = (&self.0, &other.0);
        let mut h = Vec::with_capacity(e.len() + f.len());
        let (mut i, mut j) = (0, 0);
        let mut q = T::zero();
        // accumulate the components in the ascending order of the magnitude
        while i < e.len() || j < f.len() {
            let g = if j == f.len() || (i < e.len() && e[i].abs() < f[j].abs()) {
                i += 1;
                e[i - 1]
            } else {
                j += 1;
                f[j - 1]
            };
            let (x, y) = two_sum(q, g);
            if !y.is_zero() {
                h.push(y);
            }
            q = x;
        }
        if !q.is_zero() {
            h.push(q);
        }
        Self(h)
    }

    pub(crate) fn sub(&self, other: &Self) -> Self {
        self.add(&Self(other.0.iter().map(|&v| -v).collect()))
    }

    fn scale(&self, b: T) -> Self {
        let mut h = Vec::with_capacity(self.0.len() * 2);
        let mut q = T::zero();
        for &e in &self.0 {
            let (p1, p0) = two_prod(e, b);
            let (s, y0) = two_sum(q, p0);
            let (x, y1) = two_sum(p1, s);
            h.extend([y0, y1].into_iter().filter(|v| !v.is_zero()));
            q = x;
        }
        if !q.is_zero() {
            h.push(q);
        }
        Self(h)
    }

    pub(crate) fn mul(&self, other: &Self) -> Self {
        let (long, short) = if self.0.len() < other.0.len() {
            (other, self)
        } else {
            (self, other)
        };
        short
            .0
            .iter()
            .fold(Self(vec![]), |sum, &b| sum.add(&long.scale(b)))
    }

    /// `1`, `0` or `-1`
    pub(crate) fn sign(&self) -> i32 {
        // the largest component is larger than the sum of the others
        match self.0.last() {
            None => 0,
            Some(&v) if v > T::zero() => 1,
            Some(_) => -1,
        }
    }
}

#[test]
fn test_expansion() {
    use rand::{RngExt, SeedableRng};
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    let mut num_zero = 0;
    for i in 0..100_000 {
        // integers with 24 bits times power of two are exact in `f32`, while their differences
        // and products are not. The reference is computed with `i128`
        let mut rand = || {
            let v = (rng.random::<f32>() * 16_777_216.) as i128 - 8_388_608;
            v << ((rng.random::<f32>() * 10.) as i128)
        };
        let [a, b, c, d]: [i128; 4] = std::array::from_fn(|_| rand());
        // make the result zero or small
        let (c, d) = match i % 3 {
            0 => (c, d),
            1 => (a, b),
            _ => (b, a),
        };
        let diff = |a: i128, b: i128| {
            assert_eq!(a as f32 as i128, a);
            Expansion::from_diff(a as f32, b as f32)
        };
        let val0 = diff(a, b).mul(&diff(c, 1)).mul(&diff(a, d));
        let val1 = diff(c, d).mul(&diff(a, 1)).mul(&diff(b, c));
        let (ref0, ref1) = ((a - b) * (c - 1) * (a - d), (c - d) * (a - 1) * (b - c));
        let sum = |e: &Expansion<f32>| e.0.iter().map(|&v| v as i128).sum::<i128>();
        assert_eq!(sum(&val0), ref0);
        for (val, reference) in [
            (val0.add(&val1), ref0 + ref1),
            (val0.sub(&val1), ref0 - ref1),
        ] {
            assert_eq!(sum(&val), reference);
            assert_eq!(val.sign() as i128, reference.signum());
            num_zero += (reference == 0) as usize;
        }
    }
    assert!(num_zero > 1000);
}

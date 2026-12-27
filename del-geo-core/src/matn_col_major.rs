pub fn mult_vec<Real, const N: usize, const NN: usize>(a: &[Real; NN], b: &[Real; N]) -> [Real; N]
where
    Real: num_traits::Float,
{
    assert_eq!(NN, N * N);
    let mut c = [Real::zero(); N];
    for i in 0..N {
        for j in 0..N {
            c[i] = c[i] + a[i + N * j] * b[j];
        }
    }
    c
}

pub fn add_in_place<Real, const NN: usize>(a: &mut [Real; NN], b: &[Real; NN])
where
    Real: num_traits::Float,
{
    a.iter_mut()
        .zip(b.iter())
        .for_each(|(va, vb)| *va = *va + *vb);
}

pub fn mult_mat_col_major<Real, const N: usize, const NN: usize>(
    a: &[Real; NN],
    b: &[Real; NN],
) -> [Real; NN]
where
    Real: num_traits::Float,
{
    assert_eq!(NN, N * N);
    let mut c = [Real::zero(); NN];
    for i in 0..N {
        for j in 0..N {
            for k in 0..N {
                c[i + N * j] = c[i + N * j] + a[i + N * k] * b[k + N * j];
            }
        }
    }
    c
}

pub fn try_inverse<Real, const N: usize, const NN: usize>(b: &[Real; NN]) -> Option<[Real; NN]>
where
    Real: num_traits::Float,
{
    crate::matn_row_major::try_inverse::<Real, N, NN>(b)
}

pub fn sub_in_place<Real, const NN: usize>(a: &mut [Real; NN], b: &[Real; NN])
where
    Real: num_traits::Float,
{
    a.iter_mut()
        .zip(b.iter())
        .for_each(|(va, &vb)| *va = (*va) - vb);
}

pub fn transpose<Real, const N: usize, const NN: usize>(a: &[Real; NN]) -> [Real; NN]
where
    Real: num_traits::Float,
{
    let mut c = [Real::zero(); NN];
    for i in 0..N {
        for j in 0..N {
            c[i + N * j] = a[j + N * i];
        }
    }
    c
}

/// Clamp the negative eigenvalues of a symmetric matrix to zero.
/// The eigenvalues are computed by the cyclic Jacobi method.
pub fn spd_projection<Real, const N: usize, const NN: usize>(a: &[Real; NN]) -> [Real; NN]
where
    Real: num_traits::Float,
{
    const { assert!(NN == N * N) };
    const MAX_SWEEP: usize = 30;
    let (zero, one) = (Real::zero(), Real::one());
    let two = one + one;
    let mut d = *a;
    // the eigenvectors are in the columns
    let mut u: [Real; NN] = std::array::from_fn(|ij| if ij % N == ij / N { one } else { zero });
    let scale = a.iter().fold(zero, |m, v| m.max(v.abs()));
    let tol = scale * Real::epsilon();
    for _i_sweep in 0..MAX_SWEEP {
        let mut is_diagonal = true;
        for p in 0..N {
            for q in p + 1..N {
                let apq = d[p + N * q];
                if apq.abs() <= tol {
                    continue;
                }
                is_diagonal = false;
                let theta = (d[q + N * q] - d[p + N * p]) / (two * apq);
                let sign = if theta < zero { -one } else { one };
                let t = sign / (theta.abs() + (theta * theta + one).sqrt());
                let c = one / (t * t + one).sqrt();
                let s = t * c;
                for k in 0..N {
                    let (dkp, dkq) = (d[k + N * p], d[k + N * q]);
                    d[k + N * p] = c * dkp - s * dkq;
                    d[k + N * q] = s * dkp + c * dkq;
                    let (ukp, ukq) = (u[k + N * p], u[k + N * q]);
                    u[k + N * p] = c * ukp - s * ukq;
                    u[k + N * q] = s * ukp + c * ukq;
                }
                for k in 0..N {
                    let (dpk, dqk) = (d[p + N * k], d[q + N * k]);
                    d[p + N * k] = c * dpk - s * dqk;
                    d[q + N * k] = s * dpk + c * dqk;
                }
            }
        }
        if is_diagonal {
            break;
        }
    }
    let mut b = [zero; NN];
    for k in 0..N {
        let l = d[k + N * k];
        if l <= zero {
            continue;
        }
        for j in 0..N {
            let luj = l * u[j + N * k];
            for i in 0..N {
                b[i + N * j] = b[i + N * j] + u[i + N * k] * luj;
            }
        }
    }
    b
}

#[test]
fn test_spd_projection() {
    use rand::RngExt;
    use rand::SeedableRng;
    let mut rng = rand_chacha::ChaChaRng::seed_from_u64(0);
    for _ in 0..100 {
        let r: [f64; 25] = std::array::from_fn(|_| rng.random_range(-1.0..1.));
        let a: [f64; 25] = std::array::from_fn(|ij| r[ij] + r[ij / 5 + 5 * (ij % 5)]);
        // `a = p - m` where `p` and `m` are positive semi-definite and `p * m = 0`
        let p = spd_projection::<f64, 5, 25>(&a);
        let m = spd_projection::<f64, 5, 25>(&a.map(|v| -v));
        let pm = mult_mat_col_major::<f64, 5, 25>(&p, &m);
        for i in 0..25 {
            assert!((p[i] - m[i] - a[i]).abs() < 1.0e-12);
            assert!(pm[i].abs() < 1.0e-12);
        }
        let x: [f64; 5] = std::array::from_fn(|_| rng.random_range(-1.0..1.));
        let px = mult_vec::<f64, 5, 25>(&p, &x);
        assert!(std::iter::zip(&x, &px).map(|(a, b)| a * b).sum::<f64>() > -1.0e-12);
    }
}

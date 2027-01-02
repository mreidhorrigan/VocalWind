/// a x = b for a symmetric positive definite a (n by n, row major; overwritten by its factor).
pub(crate) fn cholesky_solve(a: &mut [f64], b: &[f64], n: usize) -> Option<Vec<f64>> {
    cholesky_factor(a, n)?;
    Some(cholesky_solved(a, b, n))
}

/**
    A symmetric positive definite a (n by n, row major) overwritten by its factor, its lower triangle; None where it
    is not positive definite. */
pub(crate) fn cholesky_factor(a: &mut [f64], n: usize) -> Option<()> {
    factor(a, (n, n), |i, j| i * n + j)
}

/// a x = b from a's factor (`cholesky_factor`): as many right sides as are wanted of one matrix.
pub(crate) fn cholesky_solved(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    solved(a, b, (n, n), |i, j| i * n + j)
}

/**
    The factor of a symmetric positive definite matrix in which a row has to do with no more than `reach` of those before it, as
    targets passed one after another have with the few next to them: each row's places for those, and its diagonal's. */
pub(crate) struct Banded {
    reach: usize,
    rows: Vec<f64>,
}

impl Banded {
    /// That of the matrix of `n` rows whose place j of row i, on the diagonal or before it, is `each(i, j)`; None where it is not positive definite.
    pub fn factored(n: usize, reach: usize, each: impl Fn(usize, usize) -> f64) -> Option<Banded> {
        let mut rows = vec![0.0; n * (reach + 1)];
        for i in 0..n {
            for j in i.saturating_sub(reach)..=i {
                rows[Banded::at(reach, i, j)] = each(i, j);
            }
        }
        factor(&mut rows, (n, reach), |i, j| Banded::at(reach, i, j))?;
        Some(Banded { reach, rows })
    }

    /// Where a row's place is among them.
    fn at(reach: usize, i: usize, j: usize) -> usize {
        i * (reach + 1) + reach + j - i
    }

    /// The x that the matrix takes to `b`.
    pub fn solved(&self, b: &[f64]) -> Vec<f64> {
        solved(&self.rows, b, (b.len(), self.reach), |i, j| Banded::at(self.reach, i, j))
    }
}

/// The factor of a matrix of `n` rows, each with nothing more than `reach` before its diagonal, in its own place: `at` where row i's place j is.
fn factor(a: &mut [f64], (n, reach): (usize, usize), at: impl Fn(usize, usize) -> usize) -> Option<()> {
    for j in 0..n {
        let mut d = a[at(j, j)];
        for k in j.saturating_sub(reach)..j {
            d -= a[at(j, k)] * a[at(j, k)];
        }
        if d <= 0.0 || !d.is_finite() {
            return None;
        }
        let d = d.sqrt();
        a[at(j, j)] = d;
        for i in j + 1..n.min(j + reach + 1) {
            let mut s = a[at(i, j)];
            for k in i.saturating_sub(reach)..j {
                s -= a[at(i, k)] * a[at(j, k)];
            }
            a[at(i, j)] = s / d;
        }
    }
    Some(())
}

/// The x that the matrix of such a factor takes to `b`.
fn solved(a: &[f64], b: &[f64], (n, reach): (usize, usize), at: impl Fn(usize, usize) -> usize) -> Vec<f64> {
    let mut y = b.to_vec();
    for i in 0..n {
        for k in i.saturating_sub(reach)..i {
            y[i] -= a[at(i, k)] * y[k];
        }
        y[i] /= a[at(i, i)];
    }
    for i in (0..n).rev() {
        for k in i + 1..n.min(i + reach + 1) {
            y[i] -= a[at(k, i)] * y[k];
        }
        y[i] /= a[at(i, i)];
    }
    y
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cholesky_solves() {
        let mut a = vec![4.0, 2.0, 0.6, 2.0, 5.0, 1.0, 0.6, 1.0, 3.0];
        let x = cholesky_solve(&mut a, &[1.0, 2.0, 3.0], 3).unwrap();
        let a = [4.0, 2.0, 0.6, 2.0, 5.0, 1.0, 0.6, 1.0, 3.0];
        for i in 0..3 {
            let s: f64 = (0..3).map(|k| a[i * 3 + k] * x[k]).sum();
            assert!((s - [1.0, 2.0, 3.0][i]).abs() < 1e-12);
        }
        assert!(cholesky_solve(&mut vec![1.0, 2.0, 2.0, 1.0], &[1.0, 1.0], 2).is_none());
    }

    /// Rows that have to do with their neighbours alone are solved to the bit as the whole matrix is.
    #[test]
    fn a_band_is_solved_as_the_whole_is() {
        const N: usize = 9;
        for reach in 0..4 {
            let each = |i: usize, j: usize| if i.abs_diff(j) > reach { 0.0 } else if i == j { 5.0 + i as f64 } else { 1.0 / (1.0 + (i + j) as f64) };
            let mut whole: Vec<f64> = (0..N * N).map(|x| each(x / N, x % N)).collect();
            let b: Vec<f64> = (0..N).map(|i| (i as f64).cos()).collect();
            assert_eq!(Banded::factored(N, reach, each).unwrap().solved(&b), cholesky_solve(&mut whole, &b, N).unwrap(), "{reach} before the diagonal");
        }
        assert!(Banded::factored(2, 1, |i, j| if i == j { 1.0 } else { 2.0 }).is_none());
    }
}

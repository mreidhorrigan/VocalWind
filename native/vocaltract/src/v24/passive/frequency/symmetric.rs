/*
    A complex symmetric system of a network's nodes, factored L D L^T and solved (research/VOCALWIND_REDUCTION_PLAN.md,
    "Stages" 2). At a frequency of the right half plane a passive network's nodes' matrix has a positive definite real
    part, so every leading block of it is nonsingular and no pivot is sought: the order is the network's alone, found
    once (`least_degree`). L is held by its columns and factored row by row, each row from the columns before it that
    reach it (up-looking, along the elimination tree: T. A. Davis 2005, "Algorithm 849: a concise sparse Cholesky
    factorization package", ACM Transactions on Mathematical Software 31(4), 587-591, doi:10.1145/1114268.1114277), so
    rows whose own entries changed are factored again from the first of them, those before it kept (`factor`). */
use super::{Complex, Entries};
use std::collections::BTreeSet;

/**
    The order in which a graph's vertices are eliminated with little fill: of those left the one with the fewest
    neighbours, its neighbours then joined to one another; every vertex of `last` after all the others. */
pub(super) fn least_degree(graph: &[Vec<usize>], last: &[bool]) -> Vec<usize> {
    let mut joined: Vec<BTreeSet<usize>> = graph.iter().map(|near| near.iter().copied().collect()).collect();
    let mut left: BTreeSet<usize> = (0..graph.len()).collect();
    let mut order = Vec::with_capacity(graph.len());
    while let Some(v) = left.iter().copied().min_by_key(|&v| (last[v], joined[v].len())) {
        left.remove(&v);
        let near = std::mem::take(&mut joined[v]);
        for &a in &near {
            joined[a].extend(near.iter().copied().filter(|&b| b != a));
            joined[a].remove(&v);
        }
        order.push(v);
    }
    order
}

/// An entry of L below its diagonal: its row, its column and its value.
#[derive(Clone, Copy, Debug)]
struct Below {
    row: usize,
    column: usize,
    by: Complex,
}

/**
    A symmetric matrix as laid and its factors.

    `diagonal`, `laid`: The matrix: its diagonal, and its entries below it, each at its place among L's.

    `below`, `inverse`: L's entries, column by column and each column's by its rows, and D inverted.

    `columns`: Where each of L's columns begins among its entries.

    `rows`: Where each of L's rows has its entries, the columns ascending.

    `row`: The row being factored (nought between). */
#[derive(Clone, Debug)]
pub(super) struct Symmetric {
    diagonal: Vec<Complex>,
    laid: Vec<Complex>,
    below: Vec<Below>,
    inverse: Vec<Complex>,
    columns: Vec<usize>,
    rows: Vec<Vec<usize>>,
    row: Vec<Complex>,
}

impl Entries for Symmetric {
    /// `v` added at row `i`, column `j`: the entries above the diagonal are those below it, and pass.
    fn add(&mut self, i: usize, j: usize, v: Complex) {
        if i == j {
            self.diagonal[i] += v;
        } else if i > j {
            let row = &self.rows[i];
            let at = row.binary_search_by_key(&j, |&place| self.below[place].column).expect("an entry of the graph the matrix was laid out for");
            self.laid[row[at]] += v;
        }
    }
}

impl Symmetric {
    /**
        A matrix of nought with an entry wherever `graph` joins two vertices, and L's where eliminating them in their
        order joins more: a column's rows are its own neighbours after it and those of every column whose first row
        it is. */
    pub(super) fn new(graph: &[Vec<usize>]) -> Symmetric {
        let n = graph.len();
        let mut reached: Vec<BTreeSet<usize>> = graph.iter().enumerate().map(|(j, near)| near.iter().copied().filter(|&i| i > j).collect()).collect();
        let (mut columns, mut rows, mut below) = (Vec::with_capacity(n), vec![Vec::new(); n], Vec::new());
        for column in 0..n {
            columns.push(below.len());
            let own = std::mem::take(&mut reached[column]);
            for &row in &own {
                rows[row].push(below.len());
                below.push(Below { row, column, by: Complex::ZERO });
            }
            if let Some(&parent) = own.first() {
                reached[parent].extend(own.into_iter().skip(1));
            }
        }
        let nought = vec![Complex::ZERO; n];
        Symmetric { diagonal: nought.clone(), laid: vec![Complex::ZERO; below.len()], below, inverse: nought.clone(), columns, rows, row: nought }
    }

    /// The entries of L below its diagonal.
    pub(super) fn fill(&self) -> usize {
        self.below.len()
    }

    /// Its rows factored from `first` on, those before it as last factored.
    pub(super) fn factor(&mut self, first: usize) {
        let Symmetric { diagonal, laid, below, inverse, columns, rows, row } = self;
        for (k, entries) in rows.iter().enumerate().skip(first) {
            for &place in entries {
                row[below[place].column] = laid[place];
            }
            let mut d = diagonal[k];
            for &place in entries {
                let column = below[place].column;
                let v = std::mem::take(&mut row[column]);
                for above in &below[columns[column]..place] {
                    row[above.row] -= above.by * v;
                }
                let by = v * inverse[column];
                d -= by * v;
                below[place].by = by;
            }
            inverse[k] = d.recip();
        }
    }

    /// `b` made x, with A x = b: down L's columns, by D, and back up them.
    pub(super) fn solve(&self, b: &mut [Complex]) {
        for entry in &self.below {
            let v = b[entry.column];
            b[entry.row] -= entry.by * v;
        }
        for (b, &inverse) in b.iter_mut().zip(&self.inverse) {
            *b = *b * inverse;
        }
        for entry in self.below.iter().rev() {
            let v = b[entry.row];
            b[entry.column] -= entry.by * v;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /**
        A ring of twelve with a branch on each of its nodes, its real parts dominant: solved, A x is b within 1e-14
        of it; no more entries than the ring's one loop fills; and with the last nodes' entries changed, factoring
        from the first of them gives to the bit what factoring the whole gives. */
    #[test]
    fn it_solves_what_it_is_laid_as_and_factors_again_from_where_it_changed() {
        let ring = 12;
        let n = 2 * ring;
        let joins: Vec<[usize; 2]> = (0..ring).flat_map(|i| [[i, (i + 1) % ring], [i, ring + i]]).collect();
        let mut graph = vec![Vec::new(); n];
        for &[a, b] in &joins {
            graph[a].push(b);
            graph[b].push(a);
        }
        let last: Vec<bool> = (0..n).map(|v| v % ring >= 8).collect();
        let order = least_degree(&graph, &last);
        let mut place = vec![0; n];
        for (i, &v) in order.iter().enumerate() {
            place[v] = i;
        }
        let first = last.iter().filter(|&&l| !l).count();
        assert!(order[..first].iter().all(|&v| !last[v]) && order[first..].iter().all(|&v| last[v]));
        let numbered: Vec<Vec<usize>> = order.iter().map(|&v| graph[v].iter().map(|&u| place[u]).collect()).collect();
        let lay = |m: &mut Symmetric, moved: f64| -> Vec<Vec<Complex>> {
            let mut dense = vec![vec![Complex::ZERO; n]; n];
            let mut add = |i: usize, j: usize, v: Complex| {
                m.add(i, j, v);
                dense[i][j] += v;
            };
            for v in 0..n {
                add(place[v], place[v], Complex::new(0.5, 0.2 * v as f64));
            }
            for (e, &[a, b]) in joins.iter().enumerate() {
                let y = Complex::new(1.0 + 0.1 * e as f64, -0.7) * if last[a] && last[b] { moved } else { 1.0 };
                for (i, j, sign) in [(a, a, 1.0), (b, b, 1.0), (a, b, -1.0), (b, a, -1.0)] {
                    add(place[i], place[j], y * sign);
                }
            }
            dense
        };
        let fresh = || Symmetric::new(&numbered);
        let mut whole = fresh();
        let dense = lay(&mut whole, 3.0);
        whole.factor(0);
        assert!(whole.fill() <= joins.len() + ring, "{} entries of {} edges", whole.fill(), joins.len());
        let b: Vec<Complex> = (0..n).map(|i| Complex::new(1.0, i as f64)).collect();
        let mut x = b.clone();
        whole.solve(&mut x);
        for (row, b) in dense.iter().zip(&b) {
            let ax = row.iter().zip(&x).fold(Complex::ZERO, |sum, (&a, &x)| sum + a * x);
            assert!((ax - *b).abs() <= 1e-14 * n as f64 * b.abs(), "{ax:?} for {b:?}");
        }
        let mut again = fresh();
        lay(&mut again, 1.0);
        again.factor(0);
        (again.diagonal, again.laid) = (whole.diagonal.clone(), whole.laid.clone());
        again.factor(first);
        let mut y = b;
        again.solve(&mut y);
        assert!(x == y, "factored again from its first changed row, it is the whole factored");
    }
}

//! Rational subspaces are spanned by primitive integer rows.
use super::{F, Field, Poly, Z, gcd};
use std::collections::BTreeMap;

pub type Rows = Vec<Vec<Z>>;

pub fn primitive(row: &mut [Z]) {
    let Some(first) = row.iter().find(|x| **x != Z::ZERO) else {
        return;
    };
    let mut d = row.iter().fold(Z::ZERO, |d, x| gcd(d, x.clone()));
    if first < &Z::ZERO {
        d = -d;
    }
    for x in row {
        *x /= &d;
    }
}

pub fn basis(mut rows: Rows) -> Rows {
    if rows.is_empty() {
        return rows;
    }
    let mut r = 0;
    for j in 0..rows[0].len() {
        let Some(k) = (r..rows.len()).find(|&i| rows[i][j] != Z::ZERO) else {
            continue;
        };
        rows.swap(k, r);
        primitive(&mut rows[r]);
        let pivot = rows[r].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i == r || row[j] == Z::ZERO {
                continue;
            }
            let c = row[j].clone();
            for (x, y) in row.iter_mut().zip(&pivot) {
                *x = &*x * &pivot[j] - &c * y;
            }
            primitive(row);
        }
        r += 1;
    }
    rows.truncate(r);
    rows
}

pub fn kernel(rows: Rows, width: usize) -> Rows {
    let rows = basis(rows);
    let pivots: Vec<_> = rows
        .iter()
        .map(|r| r.iter().position(|c| *c != Z::ZERO).unwrap())
        .collect();
    let mut result = vec![];
    for j in 0..width {
        if pivots.contains(&j) {
            continue;
        }
        let mut v = vec![Z::ZERO; width];
        v[j] = 1.into();
        for (&i, row) in pivots.iter().zip(&rows) {
            if row[j] != Z::ZERO {
                let a = -&row[j] * &v[j];
                for x in &mut v {
                    *x *= &row[i];
                }
                v[i] = a;
            }
        }
        primitive(&mut v);
        result.push(v);
    }
    result
}

// Keep one common denominator. Repeated denominators need only occur once.
pub(super) fn clear(values: &[F]) -> (Vec<Poly>, Poly) {
    let mut denominators: Vec<&Poly> = vec![];
    for v in values {
        if !v.num.is_zero()
            && v.den.as_integer() != Some(1.into())
            && !denominators.iter().any(|d| d.0 == v.den.0)
        {
            denominators.push(&v.den);
        }
    }
    let den = denominators
        .iter()
        .fold(Poly::integer(1.into()), |p, d| p.mul(d));
    let nums = values
        .iter()
        .map(|v| {
            denominators
                .iter()
                .filter(|d| d.0 != v.den.0)
                .fold(v.num.clone(), |p, d| p.mul(d))
        })
        .collect();
    (nums, den)
}

type SparseRows = Vec<Vec<(usize, Z)>>;

fn dense(rows: SparseRows, width: usize) -> Rows {
    rows.into_iter()
        .map(|entries| {
            let mut row = vec![Z::ZERO; width];
            for (i, c) in entries {
                row[i] = c;
            }
            row
        })
        .collect()
}

impl Field {
    pub fn rows(&self, values: &[F]) -> Rows {
        dense(self.coefficients(&clear(values).0), values.len())
    }

    // A row with one entry forces that coefficient to zero. Discard these
    // columns before allocating a dense matrix. For products of log ratios,
    // for example, different monomials often have disjoint support.
    pub(super) fn monomial_kernel(&self, columns: &[Poly]) -> Rows {
        let mut rows = self.coefficients(columns);
        let mut keep = vec![true; columns.len()];
        for row in &rows {
            if let [(i, _)] = row.as_slice() {
                keep[*i] = false;
            }
        }
        let mut index = vec![];
        let mut width = 0;
        for &keep in &keep {
            index.push(width);
            width += usize::from(keep);
        }
        rows.retain_mut(|row| {
            row.retain(|(i, _)| keep[*i]);
            for (i, _) in &mut *row {
                *i = index[*i];
            }
            !row.is_empty()
        });
        kernel(dense(rows, width), width)
            .into_iter()
            .map(|v| {
                let mut v = v.into_iter();
                keep.iter()
                    .map(|&k| if k { v.next().unwrap() } else { Z::ZERO })
                    .collect()
            })
            .collect()
    }

    fn coefficients(&self, values: &[Poly]) -> SparseRows {
        self.reduced_rows(values, &self.selector)
            .into_values()
            .collect()
    }

    // These columns already contain the selector. Retain the reduced
    // powers for the next multiplication, including their common scale.
    pub(super) fn power_relation(&self, columns: &mut [Poly]) -> Option<Vec<Z>> {
        let rows = self.reduced_rows(columns, &Poly::integer(1.into()));
        columns.fill(Poly::default());
        for (m, entries) in &rows {
            for (i, c) in entries {
                columns[*i].0.insert(m.clone(), c.clone());
            }
        }
        let width = columns.len();
        kernel(dense(rows.into_values().collect(), width), width).pop()
    }

    // Tag columns before reducing to keep a common scale through radicals.
    fn reduced_rows(&self, values: &[Poly], scale: &Poly) -> BTreeMap<Vec<usize>, Vec<(usize, Z)>> {
        let tags = self.nodes.len() + 1; // index nodes.len() is a free parameter
        let mut sum = Poly::default();
        for (i, v) in values.iter().enumerate() {
            for (m, c) in &v.0 {
                let mut m = m.clone();
                m.push(tags + i);
                sum.0.insert(m, c.clone());
            }
        }
        let p = sum.mul(scale).reduce(&self.rules);
        let mut rows = BTreeMap::new();
        for (mut m, c) in p.0 {
            let j = m.pop().unwrap() - tags;
            rows.entry(m).or_insert_with(Vec::new).push((j, c));
        }
        rows
    }

    pub fn zero(&self, value: &F) -> bool {
        self.vanishes(&value.num)
    }

    fn vanishes(&self, p: &Poly) -> bool {
        p.is_zero() || p.mul(&self.selector).reduce(&self.rules).is_zero()
    }

    // Coordinates of df in the basis omega_i = dx_i - dy_i/y_i. Reverse
    // differentiation also works at dependent steps: omega is Q-linear
    // in the argument so its coordinates are the known relation weights.
    pub fn differential(&self, value: &F) -> Vec<F> {
        let mut work: Vec<_> = (0..self.nodes.len()).map(|i| partial(value, i)).collect();
        let mut out = vec![F::constant(0); self.pairs.len()];
        for (i, node) in self.nodes.iter().enumerate().rev() {
            if work[i].num.is_zero() {
                continue;
            }
            let mut c = work[i].clone();
            if !node.log {
                c = c.mul(&F::variable(i));
            }
            let weight = if node.log { c.clone() } else { c.neg() };
            for (v, k) in out.iter_mut().zip(&node.coords) {
                if *k != Z::ZERO {
                    *v = v.add(
                        &weight
                            .mul(&F::constant(k.clone()))
                            .mul(&F::constant(node.divisor.clone()).inverse()),
                    );
                }
            }
            if node.log {
                c = c.mul(&node.arg.clone().inverse());
            }
            for (j, w) in work[..i].iter_mut().enumerate() {
                let d = partial(&node.arg, j);
                if !d.num.is_zero() {
                    *w = w.add(&c.mul(&d));
                }
            }
        }
        out
    }

    pub fn support(&self, target: &F) -> Rows {
        let mut space = basis(self.rows(&self.differential(target)));
        loop {
            let old = space.len();
            for i in 0..old {
                let x = self.sum(&space[i]);
                space.extend(self.rows(&self.differential(&x)));
            }
            space = basis(space);
            if space.len() == old {
                return space;
            }
        }
    }

    pub(super) fn independent_indices(&self, tuple: &[F]) -> Vec<usize> {
        self.eliminate(tuple, 0..tuple.len()).0
    }

    // Reduce [differentials | identity] over the field, pivoting only in the
    // left block. On a dependent row the nonzero entries on the right name
    // its fundamental circuit. Scaling each differential does not affect it.
    pub(super) fn eliminate(
        &self,
        tuple: &[F],
        order: impl IntoIterator<Item = usize>,
    ) -> (Vec<usize>, Vec<(usize, Vec<usize>)>) {
        let n = self.pairs.len();
        let mut pivots: Vec<(usize, Vec<Poly>)> = vec![];
        let mut free = vec![];
        let mut dependent = vec![];
        for i in order {
            let mut row = clear(&self.differential(&tuple[i])).0;
            row.resize(n + tuple.len(), Poly::default());
            row[n + i] = Poly::integer(1.into());
            for (j, pivot) in &pivots {
                if self.vanishes(&row[*j]) {
                    continue;
                }
                let c = row[*j].clone();
                for (x, y) in row.iter_mut().zip(pivot) {
                    *x = x.mul(&pivot[*j]).sub(&y.mul(&c));
                }
            }
            if let Some(j) = row[..n].iter().position(|x| !self.vanishes(x)) {
                pivots.push((j, row));
                free.push(i);
            } else {
                let support = (0..tuple.len())
                    .filter(|&k| !self.vanishes(&row[n + k]))
                    .collect();
                dependent.push((i, support));
            }
        }
        (free, dependent)
    }

    // The extension degree only needs the nonrational algebraic generators.
    pub fn split(&self, values: &[F]) -> (Vec<F>, Vec<F>) {
        let (basis, dependent) = self.eliminate(values, 0..values.len());
        let free = basis.iter().map(|&i| values[i].clone()).collect();
        let mut algebraic = vec![];
        for (i, _) in dependent {
            let v = &values[i];
            if !self.zero(v) && kernel(self.rows(&[F::constant(1), v.clone()]), 2).is_empty() {
                algebraic.push(v.clone());
            }
        }
        (free, algebraic)
    }
}

fn partial(f: &F, i: usize) -> F {
    let num = f
        .num
        .derivative(i)
        .mul(&f.den)
        .sub(&f.den.derivative(i).mul(&f.num));
    F {
        num,
        den: f.den.mul(&f.den),
    }
}

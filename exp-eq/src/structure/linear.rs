//! Rational subspaces are spanned by primitive integer rows.
use super::{F, Field, Z, gcd};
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

impl Field {
    // Tag columns before clearing denominators and reducing. Every column
    // must pick up the same factor, including during radical reduction.
    pub fn rows(&self, values: &[F]) -> Rows {
        let tags = self.nodes.len() + 1; // index nodes.len() is a free parameter
        let mut sum = F::constant(0);
        for (i, v) in values.iter().enumerate() {
            if !v.num.is_zero() {
                sum = sum.add(&v.mul(&F::variable(tags + i)));
            }
        }
        let p = sum.num.mul(&self.selector).reduce(&self.rules);
        let mut rows = BTreeMap::new();
        for (mut m, c) in p.0 {
            let j = m.pop().unwrap() - tags;
            rows.entry(m).or_insert_with(|| vec![Z::ZERO; values.len()])[j] = c;
        }
        rows.into_values().collect()
    }

    pub fn zero(&self, value: &F) -> bool {
        value.num.mul(&self.selector).reduces_to_zero(&self.rules)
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

    // Split a generating tuple into a transcendence basis and the remaining
    // algebraic generators by elimination on differentials over the field.
    pub fn split(&self, values: &[F]) -> (Vec<F>, Vec<F>) {
        let mut free = vec![];
        let mut algebraic = vec![];
        let mut pivots: Vec<(usize, Vec<F>)> = vec![];
        for v in values {
            let mut row = self.differential(v);
            for (j, pivot) in &pivots {
                if self.zero(&row[*j]) {
                    continue;
                }
                let c = row[*j].clone();
                for (x, y) in row.iter_mut().zip(pivot) {
                    *x = x.mul(&pivot[*j]).add(&y.mul(&c).neg());
                }
            }
            if let Some(j) = row.iter().position(|x| !self.zero(x)) {
                pivots.push((j, row));
                free.push(v.clone());
            } else if !self.zero(v) && kernel(self.rows(&[F::constant(1), v.clone()]), 2).is_empty()
            {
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

//! Multiplicative relations, first modulo algebraic constants, then among them.
use super::{
    F, Field, Interval, Z,
    linear::{Rows, kernel, primitive},
    polynomial::degree,
    product,
};

impl Field {
    pub fn log_relation(&self, y: &F) -> Option<Vec<Z>> {
        let mut ys: Vec<_> = self.pairs.iter().map(|p| p.y.clone()).collect();
        ys.push(y.clone());
        let logs: Vec<_> = ys
            .iter()
            .map(|v| {
                self.differential(v)
                    .into_iter()
                    .map(|d| d.mul(&v.clone().inverse()))
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut equations = vec![];
        for i in 0..self.pairs.len() {
            equations.extend(self.rows(&logs.iter().map(|v| v[i].clone()).collect::<Vec<_>>()));
        }
        // d log(product) = 0 iff the product is algebraic over Q.
        let mut space = kernel(equations, ys.len());
        if space.iter().all(|v| v.last().unwrap() == &Z::ZERO) {
            return None;
        }
        if space.len() > 1 {
            // Every relation also holds between the absolute norms to Q.
            let mut norms = vec![];
            for v in &space {
                let a = product(&ys, v);
                let p = self.minimal(&[], &a);
                let n = degree(&p, 0);
                let top = Z::from(p.0[&vec![0; n]].magnitude().clone());
                let bottom = Z::from(p.0[&vec![]].magnitude().clone());
                norms.push((bottom, top, self.degree / n));
            }
            let bases = coprime(
                norms
                    .iter()
                    .flat_map(|(a, b, _)| [a.clone(), b.clone()])
                    .collect(),
            );
            let rows = bases
                .iter()
                .map(|base| {
                    norms
                        .iter()
                        .map(|(a, b, n)| {
                            Z::from(multiplicity(a.clone(), base) - multiplicity(b.clone(), base))
                                * n
                        })
                        .collect()
                })
                .collect();
            space = kernel(rows, space.len())
                .iter()
                .map(|v| combine(&space, v))
                .collect();
            if space.iter().all(|v| v.last().unwrap() == &Z::ZERO) {
                return None;
            }
        }
        if space.len() == 1 {
            let v = space.pop().unwrap();
            return self
                .zero(&product(&ys, &v).add(&F::constant(-1)))
                .then_some(v);
        }
        let constants: Vec<_> = space.iter().map(|v| product(&ys, v)).collect();
        let v = self.algebraic_relation(&constants)?;
        Some(combine(&space, &v))
    }

    // The remaining constants lie in a number field of degree at most D.
    // A height gap and pigeonhole give a finite box for a primitive relation.
    fn algebraic_relation(&self, c: &[F]) -> Option<Vec<Z>> {
        for (i, x) in c.iter().enumerate() {
            if self.zero(&x.add(&F::constant(-1))) {
                let mut v = vec![Z::ZERO; c.len()];
                v[i] = 1.into();
                return Some(v);
            }
        }
        let mut height = Z::ZERO;
        for x in c {
            let p = self.minimal(&[], x);
            let norm: Z = p.0.values().map(|a| Z::from(a.magnitude().clone())).sum();
            height += norm.bits();
        }
        let boxes = ((height * self.degree) << (self.degree + 1)) + Z::from(1);
        let bound = (1..c.len()).fold(Z::from(1), |a, _| a * &boxes);
        let mut bits = 40;
        let logs = loop {
            if let Some(vals) = self.intervals(bits)
                && let Some(logs) = c
                    .iter()
                    .map(|x| {
                        let y = super::evaluate(x, &vals, bits)?;
                        (y.excludes_zero() && !y.negative()).then(|| y.ln())
                    })
                    .collect::<Option<Vec<_>>>()
            {
                break logs;
            }
            bits *= 2;
        };
        let mut v = vec![Z::ZERO; c.len()];
        loop {
            let mut i = 0;
            loop {
                if i == v.len() {
                    return None;
                }
                if v[i] != -&bound {
                    v[i] = if v[i] > Z::ZERO { -&v[i] } else { 1 - &v[i] };
                    break;
                }
                v[i] = Z::ZERO;
                i += 1;
            }
            if v.iter().find(|x| **x != Z::ZERO).unwrap() < &Z::ZERO {
                continue;
            }
            let sum = v
                .iter()
                .zip(&logs)
                .fold(Interval::integer(&Z::ZERO, bits), |a, (m, x)| {
                    a.add(&x.mul(&Interval::integer(m, bits)))
                });
            if !sum.excludes_zero() && self.zero(&product(c, &v).add(&F::constant(-1))) {
                return Some(v);
            }
        }
    }
}

fn combine(space: &Rows, coeffs: &[Z]) -> Vec<Z> {
    let mut v = vec![Z::ZERO; space[0].len()];
    for (row, k) in space.iter().zip(coeffs) {
        for (x, y) in v.iter_mut().zip(row) {
            *x += y * k;
        }
    }
    primitive(&mut v);
    v
}

// Split overlapping factors by gcd instead of factoring integers.
pub(super) fn gcd(mut a: Z, mut b: Z) -> Z {
    while b != Z::ZERO {
        let r = a % &b;
        (a, b) = (b, r);
    }
    Z::from(a.magnitude().clone())
}

fn coprime(mut pending: Vec<Z>) -> Vec<Z> {
    let mut bases: Vec<Z> = vec![];
    'next: while let Some(n) = pending.pop() {
        if n <= 1.into() || bases.contains(&n) {
            continue;
        }
        for (i, b) in bases.iter().enumerate() {
            let d = gcd(b.clone(), n.clone());
            if d > 1.into() {
                pending.extend([n / &d, bases.swap_remove(i) / &d, d]);
                continue 'next;
            }
        }
        bases.push(n);
    }
    bases.sort();
    bases
}

fn multiplicity(mut n: Z, base: &Z) -> isize {
    let mut k = 0;
    while &n % base == Z::ZERO {
        n /= base;
        k += 1;
    }
    k
}

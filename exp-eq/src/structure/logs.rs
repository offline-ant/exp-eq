//! Multiplicative relations, first modulo algebraic constants, then among them.
use super::{
    F, Field, Z,
    linear::{Rows, kernel, primitive},
    product,
};

pub(super) enum Root {
    Existing(F),
    Independent,
}

impl Field {
    // In a tower of square roots of positive rationals, square classes over
    // F₂ decide whether to reuse a product or to double the degree. Outside
    // this case return None so the general component selector runs instead.
    pub(super) fn rational_root(&self, value: &F) -> Option<Root> {
        let integer = |v: &F| Some(v.num.as_integer()? * v.den.as_integer()?);
        let mut radicands = vec![integer(value)?];
        let mut roots = vec![];
        for (i, rule) in self.rules.iter().enumerate() {
            if let Some(rule) = rule {
                if rule.degree != 2 {
                    return None;
                }
                radicands.push(integer(&rule.value)?);
                roots.push((i, &rule.value));
            }
        }
        // Clear the new class (bit 0) using previous classes. Coprime
        // nonsquares are independent mod squares, without prime factoring.
        // The degree 2^roots.len() fits usize, so the coefficient bits fit.
        let mut rows = vec![];
        for b in coprime(radicands.clone()) {
            if b.sqrt().pow(2) == b {
                continue;
            }
            let row = radicands.iter().enumerate().fold(0usize, |row, (i, n)| {
                row | ((multiplicity(n.clone(), &b) as usize & 1) << i)
            });
            rows.push(row);
        }
        for i in 0..roots.len() {
            let bit = 2usize << i;
            let j = i + rows[i..].iter().position(|row| row & bit != 0).unwrap();
            rows.swap(i, j);
            let pivot = rows[i];
            for (j, row) in rows.iter_mut().enumerate() {
                if i != j && *row & bit != 0 {
                    *row ^= pivot;
                }
            }
        }
        if rows[roots.len()..].iter().any(|r| r & 1 != 0) {
            return Some(Root::Independent);
        }
        let mut root = F::constant(1);
        let mut square = value.clone();
        for ((i, radicand), row) in roots.into_iter().zip(rows) {
            if row & 1 != 0 {
                root = root.mul(&F::variable(i));
                square = square.mul(&radicand.clone().inverse());
            }
        }
        let square = super::normalize(square);
        let a = square.num.as_integer()?.sqrt();
        let b = square.den.as_integer()?.sqrt();
        assert_eq!(a.pow(2), square.num.as_integer()?);
        assert_eq!(b.pow(2), square.den.as_integer()?);
        Some(Root::Existing(
            root.mul(&F::constant(a)).mul(&F::constant(b).inverse()),
        ))
    }

    pub fn log_relation(&self, y: &F) -> Option<Vec<Z>> {
        // A repeated radical, for example, starts with the same logarithm.
        if let Some(i) = self
            .pairs
            .iter()
            .position(|p| p.y.num.0 == y.num.0 && p.y.den.0 == y.den.0)
        {
            let mut v = vec![Z::ZERO; self.pairs.len()];
            v[i] = 1.into();
            v.push((-1).into());
            return Some(v);
        }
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
        let space = kernel(equations, ys.len());
        // kernel uses free columns in order. Only the last vector can
        // involve the new argument, and only if its column is free.
        let last = space.last()?;
        if last.last().unwrap() == &Z::ZERO {
            return None;
        }
        let constants: Vec<_> = space.iter().map(|v| product(&ys, v)).collect();
        // Products from the other rows are independent: any relation
        // would give one between the previously independent arguments.
        let relation = self.algebraic_relation(&constants)?;
        Some(combine(&space, &relation))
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

#[cfg(test)]
mod tests {
    use super::*;

    fn relations(input: &str) -> Rows {
        let (program, targets) = crate::tex::tuple(input).unwrap();
        let (field, values) = Field::build(&program).unwrap();
        let logs: Vec<_> = targets.iter().map(|t| t.substitute(&values)).collect();
        kernel(field.rows(&logs), logs.len())
    }

    #[test]
    fn split_primes_and_units() {
        let logs = r"\ln(7),\ln(2+\sqrt{2}),\ln(3+\sqrt{2}),\ln(4+\sqrt{2})";
        assert_eq!(relations(logs), [[1, 1, -1, -1].map(Z::from)]);

        // The last argument differs from the product of the first two by
        // the unit 1+sqrt(2). Neither norms nor unique primes decide this.
        let logs = r"\ln((3+\sqrt{2})/(3-\sqrt{2})),
                    \ln((5+\sqrt{2})/(5-\sqrt{2})),
                    \ln((17+8\sqrt{2})(1+\sqrt{2})/(17-8\sqrt{2}))";
        assert!(relations(logs).is_empty());
    }

    #[test]
    fn tiny_nonzero_log_does_not_certify_a_relation() {
        let q = r"(100000000000000000000+\sqrt{2})/(100000000000000000000-\sqrt{2})";
        assert!(relations(&format!(r"\ln({q}),\ln((1+\sqrt{{2}}){q})")).is_empty());
    }

    #[test]
    fn first_relation_in_a_quadratic_family() {
        let logs = (2..=28)
            .map(|k| format!(r"\ln({k}+\sqrt{{2}})"))
            .collect::<Vec<_>>()
            .join(",");
        let mut v = vec![Z::ZERO; 27];
        for (k, m) in [(2, 1), (3, -2), (4, -1), (5, 1), (10, 1), (11, 1), (28, -1)] {
            v[k - 2] = m.into();
        }
        assert_eq!(relations(&logs), [v]);
    }
}

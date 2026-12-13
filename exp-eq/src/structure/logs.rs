//! Multiplicative relations, first modulo algebraic constants, then among them.
use super::{
    F, Field, Interval, Z,
    linear::{Rows, kernel, primitive},
    polynomial::degree,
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
        self.algebraic_relation(&ys, space)
    }

    fn algebraic_relation(&self, ys: &[F], space: Rows) -> Option<Vec<Z>> {
        let mut constants = vec![];
        let mut height = Z::ZERO;
        for v in space {
            let x = product(ys, &v);
            if self.zero(&x.add(&F::constant(-1))) {
                return Some(v);
            }
            let p = self.minimal(&[], &x);
            let norm: Z = p.0.values().map(|a| Z::from(a.magnitude().clone())).sum();
            height += norm.bits();
            let denominator = Z::from(p.0[&vec![]].magnitude().clone());
            constants.push((denominator, x, v));
        }
        // Absolute norm one makes the primitive polynomial's constant and
        // leading coefficients equal up to sign. A prime in just one of
        // these denominators makes every other constant a local unit, so
        // this constant cannot occur in a relation. Repeat after deletion.
        let bases = coprime(constants.iter().map(|(a, _, _)| a.clone()).collect());
        loop {
            let n = constants.len();
            for b in &bases {
                let mut hits = (0..constants.len()).filter(|&i| &constants[i].0 % b == Z::ZERO);
                if let (Some(i), None) = (hits.next(), hits.next()) {
                    constants.swap_remove(i);
                }
            }
            if constants.len() == n {
                break;
            }
        }
        if constants.len() <= 1
            || constants
                .iter()
                .all(|(_, _, v)| v.last().unwrap() == &Z::ZERO)
        {
            return None;
        }
        let (c, space): (Vec<_>, Rows) = constants.into_iter().map(|(_, x, v)| (x, v)).unzip();
        // A height gap and pigeonhole give a finite box for a primitive relation.
        let boxes = ((height * self.degree) << (self.degree + 1)) + Z::from(1);
        let bound = (1..c.len()).fold(Z::from(1), |a, _| a * &boxes);
        let mut bits = 40;
        loop {
            if let Some(vals) = self.intervals(bits)
                && let Some(logs) = c
                    .iter()
                    .map(|x| {
                        let y = super::evaluate(x, &vals, bits)?;
                        (y.excludes_zero() && !y.negative()).then(|| y.ln())
                    })
                    .collect::<Option<Vec<_>>>()
            {
                let v = candidate(&logs, &bound)?;
                // A spurious approximation can have enormous exponents.
                // Increase the work limit with precision; only accept exactly.
                let limit = Z::from(bits);
                if v.iter().all(|x| x.magnitude() <= limit.magnitude())
                    && self.zero(&product(&c, &v).add(&F::constant(-1)))
                {
                    return Some(combine(&space, &v));
                }
            }
            bits *= 2;
        }
    }
}

// With W the largest interval width, a_i = trunc(lo_i/W) differs from
// 2^bits log(c_i)/W by at most 2. Thus a relation |m_i| <= B gives a
// lattice vector (m, m.a) of squared length at most (r + 4r²) B².
fn candidate(logs: &[Interval], bound: &Z) -> Option<Vec<Z>> {
    let r = logs.len();
    let width = logs
        .iter()
        .map(Interval::endpoints)
        .map(|(l, h)| h - l)
        .max()
        .unwrap()
        .max(1.into());
    let mut basis = vec![];
    for (i, x) in logs.iter().enumerate() {
        let mut row = vec![Z::ZERO; r];
        row[i] = 1.into();
        row.push(x.endpoints().0 / &width);
        basis.push(row);
    }
    let d = reduce(&mut basis);
    // The last nonzero basis coefficient gives a projection at least as
    // long as that Gram-Schmidt vector. This can rule out the entire box.
    let limit = bound * bound * r * (4 * r + 1);
    if d.windows(2).all(|p| p[1] > &p[0] * &limit) {
        return None;
    }
    // Successive squared lengths drop by at most a factor of two. Hence
    // the first row stays bounded whenever the box cannot be excluded.
    // As the scale grows only true relations can stay bounded.
    let mut first = basis.swap_remove(0);
    first.pop();
    Some(first)
}

fn dot(a: &[Z], b: &[Z]) -> Z {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

// Integer LLL. d[i] is the Gram determinant of the first i rows and
// q[i] = d[i] b_i^*, so ||b_i^*||² = d[i+1]/d[i].
fn reduce(basis: &mut [Vec<Z>]) -> Vec<Z> {
    let mut d = vec![Z::from(1)];
    let mut q: Rows = vec![];
    while q.len() < basis.len() {
        let i = q.len();
        let (prefix, rest) = basis.split_at_mut(i);
        let b = &mut rest[0];
        for j in (0..i).rev() {
            let a = dot(b, &q[j]);
            let half = &d[j + 1] >> 1;
            let k = if a < Z::ZERO { a - half } else { a + half } / &d[j + 1];
            if k != Z::ZERO {
                for (x, y) in b.iter_mut().zip(&prefix[j]) {
                    *x -= &k * y;
                }
            }
        }
        let mut v = b.clone();
        for j in 0..i {
            let a = dot(b, &q[j]);
            for (x, y) in v.iter_mut().zip(&q[j]) {
                *x = (&*x * &d[j + 1] - &a * y) / &d[j];
            }
        }
        let next = dot(b, &v);
        // After rounding the adjacent projection to within 1/2, a swap
        // reduces d[i] to less than 3/4 of its value; all other Gram
        // determinants stay fixed. Their positive integer product descends.
        if i > 0 && 2 * &next * &d[i - 1] < &d[i] * &d[i] {
            basis.swap(i - 1, i);
            q.pop();
            d.pop();
        } else {
            q.push(v);
            d.push(next);
        }
    }
    d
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
        let (field, values) = Field::build(program).unwrap();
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

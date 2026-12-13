//! Decide multiplicative dependence of positive algebraic numbers with
//! independent prefix. Each prime gives discrete logs modulo p−1. Project
//! to separate matrices over F_q, one for each prime q dividing p−1.
//! Full rank certifies independence. Full prefix rank gives the only
//! possible relation modulo q, normalized to last coefficient one.
use super::{
    F, Field, Instruction, Poly, Z, gcd,
    ideal::normal_form,
    linear::{clear, kernel, primitive},
    normalize,
    report::{fraction, polynomial},
};
use std::{collections::BTreeMap, fmt::Write};

// Prime and residue values fit u32; products and multiply-adds fit u64.
fn pow(mut x: u64, mut n: u64, p: u64) -> u64 {
    let mut y = 1;
    while n > 0 {
        if n & 1 == 1 {
            y = y * x % p;
        }
        x = x * x % p;
        n >>= 1;
    }
    y
}

fn residue(z: &Z, p: u64) -> u64 {
    let r = i64::try_from(z % p).unwrap();
    r.rem_euclid(p as i64) as u64
}

fn odd_primes() -> impl Iterator<Item = u64> {
    (3..=u32::MAX)
        .step_by(2)
        .map(u64::from)
        .filter(|p| !(3..=p.isqrt()).step_by(2).any(|d| p % d == 0))
}

fn factors(mut n: u64) -> Vec<u64> {
    let mut out = vec![];
    let mut d = 2;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

fn logarithms(p: u64, orders: &[u64]) -> Vec<u64> {
    let g = (2..p)
        .find(|&g| orders.iter().all(|q| pow(g, (p - 1) / q, p) != 1))
        .unwrap();
    let mut table = vec![0; p as usize];
    let mut x = 1;
    for i in 0..p - 1 {
        table[x as usize] = i;
        x = x * g % p;
    }
    table
}

// Exactly one variable t may occur in the common presentation. A single
// root r must be used for ALL columns, including for dependent inputs.
fn eval(f: &Poly, p: u64, r: u64) -> u64 {
    f.0.iter().fold(0, |sum, (m, c)| {
        (sum + m.iter().fold(residue(c, p), |a, _| a * r % p)) % p
    })
}

fn image(x: &F, p: u64, r: u64) -> Option<u64> {
    let (a, b) = (eval(&x.num, p, r), eval(&x.den, p, r));
    (a != 0 && b != 0).then(|| a * pow(b, p - 2, p) % p)
}

enum Generator {
    Rational,
    SquareRoot(F),
    Primitive { k: usize, polynomial: Poly },
}

impl Generator {
    fn roots(&self, p: u64) -> Vec<u64> {
        match self {
            Self::Rational => vec![0],
            Self::SquareRoot(d) => {
                let Some(a) = image(d, p, 0) else {
                    return vec![];
                };
                (1..p).filter(|r| r * r % p == a).collect()
            }
            Self::Primitive { polynomial, .. } => {
                let mut coefficients = vec![0; polynomial.0.last_key_value().unwrap().0.len() + 1];
                for (m, c) in &polynomial.0 {
                    coefficients[m.len()] = residue(c, p);
                }
                if coefficients.last() == Some(&0) {
                    return vec![];
                }
                (0..p)
                    .filter(|&r| coefficients.iter().rev().fold(0, |v, c| (v * r + c) % p) == 0)
                    .collect()
            }
        }
    }
}

fn univariate(coeffs: &[Z]) -> Poly {
    Poly(
        coeffs
            .iter()
            .enumerate()
            .filter(|(_, c)| **c != Z::ZERO)
            .map(|(j, c)| (vec![0; j], c.clone()))
            .collect(),
    )
}

impl Field {
    fn simple_generator(&self, args: &[F]) -> Option<Generator> {
        let mut vars = args
            .iter()
            .flat_map(|x| x.num.0.keys().chain(x.den.0.keys()))
            .flatten();
        let Some(&i) = vars.next() else {
            return Some(Generator::Rational);
        };
        let rule = self.rules[i].as_ref()?;
        if rule.degree != 2 || vars.any(|&j| j != i) {
            return None;
        }
        // A rational square would admit spurious conjugate choices.
        let x = &rule.value;
        let n = x.num.as_integer()? * x.den.as_integer()?;
        (n > Z::ZERO && n.sqrt().pow(2) != n).then(|| Generator::SquareRoot(x.clone()))
    }

    // Called only for algebraic args. The field's own primitive element
    // is over Q(T), not necessarily algebraic over Q. Instead try Horner
    // sums of these arguments. All but finitely many k separate every pair
    // of embeddings of their joint number field. The power basis then
    // spans all arguments, which also certifies that we can stop.
    fn number_field(&self, args: &[F]) -> (Generator, Vec<F>) {
        if let Some(generator) = self.simple_generator(args) {
            // In the quadratic case rename the sole variable to t (index 0).
            let rename = |p: &Poly| {
                Poly(
                    p.0.iter()
                        .map(|(m, c)| (vec![0; m.len()], c.clone()))
                        .collect(),
                )
            };
            let columns = args
                .iter()
                .map(|x| F {
                    num: rename(&x.num),
                    den: rename(&x.den),
                })
                .collect();
            return (generator, columns);
        }
        let (nums, den) = clear(args);
        for k in 1usize.. {
            let minus_k = Poly::integer(-Z::from(k));
            let num = nums
                .iter()
                .fold(Poly::default(), |s, x| x.clone().sub(&s.mul(&minus_k)));
            // Each step may clear new radical denominators. Column zero
            // tracks the common scale, starting with the field selector.
            let mut columns = vec![self.selector.clone()];
            let (polynomial, d) = loop {
                let next = columns.last().unwrap().mul(&num);
                if den.as_integer() != Some(1.into()) {
                    for x in &mut columns {
                        *x = x.mul(&den);
                    }
                }
                columns.push(next);
                if let Some(c) = self.power_relation(&mut columns) {
                    columns.pop();
                    let d = columns.len();
                    let scale = columns[0].clone();
                    for x in &mut columns {
                        *x = x.mul(&den);
                    }
                    columns.extend(nums.iter().map(|x| x.mul(&scale)));
                    break (univariate(&c), d);
                }
            };
            let rows = self.monomial_kernel(&columns);
            if rows.len() != args.len() {
                continue;
            }
            // Powers 1,...,t^(d-1) pivot. Each free column, in input order,
            // yields a_i = -(sum_{j<d} row[j] t^j) / row[d+i].
            let coordinates = rows
                .into_iter()
                .enumerate()
                .map(|(i, row)| {
                    normalize(F {
                        num: univariate(&row[..d]),
                        den: Poly::integer(-&row[d + i]),
                    })
                })
                .collect();
            return (Generator::Primitive { k, polynomial }, coordinates);
        }
        unreachable!()
    }
}

// Echelon form with normalized pivots. Store only rank-increasing witnesses.
#[derive(Default)]
struct Matrix {
    pivots: BTreeMap<usize, Vec<u64>>,
    points: Vec<(u64, u64)>,
}

impl Matrix {
    fn insert(&mut self, logs: &[u64], q: u64, point: (u64, u64)) -> bool {
        let mut row: Vec<_> = logs.iter().map(|a| a % q).collect();
        for i in 0..row.len() {
            let c = row[i];
            if c == 0 {
                continue;
            }
            let Some(pivot) = self.pivots.get(&i) else {
                let inverse = pow(c, q - 2, q);
                for x in &mut row[i..] {
                    *x = *x * inverse % q;
                }
                self.pivots.insert(i, row);
                self.points.push(point);
                return true;
            };
            for (x, y) in row[i..].iter_mut().zip(&pivot[i..]) {
                *x = (*x + (q - c) * y) % q;
            }
        }
        false
    }

    // All columns but the last pivot. A true primitive relation has last
    // entry invertible mod q: otherwise every entry would vanish mod q.
    fn ratios(&self, q: u64) -> Vec<u64> {
        let n = self.pivots.len();
        let mut x = vec![1; n + 1];
        for (&i, row) in self.pivots.iter().rev() {
            x[i] = row[i + 1..]
                .iter()
                .zip(&x[i + 1..])
                .fold(0, |a, (b, c)| (a + (q - b) * c) % q);
        }
        x.pop();
        x
    }
}

// In a purely transcendental field we can specialize *all* the earlier
// generators freely. Use one point for the whole row. The verifier checks
// each character directly, without computing discrete logarithms.
pub(super) fn characters(ys: &[F]) -> Result<String, String> {
    let n = ys.len();
    let mut matrices = BTreeMap::<u64, (Matrix, String)>::new();
    let mut samples = super::proof::samples();
    let constant = ys
        .iter()
        .all(|y| y.num.as_integer().is_some() && y.den.as_integer().is_some());
    for p in odd_primes().take(256) {
        let orders = factors(p - 1);
        let table = logarithms(p, &orders);
        for trial in 0..if constant { 1 } else { 2 * n } {
            let point: Vec<_> = (1..n).map(|_| samples.next().unwrap() % p).collect();
            let eval = |f: &Poly| {
                f.0.iter().fold(0, |s, (m, c)| {
                    (s + m.iter().fold(residue(c, p), |v, &i| v * point[i] % p)) % p
                })
            };
            let Some(logs) = ys
                .iter()
                .map(|y| {
                    let a = eval(&y.num);
                    let b = eval(&y.den);
                    (a != 0 && b != 0).then(|| table[(a * pow(b, p - 2, p) % p) as usize])
                })
                .collect::<Option<Vec<_>>>()
            else {
                continue;
            };
            for &q in &orders {
                let (matrix, rows) = matrices.entry(q).or_default();
                if !matrix.insert(&logs, q, (p, trial as u64)) {
                    continue;
                }
                let w = table.iter().position(|&k| k == (p - 1) / q).unwrap();
                write!(rows, " ; {p} {w} at").unwrap();
                for x in &point {
                    write!(rows, " {x}").unwrap();
                }
                rows.push_str(" =>");
                for k in &logs {
                    write!(rows, " {}", k % q).unwrap();
                }
                if matrix.points.len() == n {
                    return Ok(format!("characters {q}{rows}"));
                }
            }
        }
    }
    Err("no full-rank modular character witness found".into())
}

// Rational reconstruction by extended Euclid. For 2*h² < m at most one
// reduced fraction with |numerator|, denominator <= h can map to x.
fn reconstruct(x: &Z, m: &Z, h: &Z) -> Option<(Z, Z)> {
    let (mut a, mut b) = (m.clone(), x.clone());
    let (mut s, mut t) = (Z::ZERO, Z::from(1));
    while b > *h {
        let k = &a / &b;
        (a, b) = (b.clone(), a - &k * b);
        (s, t) = (t.clone(), s - k * t);
    }
    if t.magnitude() > h.magnitude() || gcd(b.clone(), t.clone()) != 1.into() {
        return None;
    }
    Some(if t < Z::ZERO { (-b, -t) } else { (b, t) })
}

struct Crt {
    modulus: Z,
    residues: Vec<Z>,
}

impl Crt {
    // Each distinct order contributes once, when the prefix reaches full
    // rank. On dependent inputs all these projections are compatible.
    fn add(&mut self, q: u64, ratios: Vec<u64>) {
        let inverse = pow(residue(&self.modulus, q), q - 2, q);
        for (x, r) in self.residues.iter_mut().zip(ratios) {
            let delta = (r + q - residue(x, q)) % q;
            *x += &self.modulus * (delta * inverse % q);
        }
        self.modulus *= q;
    }

    fn candidate(&self) -> Option<Vec<Z>> {
        let h = ((&self.modulus - 1u32) >> 1usize).sqrt();
        let mut den = Z::from(1);
        let mut parts = vec![];
        for x in &self.residues {
            let (a, b) = reconstruct(x, &self.modulus, &h)?;
            den *= &b / gcd(den.clone(), b.clone());
            parts.push((a, b));
        }
        let mut v: Vec<_> = parts.into_iter().map(|(a, b)| (&den / b) * a).collect();
        v.push(den);
        primitive(&mut v);
        Some(v)
    }
}

// Canonical power-basis coordinates with a single integer denominator.
// A polynomial denominator B occurs for inverses and quadratic fractions.
// Solve B * y = A mod f once, before entering the powering loop.
fn canonical(mut x: F, f: &Poly) -> F {
    let d = f.0.last_key_value().unwrap().0.len();
    let reduce = |p: &Poly| normal_form(p, std::slice::from_ref(f));
    if x.den.as_integer().is_none() {
        let mut terms = vec![];
        let t = F::variable(0).num;
        for _ in 0..d {
            terms.push(reduce(&x.den));
            x.den = x.den.mul(&t);
        }
        terms.push(reduce(&x.num));
        let mut rows = vec![vec![Z::ZERO; d + 1]; d];
        for (j, p) in clear(&terms).0.into_iter().enumerate() {
            for (m, c) in p.0 {
                rows[m.len()][j] = c;
            }
        }
        let mut v = kernel(rows, d + 1).pop().unwrap();
        let den = Poly::integer(-v.pop().unwrap());
        return normalize(F {
            num: univariate(&v),
            den,
        });
    }
    if x.num.0.last_key_value().unwrap().0.len() >= d {
        let r = reduce(&x.num);
        x.num = r.num;
        x.den = x.den.mul(&r.den);
    }
    normalize(x)
}

impl Generator {
    // Read all magnitudes MSB first. Each step squares the joint product,
    // not the individual factors, so opposite powers cancel at each bit.
    fn verifies(&self, args: &[F], v: &[Z], precision: u64) -> bool {
        let f = match self {
            Self::Rational => F::variable(0).num,
            Self::SquareRoot(a) => F::variable(0).power(2).num.mul(&a.den).sub(&a.num),
            Self::Primitive { polynomial, .. } => polynomial.clone(),
        };
        let factors: Vec<_> = args
            .iter()
            .zip(v)
            .filter(|(_, k)| **k != Z::ZERO)
            .map(|(x, k)| {
                let a = if k < &Z::ZERO {
                    x.clone().inverse()
                } else {
                    x.clone()
                };
                (canonical(a, &f), k.magnitude())
            })
            .collect();
        // A false reconstruction may survive every character seen so far.
        // Bound only the workspace for a reduced partial product, never an
        // exponent. Retry with increasing CRT precision: a true relation
        // stabilizes and its finitely many partial products eventually fit.
        let size = |x: &F| {
            x.num
                .0
                .values()
                .chain(x.den.0.values())
                .map(Z::bits)
                .sum::<u64>()
        };
        let input = factors.iter().map(|(x, _)| size(x)).sum::<u64>()
            + f.0.values().map(Z::bits).sum::<u64>();
        let budget = precision.saturating_mul(input);
        let mut y = F::constant(1);
        for i in (0..v.iter().map(Z::bits).max().unwrap()).rev() {
            y = canonical(y.mul(&y), &f);
            for (x, k) in &factors {
                if k.bit(i) {
                    y = canonical(y.mul(x), &f);
                }
            }
            if size(&y) > budget {
                return false;
            }
        }
        y.num.0 == y.den.0
    }
}

struct Witness {
    order: u64,
    rows: Vec<(u64, u64)>,
    smaller: Vec<(u64, usize)>,
}

impl Generator {
    // The first n−1 arguments are independent. For all sufficiently large
    // q their characters span F_q^(n−1) (S-units, Kummer, Chebotarev).
    // Thus CRT grows without bound unless a matrix reaches rank n first.
    fn scan(&self, args: &[F]) -> Result<Witness, Vec<Z>> {
        let n = args.len();
        let mut matrices = BTreeMap::<u64, Matrix>::new();
        let mut checks = vec![];
        let mut crt = Crt {
            modulus: 1.into(),
            residues: vec![Z::ZERO; n - 1],
        };
        for p in odd_primes() {
            let orders = factors(p - 1);
            let mut table = None;
            for r in self.roots(p) {
                let Some(mut logs) = args
                    .iter()
                    .map(|x| image(x, p, r))
                    .collect::<Option<Vec<_>>>()
                else {
                    continue;
                };
                let lookup = table.get_or_insert_with(|| logarithms(p, &orders));
                for v in &mut logs {
                    *v = lookup[*v as usize];
                }
                // Keep full-group congruences, including prime powers and
                // orders which never contribute a CRT projection.
                checks.push((p - 1, logs));
                let logs = &checks.last().unwrap().1;
                for &q in &orders {
                    let matrix = matrices.entry(q).or_default();
                    if !matrix.insert(logs, q, (p, r)) {
                        continue;
                    }
                    if matrix.points.len() == n {
                        let rows = std::mem::take(&mut matrix.points);
                        let smaller = matrices
                            .range(..q)
                            .map(|(&order, m)| (order, m.points.len()))
                            .collect();
                        return Ok(Witness {
                            order: q,
                            rows,
                            smaller,
                        });
                    }
                    if matrix.points.len() == n - 1 && !matrix.pivots.contains_key(&(n - 1)) {
                        crt.add(q, matrix.ratios(q));
                        if let Some(v) = crt.candidate()
                            && checks.iter().all(|(m, row)| {
                                row.iter()
                                    .zip(&v)
                                    .fold(0, |s, (a, b)| (s + a * residue(b, *m)) % m)
                                    == 0
                            })
                            && self.verifies(args, &v, crt.modulus.bits())
                        {
                            return Err(v);
                        }
                    }
                }
            }
        }
        panic!("multiplicative rank search exhausted machine primes")
    }
}

impl Field {
    pub(super) fn algebraic_relation(&self, args: &[F]) -> Option<Vec<Z>> {
        if self.zero(&args.last()?.add(&F::constant(-1))) {
            let mut relation = vec![Z::ZERO; args.len()];
            *relation.last_mut().unwrap() = 1.into();
            return Some(relation);
        }
        if args.len() == 1 {
            return None;
        }
        let (generator, columns) = self.number_field(args);
        generator.scan(&columns).err()
    }
}

// Reports need the original arguments, not just the independent generators
// left after Field::adjoin substitutes a dependent log. Keep rational scaling.
pub(super) struct Log {
    scale: F,
    arg: F,
}

pub(super) fn logs(program: &[Instruction], values: &[F], targets: &[F]) -> Vec<Option<Log>> {
    let functions: Vec<_> = program
        .iter()
        .filter(|op| matches!(op, Instruction::Function { .. }))
        .collect();
    targets
        .iter()
        .map(|t| {
            let (m, c) = t.num.0.first_key_value()?;
            let [i] = m[..] else { return None };
            if t.num.0.len() != 1 {
                return None;
            }
            let Instruction::Function { log: true, arg } = functions[i] else {
                return None;
            };
            Some(Log {
                scale: F::constant(c.clone()).mul(&F::constant(t.den.as_integer()?).inverse()),
                arg: normalize(arg.substitute(values)),
            })
        })
        .collect()
}

impl Field {
    pub(super) fn append_proof(&self, out: &mut String, logs: &[Option<Log>], basis: &[usize]) {
        if basis.is_empty() {
            return;
        }
        let Some(args) = basis
            .iter()
            .map(|&i| logs[i].as_ref().map(|log| log.arg.clone()))
            .collect::<Option<Vec<_>>>()
        else {
            return;
        };
        // Unlike the residual products in log_relation these arguments
        // were not obtained from a differential kernel. Check algebraicity
        // before asking for a minimal polynomial. The displayed basis
        // already guarantees multiplicative independence of its arguments.
        if args
            .iter()
            .any(|a| self.differential(a).iter().any(|x| !self.zero(x)))
        {
            return;
        }
        let (generator, columns) = self.number_field(&args);
        let proof = generator.scan(&columns).expect("dependent logarithm basis");
        let q = proof.order;
        let n = proof.rows.len();
        let rows = if n == 1 { "row" } else { "rows" };
        let max = proof.rows.last().unwrap().0;
        write!(
            out,
            "\n\nProof\nModular rank {n} over F_{q} · {n} character {rows} · largest prime {max}"
        )
        .unwrap();
        if !proof.smaller.is_empty() {
            let ranks = proof
                .smaller
                .iter()
                .map(|(order, rank)| format!("order {order} reached rank {rank}"))
                .collect::<Vec<_>>();
            write!(
                out,
                "\nInconclusive for primes p ≤ {max} so far: {}.",
                ranks.join("; ")
            )
            .unwrap();
        }
        let names = ["t".to_string()];
        match &generator {
            Generator::Rational => (),
            Generator::SquareRoot(d) => {
                let d = fraction(d.clone(), &[]);
                write!(out, "\nt = sqrt({d}), reduced to r modulo p.").unwrap();
            }
            Generator::Primitive { k, polynomial: f } => {
                let f = polynomial(f, &names);
                write!(out,
                    "\nStarting with t = 0, replace t by {k}*t + a for each original log argument a in column order.\n\
                     Minimal polynomial of t: {f} = 0. Reduce t to root r modulo p."
                ).unwrap();
            }
        }
        out.push_str("\nColumns (ignore nonzero rational factors outside ln):");
        for (&i, value) in basis.iter().zip(columns) {
            let scale = fraction(logs[i].as_ref().unwrap().scale.clone(), &[]);
            let prefix = if scale == "1" {
                String::new()
            } else {
                format!("{scale}*")
            };
            write!(
                out,
                "\nx{} = {prefix}ln({})",
                i + 1,
                fraction(value, &names)
            )
            .unwrap();
        }
        let rational = matches!(generator, Generator::Rational);
        out.push_str(if rational {
            "\nRows p:"
        } else {
            "\nRows (p,r):"
        });
        for (p, r) in proof.rows {
            if rational {
                write!(out, " {p}").unwrap();
            } else {
                write!(out, " ({p},{r})").unwrap();
            }
        }
        write!(out,
            "\nFor each prime p take the least positive primitive root g modulo p and put w = g^((p-1)/{q}). \
             For each log argument a, enter 0 ≤ k < {q} with w^k = a^((p-1)/{q}) mod p.\n\
             Any nontrivial rational relation between the logs gives a primitive integer relation. \
             Its coefficients lie in the matrix kernel mod {q}, but full rank would make \
             them all divisible by {q}.\n\
             Schanuel’s bound gives algebraic independence of these logs because the arguments \
             are algebraic. This proves a lower bound on transcendence degree. \
             Dependencies are checked separately by exact substitution.").unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{discover, reduce, relations, tex};

    #[test]
    fn varying_order_certifies_the_basis_but_not_the_dependent_family() {
        let out = discover(r"\ln([2..28]+\sqrt{2})", 1).unwrap();
        assert!(out.contains("Transcendence degree: 26 of 27"));
        assert!(out.contains("-x27+x10+x9+x4-x3-2*x2+x1 = 0"));
        // (2+t)(10+t) = (2+3t)^2, so square characters cannot suffice.
        assert!(out.contains("Modular rank 26 over F_3"));
        assert!(out.contains("order 2 reached rank 25"));
    }

    #[test]
    fn orders_come_from_reduction_primes_not_a_fixed_list() {
        for (power, q) in [(1, 2), (2, 3), (6, 5), (330, 7), (210, 11)] {
            let report = relations(&format!(r"\ln(2^{{{power}}})")).unwrap();
            let (_, proof) = report.split_once("\n\nProof\n").unwrap();
            assert!(
                proof.starts_with(&format!("Modular rank 1 over F_{q} ")),
                "{proof}"
            );
            if power == 210 {
                // No prime p <= 23 supports order 7. We don't wait for it.
                assert!(proof.contains("Rows p: 23\n"));
                assert!(!proof.contains("order 7 reached"));
            }
        }
        let a = Z::from(2).pow(210);
        let report = relations(&format!(r"\ln({a}),\ln({})", &a * &a)).unwrap();
        assert!(report.contains("x2-2*x1 = 0"));
        assert!(report.contains("Modular rank 1 over F_11"));

        // Every prime below 1024 is a bad reduction for this integer.
        let n: Z = (2..1024).map(Z::from).product();
        let out = relations(&format!(r"\ln({n})")).unwrap();
        let p: u64 = out
            .split_once("Rows p: ")
            .unwrap()
            .1
            .lines()
            .next()
            .unwrap()
            .parse()
            .unwrap();
        assert!(p > 1024);
    }

    #[test]
    fn signed_rational_reconstruction_with_exceptional_orders() {
        // Relation normalized to last coefficient 1: (-17/6, 13/5, 1).
        // Orders 2,3,5 cannot span the prefix. Multiple good orders are
        // needed to reconstruct the ratios, then clear both denominators.
        let (field, _) = Field::build(&[]).unwrap();
        let columns = [
            F::constant(64),
            F::constant(243),
            F::constant(2u32.pow(17)).mul(&F::constant(3u32.pow(13)).inverse()),
        ];
        assert_eq!(
            field.algebraic_relation(&columns).unwrap(),
            [85, -78, -30].map(Z::from)
        );
        let out = relations(r"\ln(64),\ln(243),\ln(131072/1594323)").unwrap();
        assert!(out.contains("Transcendence degree: 2 of 3"));
        assert!(out.contains("30*x3+78*x2-85*x1 = 0"), "{out}");
    }

    #[test]
    fn reconstruction_uses_the_crt_modulus_not_machine_exponents() {
        let den = Z::from(2).pow(100);
        let expected = [&den + 1, -Z::from(3).pow(50), den];
        let mut crt = Crt {
            modulus: 1.into(),
            residues: vec![Z::ZERO; 2],
        };
        for q in odd_primes() {
            let inverse = pow(residue(&expected[2], q), q - 2, q);
            crt.add(
                q,
                expected[..2]
                    .iter()
                    .map(|x| residue(x, q) * inverse % q)
                    .collect(),
            );
            if crt.modulus.bits() > 203 {
                break;
            }
        }
        assert_eq!(crt.candidate().unwrap(), expected);
    }

    #[test]
    fn small_inputs_with_large_primitive_relation() {
        // a_i = r_i^16 r_{i+1}, with r_9 = 1. Solving for r_1
        // requires a primitive coefficient 16^8, larger than every p.
        let primes = [2, 3, 5, 7, 11, 13, 17, 19, 1];
        let mut input = primes
            .windows(2)
            .map(|p| format!(r"\ln({})", Z::from(p[0]).pow(16) * p[1]))
            .collect::<Vec<_>>();
        input.push(r"\ln(2)".into());
        let report = relations(&input.join(",")).unwrap();
        assert!(report.contains("Transcendence degree: 8 of 9"));
        assert!(report.contains(
            "4294967296*x9+x8-16*x7+256*x6-4096*x5+65536*x4-1048576*x3+16777216*x2-268435456*x1 = 0"
        ));
        assert!(report.contains("Modular rank 8 over F_"));

        let report = relations(r"\ln(2),\ln(2^{200000})").unwrap();
        assert!(report.contains("x2-200000*x1 = 0"));
    }

    #[test]
    fn exceptional_orders_can_agree_on_a_false_candidate() {
        // 27720 = lcm(1,...,12). The two columns agree for every good p
        // up to 13, and project identically at every order below 13.
        let args = [F::constant(2), F::constant(2 * Z::from(3).pow(27720))];
        let proof = Generator::Rational.scan(&args).unwrap();
        assert!(proof.order >= 13);
        assert_eq!(proof.rows.len(), 2);
    }

    #[test]
    fn simultaneous_powers_cancel_even_polynomial_denominators() {
        let t = F::variable(0);
        let a = F::constant(1)
            .add(&t)
            .mul(&F::constant(1).add(&t.neg()).inverse());
        let generator = Generator::SquareRoot(F::constant(2).mul(&F::constant(3).inverse()));
        let n = Z::from(2).pow(100);
        let args = [a.power(2), a.clone()];
        assert!(generator.verifies(&args, &[n.clone(), -(&n * 2u32)], 205));
        // Even a huge false candidate surviving all modular screens must
        // not force us to compute a product with 2^100 bits.
        assert!(!generator.verifies(&args, &[n, (-1).into()], 205));
    }

    #[test]
    fn power_basis_preserves_radical_and_argument_denominators() {
        let input = r"\sqrt{2/3}/(1+\sqrt{5/7}),\sqrt{5/7}/(1+\sqrt{2/3})";
        let (program, targets) = tex::tuple(input).unwrap();
        let (field, nodes) = Field::build(&program).unwrap();
        let args: Vec<_> = targets.iter().map(|x| x.substitute(&nodes)).collect();
        let (generator, columns) = field.number_field(&args);
        let Generator::Primitive { k, polynomial } = generator else {
            panic!()
        };
        let t = [args[0].mul(&F::constant(k)).add(&args[1])];
        assert!(field.zero(&polynomial.substitute(&t)));
        for (x, y) in args.iter().zip(columns) {
            assert!(field.zero(&y.substitute(&t).add(&x.neg())));
        }
    }

    #[test]
    fn degree_32_proof_keeps_powers_reduced() {
        let report =
            relations(r"\ln(\sqrt{2}),\ln(\sqrt{3}),\ln(\sqrt{5}),\ln(\sqrt{7}),\ln(\sqrt{11})")
                .unwrap();
        assert!(report.contains("Modular rank 5 over F_"));
        assert!(report.contains("Minimal polynomial of t: t^32-448*t^30"));
        assert!(report.contains("Rows (p,r):"));
    }

    #[test]
    fn common_primitive_element_preserves_conjugate_choices() {
        // k=1 gives only 2*sqrt(3), not a generator. The two positive
        // numbers are reciprocals; unrelated conjugates need not be.
        let input = r"\sqrt{3}+\sqrt{2},\sqrt{3}-\sqrt{2}";
        let (program, targets) = tex::tuple(input).unwrap();
        let (field, nodes) = Field::build(&program).unwrap();
        let args: Vec<_> = targets.iter().map(|x| x.substitute(&nodes)).collect();
        let (generator, columns) = field.number_field(&args);
        assert!(matches!(generator, Generator::Primitive { k: 2, .. }));
        assert_eq!(generator.scan(&columns).err().unwrap(), [1, 1].map(Z::from));

        let input = r"\ln(2^{1/3}+1),\ln(2^{1/3}+2),\ln((2^{1/3}+1)(2^{1/3}+2))";
        let out = relations(input).unwrap();
        assert!(out.contains("x3-x2-x1 = 0"));
        assert!(out.contains("Minimal polynomial of t: -t^3+9*t^2-27*t+43 = 0"));
        assert!(out.contains("x1 = ln((t-1)/2)\nx2 = ln((t+1)/2)\nRows (p,r):"));
    }

    #[test]
    fn differential_reduction_precedes_algebraic_search() {
        // The last two arguments are transcendental, but dividing out
        // e+1 leaves the algebraic products 1+sqrt(2) and its square.
        let report = relations(r"\ln(e+1),\ln((e+1)(1+\sqrt{2})),\ln((e+1)(3+2\sqrt{2}))").unwrap();
        assert!(report.contains("x3-2*x2+x1 = 0"), "{report}");
        assert!(!report.contains("\n\nProof\n"));
        assert!(!relations(r"\ln(e+1)").unwrap().contains("\n\nProof\n"));
    }

    #[test]
    fn reject_bad_images() {
        let t = F::variable(0);
        let x = t
            .add(&F::constant(-3))
            .mul(&t.add(&F::constant(3)).inverse());
        assert_eq!(image(&x, 7, 3), None);
        assert_eq!(image(&x, 7, 4), None);
        assert_eq!(image(&x, 17, 6), Some(6));
        let g = Generator::SquareRoot(F::constant(3).mul(&F::constant(5).inverse()));
        assert!(g.roots(3).is_empty());
        assert!(g.roots(5).is_empty());
    }

    #[test]
    fn report_original_arguments_with_scaling_and_distinct_labels() {
        let input = r"3\ln(2/5)/4,\ln(2),\ln(5)";
        let report = relations(input).unwrap();
        let (_, proof) = report.split_once("\n\nProof\n").unwrap();
        assert!(proof.contains("x1 = 3/4*ln(2/5)\nx2 = ln(2)\nRows p: 3 7\n"));
        assert!(reduce(input, "3*x3-3*x2+4*x1").unwrap().ends_with(proof));
        let out = discover(r"\ln(2), \ln(4)/2, \ln(1+\sqrt{2/3})", 1).unwrap();
        let (_, proof) = out.split_once("\n\nProof\n").unwrap();
        assert!(proof.contains("t = sqrt(2/3)"));
        assert!(proof.contains("x1 = ln(2)\nx2 = ln(t+1)\nRows (p,r):"));
    }
}

//! Algebraic independence over Q, using the real Schanuel bound.
use crate::algebra::{Fraction as F, Poly};
use crate::tex::{self, Instruction};
use num_bigint::BigInt as Z;
use std::{collections::BTreeMap, fmt};

#[derive(Debug, PartialEq, Eq)]
pub enum Independence {
    /// Transcendence degree of `count` expressions.
    Rank {
        bases: Vec<Z>,
        generators: usize,
        rank: usize,
        count: usize,
    },
    NotProved(&'static str),
    Undefined,
}

impl fmt::Display for Independence {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (bases, generators, rank, count) = match self {
            Self::NotProved(reason) => return write!(out, "Not proved\n{reason}"),
            Self::Undefined => {
                return write!(out, "Undefined\nCheck divisors and logarithm arguments.");
            }
            Self::Rank {
                bases,
                generators,
                rank,
                count,
            } => (bases, generators, *rank, *count),
        };
        writeln!(
            out,
            "{}",
            match (count, rank) {
                (1, 1) => "Transcendental",
                (1, 0) => "Algebraic",
                (n, r) if r == n => "Algebraically independent",
                _ => "Algebraically dependent",
            }
        )?;
        if rank == count {
            write!(
                out,
                "No nonzero polynomial with rational coefficients vanishes on this input. "
            )?;
        } else {
            write!(
                out,
                "A nonzero polynomial with rational coefficients vanishes on this input. "
            )?;
        }
        if !bases.is_empty() {
            let list = bases
                .iter()
                .map(Z::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            write!(out, "Coprime log arguments: {list}. ")?;
        }
        write!(
            out,
            "Rational rank of the extended argument list: {generators}. Jacobian rank {rank} of {count} gives transcendence degree {rank}."
        )
    }
}

/// Test a comma-separated tuple, or test a single expression for transcendence.
pub fn independence(input: &str) -> Result<Independence, String> {
    let (program, targets) = tex::tuple(input)?;
    let bases = log_bases(&program);
    // exp(arguments[i]) is bases[i] for a log generator, and variable i
    // otherwise. Each new independent argument raises both ranks by one.
    let mut arguments: Vec<_> = (0..bases.len()).map(F::variable).collect();
    let mut values = vec![];
    for op in program {
        match op {
            Instruction::Nonzero(p) => {
                if p.substitute(&values).num.is_zero() {
                    return Ok(Independence::Undefined);
                }
            }
            Instruction::Function { log: true, arg } => {
                let (Some(a), Some(b)) = (arg.num.as_integer(), arg.den.as_integer()) else {
                    return Ok(Independence::NotProved(
                        "This test needs rational log arguments and power bases.",
                    ));
                };
                if a == Z::ZERO || a.sign() != b.sign() {
                    return Ok(Independence::Undefined);
                }
                let mut sum = F::constant(0);
                for (i, base) in bases.iter().enumerate() {
                    let k = multiplicity(a.clone(), base) - multiplicity(b.clone(), base);
                    sum = sum.add(&arguments[i].mul(&F::constant(k)));
                }
                values.push(sum);
            }
            Instruction::Function { log: false, arg } => {
                arguments.push(arg.substitute(&values));
                let Some(powers) = relation(&arguments) else {
                    values.push(F::variable(arguments.len() - 1));
                    continue;
                };
                arguments.pop();
                match product(powers, &bases, &mut arguments, &mut values) {
                    Ok(value) => values.push(value),
                    Err(reason) => return Ok(Independence::NotProved(reason)),
                }
            }
        }
    }
    // Clear the denominator squared in each row of the formal Jacobian.
    let generators = arguments.len();
    let mut rows = vec![];
    for target in &targets {
        let F { num, den } = target.substitute(&values);
        rows.push(
            (0..generators)
                .map(|i| {
                    num.derivative(i)
                        .mul(&den)
                        .sub(&den.derivative(i).mul(&num))
                })
                .collect(),
        );
    }
    let rank = eliminate(&mut rows, generators);
    Ok(Independence::Rank {
        bases,
        generators,
        rank,
        count: targets.len(),
    })
}

fn gcd(mut a: Z, mut b: Z) -> Z {
    while b != Z::ZERO {
        let r = a % &b;
        (a, b) = (b, r);
    }
    Z::from(a.magnitude().clone())
}

// Split overlapping factors until every two bases are coprime. No factoring.
fn log_bases(program: &[Instruction]) -> Vec<Z> {
    let mut pending = vec![];
    for op in program {
        if let Instruction::Function { log: true, arg } = op {
            for p in [&arg.num, &arg.den] {
                if let Some(n) = p.as_integer() {
                    pending.push(Z::from(n.magnitude().clone()));
                }
            }
        }
    }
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

// Express the last argument in the preceding Q-basis, if possible. Multiply
// all columns by the SAME denominator, then compare monomial coefficients.
fn relation(args: &[F]) -> Option<Vec<(Z, Z)>> {
    let n = args.len();
    let mut rows = BTreeMap::new();
    for (i, arg) in args.iter().enumerate() {
        let mut p = arg.num.clone();
        for (j, other) in args.iter().enumerate() {
            if i != j {
                p = p.mul(&other.den);
            }
        }
        for (monomial, c) in p.0 {
            rows.entry(monomial)
                .or_insert_with(|| vec![Poly::default(); n])[i] = Poly::integer(c);
        }
    }
    let mut rows: Vec<_> = rows.into_values().collect();
    if eliminate(&mut rows, n) == n {
        return None;
    }
    Some(
        (0..n - 1)
            .map(|i| {
                (
                    rows[i][n - 1].as_integer().unwrap(),
                    rows[i][i].as_integer().unwrap(),
                )
            })
            .collect(),
    )
}

// If f = sum (p_i/q_i) f_i, exp(f) is a product of powers of exp(f_i).
// For an exponential generator G, change variables to H = G^(1/q):
// replace G by H^q everywhere and its defining argument by f_i/q.
fn product(
    powers: Vec<(Z, Z)>,
    bases: &[Z],
    arguments: &mut [F],
    values: &mut [F],
) -> Result<F, &'static str> {
    let mut result = F::constant(1);
    for (i, (a, b)) in powers.into_iter().enumerate() {
        if a == Z::ZERO {
            continue;
        }
        let d = gcd(a.clone(), b.clone());
        let power = |n: &Z| {
            usize::try_from(n.magnitude() / d.magnitude())
                .ok()
                .filter(|&k| k <= 1024)
                .ok_or("A power needed for substitution is too large.")
        };
        let (p, q) = (power(&a)?, power(&b)?);
        let mut factor = if i < bases.len() {
            if q != 1 {
                return Err("This test cannot adjoin a root of a rational base.");
            }
            F::constant(bases[i].clone())
        } else {
            if q != 1 {
                let mut change: Vec<_> = (0..arguments.len()).map(F::variable).collect();
                change[i] = change[i].power(q);
                for x in arguments.iter_mut().chain(values.iter_mut()) {
                    *x = x.substitute(&change);
                }
                arguments[i] = arguments[i].mul(&F::constant(q).inverse());
            }
            F::variable(i)
        };
        if a.sign() != b.sign() {
            factor = factor.inverse();
        }
        result = result.mul(&factor.power(p));
    }
    Ok(result)
}

// Gauss–Jordan over the fraction field, without dividing the pivot rows.
fn eliminate(rows: &mut [Vec<Poly>], columns: usize) -> usize {
    let mut rank = 0;
    for j in 0..columns {
        let Some(k) = (rank..rows.len()).find(|&i| !rows[i][j].is_zero()) else {
            continue;
        };
        rows.swap(rank, k);
        let pivot = rows[rank].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i == rank || row[j].is_zero() {
                continue;
            }
            let c = row[j].clone();
            for (x, y) in row.iter_mut().zip(&pivot) {
                *x = x.mul(&pivot[j]).sub(&y.mul(&c));
            }
        }
        rank += 1;
    }
    rank
}

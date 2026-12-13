//! Schanuel proof checker. The separate verifier crate builds this file with
//! just the input grammar, rational arithmetic and real interval bounds.
//! No field builder, relation finder, prime search or numerical guesses.
use crate::{
    algebra::{Fraction as F, Poly},
    interval::Interval,
    tex::{self, Instruction},
};
use num_bigint::BigInt as Z;
use std::{collections::BTreeMap, fmt::Write, str::SplitWhitespace};

const CLAIM: &str = "Tuple: ";
const ASSUME: &str = "Assume Schanuel's conjecture over the reals.";

/// The claim is part of the proof. Only the lines beginning with `>` are
/// evidence; every other line must match the deductions from that evidence.
pub fn verify(text: &str) -> Result<String, String> {
    require(
        !text.lines().any(|line| line.contains('\r')),
        "bare carriage return in certificate",
    )?;
    let input = text
        .lines()
        .next()
        .and_then(|s| s.strip_prefix(CLAIM))
        .ok_or("missing tuple")?;
    let mut hints = text.lines().filter_map(|s| s.strip_prefix("> "));
    let checked = proof(input, |goal| {
        hints.next().map(str::to_owned).ok_or_else(|| match goal {
            Goal::Function { log, arg } => format!(
                "missing step for {}({})",
                if log { "ln" } else { "exp" },
                show(arg)
            ),
            Goal::Characters(ys) => format!("missing characters for {} columns", ys.len()),
            Goal::Jacobian(fs, n) => format!(
                "missing Jacobian point for {} targets in {n} variables",
                fs.len()
            ),
        })
    })?;
    if !checked.lines().eq(text.lines()) {
        return Err("certificate does not match the checked proof".into());
    }
    Ok(format!(
        "Verified assuming Schanuel: algebraically independent over Q: {input}"
    ))
}

// The producer supplies the same untrusted text that the reader supplies.
pub(crate) enum Goal<'a> {
    Function { log: bool, arg: &'a F },
    Characters(&'a [F]),
    Jacobian(&'a [F], usize),
}

fn require(ok: bool, error: &str) -> Result<(), String> {
    if ok { Ok(()) } else { Err(error.into()) }
}

fn read<T: std::str::FromStr>(words: &mut SplitWhitespace) -> Result<T, String> {
    words
        .next()
        .and_then(|s| s.parse().ok())
        .ok_or("expected witness number".into())
}

fn show(f: &F) -> String {
    fn poly(p: &Poly) -> String {
        let mut out = String::new();
        for (m, c) in &p.0 {
            if c < &Z::ZERO {
                out.push('-');
            } else if !out.is_empty() {
                out.push('+');
            }
            let mut factors = vec![];
            if m.is_empty() || c.magnitude() != &1u32.into() {
                factors.push(c.magnitude().to_string());
            }
            for group in m.chunk_by(|x, y| x == y) {
                let mut t = format!("t{}", group[0] + 1);
                if group.len() > 1 {
                    write!(t, "^{}", group.len()).unwrap();
                }
                factors.push(t);
            }
            out.push_str(&factors.join("*"));
        }
        if out.is_empty() { "0".into() } else { out }
    }
    if f.den.as_integer() == Some(1.into()) {
        poly(&f.num)
    } else {
        format!("({})/({})", poly(&f.num), poly(&f.den))
    }
}

fn list(fs: &[F]) -> String {
    fs.iter().map(show).collect::<Vec<_>>().join(", ")
}

// Integer elimination, or elimination modulo a prime. In either case only
// multiply a remaining row by a nonzero pivot. Remove integer row content
// to keep the entries small (never divide out content modulo a prime).
fn full_rank(mut rows: Vec<Vec<Z>>, n: usize, prime: Option<u32>) -> bool {
    for i in 0..n {
        let Some(k) = (i..rows.len()).find(|&k| rows[k][i] != Z::ZERO) else {
            return false;
        };
        rows.swap(i, k);
        let (prefix, rest) = rows.split_at_mut(i + 1);
        let pivot = &prefix[i];
        for row in rest {
            if row[i] == Z::ZERO {
                continue;
            }
            let mut d = Z::ZERO;
            for j in i + 1..n {
                let v = &row[j] * &pivot[i] - &row[i] * &pivot[j];
                row[j] = if let Some(q) = prime {
                    v % q
                } else {
                    let mut a = v.clone();
                    while a != Z::ZERO {
                        (d, a) = (a.clone(), d % a);
                    }
                    v
                };
            }
            if d != Z::ZERO {
                for x in &mut row[i + 1..] {
                    *x /= &d;
                }
            }
        }
    }
    true
}

// A Q-relation would annihilate every monomial row after multiplying by
// the product of the denominators. The variables are independent by induction.
fn independent(xs: &[F]) -> bool {
    let mut rows = BTreeMap::new();
    for (i, x) in xs.iter().enumerate() {
        let mut p = x.num.clone();
        for (j, y) in xs.iter().enumerate() {
            if j != i && y.den.as_integer() != Some(1.into()) {
                p = p.mul(&y.den);
            }
        }
        for (m, c) in p.0 {
            rows.entry(m).or_insert_with(|| vec![Z::ZERO; xs.len()])[i] = c;
        }
    }
    full_rank(rows.into_values().collect(), xs.len(), None)
}

fn eval(p: &Poly, at: &[Z]) -> Z {
    p.0.iter()
        .map(|(m, c)| m.iter().fold(c.clone(), |v, &i| v * &at[i]))
        .sum()
}

// Scale each column of the transposed Jacobian by its squared denominator.
// A single full-rank specialization proves full rank over Q(t) and hence
// algebraic independence in characteristic zero (Jacobian criterion).
pub(crate) fn jacobian(fs: &[F], at: &[Z]) -> bool {
    let mut rows = vec![vec![]; at.len()];
    for f in fs {
        let a = eval(&f.num, at);
        let b = eval(&f.den, at);
        if b == Z::ZERO {
            return false;
        }
        for (i, row) in rows.iter_mut().enumerate() {
            row.push(eval(&f.num.derivative(i), at) * &b - eval(&f.den.derivative(i), at) * &a);
        }
    }
    full_rank(rows, fs.len(), None)
}

fn prime(p: u32) -> bool {
    p >= 2 && !(2..=p.isqrt()).any(|d| p.is_multiple_of(d))
}

// Any integer relation on x_i makes prod(y_i^m_i) = 1 identically in
// Q(t). It survives every specialization here since all images are units.
// A nontrivial relation could be made primitive, contradicting full rank
// of the order-q character rows. w need only have order q, not p-1.
fn characters(ys: &[F], words: &mut SplitWhitespace) -> Result<(), String> {
    let q: u32 = read(words)?;
    require(prime(q), "character order is not prime")?;
    let mut rows = vec![];
    for _ in ys {
        require(words.next() == Some(";"), "expected character row")?;
        let p: u32 = read(words)?;
        let w: u32 = read(words)?;
        require(
            prime(p) && (p - 1).is_multiple_of(q),
            "invalid reduction prime",
        )?;
        let power = |a: &Z, n: u32| a.modpow(&n.into(), &p.into());
        require(
            w > 1 && w < p && power(&w.into(), q) == 1.into(),
            "wrong character order",
        )?;
        require(words.next() == Some("at"), "expected character point")?;
        let at = (1..ys.len())
            .map(|_| read::<u32>(words).map(Z::from))
            .collect::<Result<Vec<_>, _>>()?;
        require(words.next() == Some("=>"), "expected character values")?;
        let mut row = vec![];
        for y in ys {
            let k: u32 = read(words)?;
            let a = power(&eval(&y.num, &at), (p - 1) / q);
            let b = power(&eval(&y.den, &at), (p - 1) / q);
            require(
                k < q && a != Z::ZERO && a == power(&w.into(), k) * b % p,
                "invalid character value",
            )?;
            row.push(Z::from(k));
        }
        rows.push(row);
    }
    require(
        full_rank(rows, ys.len(), Some(q)),
        "deficient character rank",
    )
}

// A small exponent can still make a power of a sum enormous. Bound the
// monomial pairs before each multiplication, including the final identity.
fn rewrite_mul(a: &Poly, b: &Poly) -> Result<Poly, String> {
    require(
        a.0.len().saturating_mul(b.0.len()) <= 16_384,
        "unsupported rewrite: too many monomial pairs in polynomial expansion",
    )?;
    Ok(a.mul(b))
}

fn rewrite_product(a: &F, b: &F) -> Result<F, String> {
    Ok(F {
        num: rewrite_mul(&a.num, &b.num)?,
        den: rewrite_mul(&a.den, &b.den)?,
    })
}

fn power(x: &F, k: i32) -> Result<F, String> {
    require(k.unsigned_abs() <= 4096, "unsupported rewrite power")?;
    let mut base = if k < 0 {
        x.clone().inverse()
    } else {
        x.clone()
    };
    let mut n = k.unsigned_abs();
    let mut y = F::constant(1);
    while n > 0 {
        if n & 1 != 0 {
            y = rewrite_product(&y, &base)?;
        }
        n >>= 1;
        if n > 0 {
            base = rewrite_product(&base, &base)?;
        }
    }
    Ok(y)
}

// exp(sum c_i*x_i) = product y_i^c_i. Check the known side by exact
// polynomial identity, and use uniqueness of the real logarithm.
fn rewrite(
    log: bool,
    arg: &F,
    xs: &[F],
    ys: &[F],
    words: &mut SplitWhitespace,
) -> Result<F, String> {
    let d: i32 = read(words)?;
    require(d > 0 && (log || d == 1), "invalid rewrite divisor")?;
    let mut sum = F::constant(0);
    let mut product = F::constant(1);
    for (x, y) in xs.iter().zip(ys) {
        let c: i32 = read(words)?;
        if c != 0 {
            sum = sum.add(&x.mul(&F::constant(c)));
            product = rewrite_product(&product, &power(y, c)?)?;
        }
    }
    let (a, b, value) = if log {
        (power(arg, d)?, product, sum.mul(&F::constant(d).inverse()))
    } else {
        (arg.clone(), sum, product)
    };
    require(
        rewrite_mul(&a.num, &b.den)?.0 == rewrite_mul(&b.num, &a.den)?.0,
        "false rewrite identity",
    )?;
    Ok(value)
}

// Check every log, including rewrites: an even power identity alone
// cannot exclude a negative argument.
fn positive(f: &F, xs: &[F], ys: &[F], logs: &[bool]) -> bool {
    if let (Some(a), Some(b)) = (f.num.as_integer(), f.den.as_integer()) {
        return a * b > Z::ZERO;
    }
    let mut bounds = vec![];
    let eval = |x: &F, values: &[Interval]| x.num.eval(values, 80).div(&x.den.eval(values, 80));
    for (i, &log) in logs.iter().enumerate() {
        let Some(arg) = eval(if log { &ys[i] } else { &xs[i] }, &bounds) else {
            return false;
        };
        let value = if log {
            if !arg.excludes_zero() || arg.negative() {
                return false;
            }
            arg.ln()
        } else {
            let Some(v) = arg.exp() else { return false };
            v
        };
        bounds.push(value);
    }
    eval(f, &bounds).is_some_and(|x| x.excludes_zero() && !x.negative())
}

pub(crate) fn proof(
    input: &str,
    mut request: impl FnMut(Goal) -> Result<String, String>,
) -> Result<String, String> {
    require(
        !input.contains(['\n', '\r']),
        "expected a single-line tuple",
    )?;
    let (program, targets) = tex::tuple(input)?;
    let mut out = format!(
        "{CLAIM}{input}\n{ASSUME}\n\
        For each prefix x, Q(x, exp(x)) is generated by the t's defined so far.\n"
    );
    if program
        .iter()
        .any(|op| matches!(op, Instruction::Function { log: true, .. }))
    {
        out.push_str("Characters q ; p w at point => k: w has order q, w^k = y^((p-1)/q) mod p.\n");
    }
    let (mut xs, mut ys, mut logs) = (vec![], vec![], vec![]);
    let mut values = vec![];
    for op in program {
        let (log, arg) = match op {
            Instruction::Function { log, arg } => (log, arg),
            Instruction::Nonzero(p) => {
                require(
                    !p.substitute(&values).num.is_zero(),
                    "undefined: division by zero",
                )?;
                continue;
            }
        };
        let arg = arg.substitute(&values);
        if log {
            require(
                positive(&arg, &xs, &ys, &logs),
                "undefined or unsupported: cannot prove positive log argument",
            )?;
        }
        let name = if log { "ln" } else { "exp" };
        let call = format!("{name}({})", show(&arg));
        let hint = request(Goal::Function { log, arg: &arg })?;
        writeln!(out, "> {hint}").unwrap();
        let mut words = hint.split_whitespace();
        let value = match words.next() {
            Some("rewrite") => {
                let value = rewrite(log, &arg, &xs, &ys, &mut words)?;
                writeln!(out, "{call} = {}", show(&value)).unwrap();
                value
            }
            Some("extend") => {
                let n = xs.len() + 1;
                let t = F::variable(n - 1);
                let value = if log {
                    ys.push(arg);
                    let data = request(Goal::Characters(&ys))?;
                    writeln!(out, "> {data}").unwrap();
                    let mut row = data.split_whitespace();
                    require(row.next() == Some("characters"), "expected characters")?;
                    characters(&ys, &mut row)?;
                    require(row.next().is_none(), "extra character data")?;
                    writeln!(out, "Multiplicative rank {n} of ({}): full character rank mod q excludes a primitive relation.\n\
                        Q-linear rank {n} of the logs.", list(&ys)).unwrap();
                    xs.push(t.clone());
                    writeln!(out, "t{n} = {call}").unwrap();
                    t
                } else {
                    let d: i32 = read(&mut words)?;
                    require(d != 0, "zero exponential scale")?;
                    let x = arg.mul(&F::constant(d).inverse());
                    writeln!(out, "t{n} = exp({})", show(&x)).unwrap();
                    xs.push(x);
                    require(independent(&xs), "dependent exponential arguments")?;
                    writeln!(
                        out,
                        "Q-linear rank {n} by monomial coefficients after clearing denominators."
                    )
                    .unwrap();
                    ys.push(t.clone());
                    let value = power(&t, d)?;
                    if d != 1 {
                        writeln!(out, "{call} = {}", show(&value)).unwrap();
                    }
                    value
                };
                logs.push(log);
                let args = list(&xs);
                let generators = (1..=n)
                    .map(|i| format!("t{i}"))
                    .collect::<Vec<_>>()
                    .join(", ");
                writeln!(
                    out,
                    "Schanuel on ({args}): trdeg_Q Q({generators}) >= {n}; \
                    the generators are algebraically independent."
                )
                .unwrap();
                value
            }
            _ => return Err("expected extend or rewrite".into()),
        };
        require(words.next().is_none(), "extra step data")?;
        values.push(value);
    }
    let fs: Vec<_> = targets.iter().map(|t| t.substitute(&values)).collect();
    require(fs.len() <= xs.len(), "algebraically dependent tuple")?;
    let hint = request(Goal::Jacobian(&fs, xs.len()))?;
    writeln!(out, "> {hint}").unwrap();
    let mut words = hint.split_whitespace();
    require(words.next() == Some("jacobian"), "expected Jacobian point")?;
    let at = (0..xs.len())
        .map(|_| read::<Z>(&mut words))
        .collect::<Result<Vec<_>, _>>()?;
    require(
        words.next().is_none() && jacobian(&fs, &at),
        "invalid Jacobian witness",
    )?;
    writeln!(
        out,
        "Jacobian rank {} of ({}) at this integer point.",
        fs.len(),
        list(&fs)
    )
    .unwrap();
    write!(
        out,
        "Conclusion assuming Schanuel: algebraically independent over Q: {input}"
    )
    .unwrap();
    Ok(out)
}

//! Bounded expression growth and exact, small-support identity search.
use super::{
    F, Field, Instruction, Poly, Z, family, ideal, labels,
    linear::{clear, kernel},
    normalize, radicand,
    report::{fraction, polynomial},
    tex,
};
use std::{cmp::Reverse, collections::BTreeMap, fmt::Write};

const OPS: [&str; 6] = ["ln", "exp", "sqrt", "*", "+", "/"];
const DEPTH: usize = 4;
const DEGREE: usize = 3;
const SEEDS: usize = 12;
const BYTES: usize = 256;
const TRIES: usize = 48;
const KEEP: usize = 6;
const WINDOW: usize = 10;
const CHECKS: usize = 24;
const RESULTS: usize = 8;

struct Term {
    text: String,
    value: F,
    op: &'static str,
    children: Vec<usize>,
}

fn root_limit(field: &Field) -> Result<(), &'static str> {
    // At most sixteen independent square roots, including on wasm32.
    if field.degree >= 1 << 16 {
        return Err("square-root field limit reached");
    }
    Ok(())
}

// Keep one field throughout. Its only independent generators are e and
// logs of rationals. Half-integral log combinations give square
// roots of rationals, never a general root extension or a nested exponential tower.
fn function(field: &mut Field, log: bool, a: F) -> Result<Option<F>, &'static str> {
    let a = normalize(a);
    if log {
        let Some(n) = a.num.as_integer().filter(|_| a.den.as_integer().is_some()) else {
            return Err("expected a rational log or square root argument");
        };
        if n <= Z::ZERO {
            return Ok(None);
        }
        return Ok(Some(field.adjoin(true, a)));
    }
    let integer = a.den.as_integer() == Some(1.into());
    if !integer {
        root_limit(field)?;
    }
    if !(integer || a.den.as_integer() == Some(2.into()))
        || a.num.0.len() > 4
        || !a.num.0.iter().all(|(m, c)| {
            c.magnitude() <= &8u32.into()
                && match m.as_slice() {
                    [] => integer,
                    [i] => field.nodes[*i].log,
                    _ => false,
                }
        })
    {
        return Err("expected a small integer exponent or a simple combination of logs");
    }
    Ok(Some(field.adjoin(false, a)))
}

fn seed_values(field: &mut Field, program: &[Instruction]) -> Result<Option<Vec<F>>, String> {
    let mut values = vec![];
    for (i, instruction) in program.iter().enumerate() {
        if let Some(q) = radicand(&program[..=i], &values) {
            root_limit(field)?;
            values.push(field.sqrt(values.last().unwrap(), q));
            continue;
        }
        match instruction {
            Instruction::Nonzero(p) => {
                if field.zero(&p.substitute(&values)) {
                    return Ok(None);
                }
            }
            Instruction::Function { log, arg } => {
                let a = arg.substitute(&values);
                let Some(x) = function(field, *log, a)? else {
                    return Ok(None);
                };
                values.push(x);
            }
        }
    }
    Ok(Some(values))
}

fn rational(a: &F) -> bool {
    a.num.as_integer().is_some() && a.den.as_integer().is_some()
}

fn insert(field: &Field, terms: &mut Vec<Term>, mut term: Term) {
    term.value = normalize(term.value);
    let a = &mut term.value;
    // Products of radicals and quotients of equal expressions can be
    // rational without looking like constants. Keep them for later growth.
    if !rational(a)
        && let Some(mut c) = kernel(field.rows(&[F::constant(1), a.clone()]), 2).pop()
    {
        let den = c.pop().unwrap();
        *a = normalize(F::constant(-c.pop().unwrap()).mul(&F::constant(den).inverse()));
    }
    let minus = a.neg();
    if terms.iter().any(|b| field.zero(&b.value.add(&minus))) {
        return;
    }
    terms.push(term);
}

// Bound intermediate arithmetic too, not just the number of expressions.
fn small(x: &F) -> bool {
    [&x.num, &x.den]
        .iter()
        .all(|p| p.0.len() <= 12 && p.0.iter().all(|(m, c)| m.len() <= 12 && c.bits() <= 256))
}

fn operand(s: &str) -> String {
    if s.bytes().all(|b| b.is_ascii_digit()) {
        s.into()
    } else {
        format!("({s})")
    }
}

fn apply(field: &mut Field, terms: &[Term], op: &'static str, i: usize, j: usize) -> Option<Term> {
    let (a, b) = (&terms[i], &terms[j]);
    let value = match op {
        "+" => a.value.add(&b.value),
        "*" => a.value.mul(&b.value),
        "/" => {
            if field.zero(&b.value) {
                return None;
            }
            a.value.mul(&b.value.clone().inverse())
        }
        _ => {
            let mut value = function(field, op != "exp", a.value.clone()).ok()??;
            let text = if op == "sqrt" {
                root_limit(field).ok()?;
                value = field.sqrt(&value, a.value.clone());
                format!(r"\sqrt{{{}}}", a.text)
            } else {
                format!(r"\{op}({})", a.text)
            };
            return Some(Term {
                text,
                value,
                op,
                children: vec![i],
            });
        }
    };
    let text = format!("{}{op}{}", operand(&a.text), operand(&b.text));
    Some(Term {
        text,
        value,
        op,
        children: vec![i, j],
    })
}

fn grow(field: &mut Field, terms: &mut Vec<Term>, ops: &[&'static str], depth: usize) -> usize {
    let mut first = 0;
    let mut skipped = 0;
    for _ in 0..depth {
        let end = terms.len();
        if first == end {
            break;
        }
        for &op in ops {
            let start = terms.len();
            // Every pair touches the newest layer. For division visit both
            // orientations before moving on to the next partner.
            let unary = matches!(op, "ln" | "exp" | "sqrt");
            let args = (0..if unary { 1 } else { end }).flat_map(|j| {
                (first.max(j)..end).flat_map(move |i| {
                    let pair = if unary { (i, i) } else { (j, i) };
                    std::iter::once(pair).chain((op == "/" && i != j).then_some((i, j)))
                })
            });
            for (i, j) in args.take(TRIES) {
                if let Some(term) = apply(field, terms, op, i, j).filter(|term| small(&term.value))
                {
                    insert(field, terms, term);
                    if terms.len() - start == KEEP {
                        break;
                    }
                } else {
                    skipped += 1;
                }
            }
        }
        first = end;
    }
    skipped
}

struct Match {
    support: Vec<usize>,
    p: Poly,
}

impl Match {
    fn score(&self, terms: &[Term]) -> (Reverse<usize>, usize, usize, u64) {
        (
            Reverse(self.support.len()),
            self.support.iter().map(|&i| terms[i].text.len()).sum(),
            self.p.0.keys().map(Vec::len).max().unwrap(),
            self.p.0.values().map(Z::bits).sum(),
        )
    }
}

// Clear the window's denominators just once. At every step the columns
// represent all monomials through that degree on one common scale.
fn search(
    field: &Field,
    terms: &[Term],
    ids: &[usize],
    degree: usize,
    hits: &mut BTreeMap<Vec<usize>, Match>,
) {
    if ids.len() < 2 {
        return;
    }
    let values: Vec<_> = ids.iter().map(|&i| terms[i].value.clone()).collect();
    let (nums, den) = clear(&values);
    let mut ms: Vec<Vec<usize>> = vec![vec![]];
    let mut columns = vec![Poly::integer(1.into())];
    let mut first = 0;
    for _ in 0..degree {
        let end = ms.len();
        for k in first..end {
            let start = ms[k].last().copied().unwrap_or(0);
            for (i, num) in nums.iter().enumerate().skip(start) {
                let mut m = ms[k].clone();
                m.push(i);
                ms.push(m);
                columns.push(columns[k].mul(num));
            }
        }
        for p in &mut columns[..end] {
            *p = p.mul(&den);
        }
        first = end;
    }
    for row in field.monomial_kernel(&columns) {
        let nonzero: Vec<_> = ms.iter().zip(row).filter(|(_, c)| *c != Z::ZERO).collect();
        let mut support: Vec<_> = nonzero
            .iter()
            .flat_map(|(m, _)| m.iter().map(|&i| ids[i]))
            .collect();
        support.sort_unstable();
        support.dedup();
        // A common monomial factor can be cancelled: these values are
        // nonzero. Skip such multiples and direct definitions.
        if !(2..=3).contains(&support.len())
            || nonzero[0]
                .0
                .iter()
                .any(|i| nonzero.iter().all(|(m, _)| m.contains(i)))
            || support
                .iter()
                .any(|&i| terms[i].children.iter().any(|j| support.contains(j)))
        {
            continue;
        }
        let p = Poly(
            nonzero
                .into_iter()
                .map(|(m, c)| {
                    let m = m
                        .iter()
                        .map(|&i| support.binary_search(&ids[i]).unwrap())
                        .collect();
                    (m, c)
                })
                .collect(),
        );
        let h = Match { support, p };
        if hits
            .get(&h.support)
            .is_none_or(|old| h.score(terms) < old.score(terms))
        {
            hits.insert(h.support.clone(), h);
        }
    }
}

// Use small graph equations for the subtuple ideal. A sum of high
// powers can make even three-coordinate elimination expensive.
fn eligible(a: &F) -> bool {
    if rational(a) || a.den.0.len() != 1 || a.num.0.len() > 3 {
        return false;
    }
    let den = a.den.0.keys().next().unwrap().len();
    let bound = if a.num.0.len() == 1 { 6 } else { 1 };
    a.num.0.keys().all(|m| m.len() + den <= bound)
}

fn find(field: &Field, terms: &[Term], degree: usize) -> (usize, Vec<Match>) {
    let mut hits = BTreeMap::new();
    let eligible: Vec<_> = terms
        .iter()
        .enumerate()
        .filter_map(|(i, t)| eligible(&t.value).then_some(i))
        .collect();
    for op in OPS.into_iter().chain(["seed", "all"]) {
        let ids: Vec<_> = eligible
            .iter()
            .copied()
            .filter(|&i| op == "all" || terms[i].op == op)
            .take(WINDOW)
            .collect();
        search(field, terms, &ids, degree, &mut hits);
    }
    let mut hits: Vec<_> = hits.into_values().collect();
    hits.sort_by_key(|h| h.score(terms));
    (eligible.len(), hits)
}

/// Grow a bounded sample of expressions, then rank exact identities of
/// small support that lie outside the ideal of their proper subtuples.
pub fn generate(
    seeds: &str,
    operations: &str,
    depth: usize,
    degree: usize,
) -> Result<String, String> {
    if depth > DEPTH || degree > DEGREE {
        return Err(format!("expected depth 0..{DEPTH} and degree 0..{DEGREE}"));
    }
    let requested: Vec<_> = operations.split(',').map(str::trim).collect();
    if requested.iter().any(|op| !OPS.contains(op)) {
        return Err("expected comma-separated operations: +, *, /, ln, exp, sqrt".into());
    }
    let ops: Vec<_> = OPS
        .into_iter()
        .filter(|op| requested.contains(op))
        .collect();
    let inputs = family::expand(seeds)?;
    let count = inputs.len();
    if count > SEEDS {
        return Err(format!("expected at most {SEEDS} seeds"));
    }
    if inputs.iter().map(String::len).sum::<usize>() > BYTES {
        return Err(format!("seeds exceed {BYTES} bytes after expansion"));
    }
    let (program, targets) = tex::tuple(&inputs.join(" , "))?;
    let (mut field, _) = Field::build(&[]).unwrap();
    field.adjoin(false, F::constant(1));
    let Some(values) = seed_values(&mut field, &program)? else {
        return Ok("Undefined".into());
    };
    let mut terms = vec![];
    for (text, target) in inputs.into_iter().zip(targets) {
        let value = target.substitute(&values);
        if !small(&value) {
            return Err("seed exceeds the arithmetic size limit".into());
        }
        insert(
            &field,
            &mut terms,
            Term {
                text,
                value,
                op: "seed",
                children: vec![],
            },
        );
    }
    let n = terms.len();
    let skipped = grow(&mut field, &mut terms, &ops, depth);
    let (eligible, hits) = find(&field, &terms, degree);
    let nodes: Vec<_> = field
        .nodes
        .iter()
        .zip(&field.rules)
        .map(|(node, rule)| {
            if let Some(rule) = rule {
                format!("sqrt({})", fraction(rule.value.clone(), &[]))
            } else if node.log {
                format!("ln({})", fraction(node.arg.clone(), &[]))
            } else {
                "e".into()
            }
        })
        .collect();
    let mut results = String::new();
    let candidates = hits.len();
    let mut checked = 0;
    let mut found = 0;
    for Match { support, mut p } in hits.into_iter().take(CHECKS) {
        checked += 1;
        let values: Vec<_> = support.iter().map(|&i| terms[i].value.clone()).collect();
        field.verify_witness(&values, &mut p);
        let ideal = field.ideal(&values);
        let inherited = ideal::inherited(&ideal, support.len());
        let r = ideal::normal_form(&p, &inherited);
        if r.num.is_zero() {
            continue;
        }
        let names = labels(support.len());
        let tuple = support
            .iter()
            .map(|&i| terms[i].text.as_str())
            .collect::<Vec<_>>()
            .join(", ");
        let proof = values
            .into_iter()
            .zip(&names)
            .map(|(x, name)| format!("{name} = {}", fraction(x, &nodes)))
            .collect::<Vec<_>>()
            .join("; ");
        write!(results,
            "\n\nTuple: {tuple}\nPolynomial: {} = 0\nProof: {proof}; exact substitution gives 0\nSubtuple remainder: {}",
            polynomial(&p, &names), fraction(r, &names)
        ).unwrap();
        found += 1;
        if found == RESULTS {
            break;
        }
    }
    Ok(format!(
        "Distinct seeds: {n} of {count}\n\
         Generated: {} distinct values through depth {depth}; {skipped} invalid or unsupported attempts\n\
         Sample: up to {KEEP} new values in {TRIES} attempts per operation per depth; first {WINDOW} overall, per operation and from seeds among {eligible} eligible nonrational values. Not exhaustive.\n\
         Subtuple tests: {checked} of {candidates} candidate pairs and triples (limit {CHECKS})\n\
         Matches: {found} (at most {RESULTS}, total degree <= {degree}){results}",
        terms.len() - n
    ))
}

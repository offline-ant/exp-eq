//! Three views of the same evaluation map: a first witness, the whole kernel,
//! and a checkable division certificate for a user-supplied polynomial.
use super::{
    F, Field, Poly, ideal, normalize,
    polynomial::degree,
    query,
    report::{fraction, polynomial},
    tex,
};
use std::fmt::{self, Write};

pub(super) fn labels(count: usize) -> Vec<String> {
    (1..=count).map(|i| format!("x{i}")).collect()
}

fn total(p: &Poly) -> usize {
    p.0.keys().map(Vec::len).max().unwrap()
}

#[derive(Debug, PartialEq, Eq)]
pub enum Independence {
    Rank {
        rank: usize,
        count: usize,
        /// Zero-based indices of an input-order transcendence basis.
        basis: Vec<usize>,
        /// Minimum total degree and a primitive polynomial in x1,...,xn.
        relation: Option<(usize, String)>,
    },
    Undefined,
}

impl fmt::Display for Independence {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Rank {
            rank,
            count,
            basis,
            relation,
        } = self
        else {
            return out.write_str("Undefined");
        };
        let verdict = match (*count, *rank) {
            (1, 1) => "Transcendental",
            (1, 0) => "Algebraic",
            (n, r) if r == n => "Algebraically independent",
            _ => "Algebraically dependent",
        };
        let names = basis
            .iter()
            .map(|i| format!("x{}", i + 1))
            .collect::<Vec<_>>();
        write!(
            out,
            "{verdict}\nTranscendence degree: {rank} of {count}\nTranscendence basis: {}",
            if names.is_empty() {
                "none".into()
            } else {
                names.join(", ")
            }
        )?;
        if let Some((degree, equation)) = relation {
            write!(out, "\nMinimum degree {degree}: {equation} = 0")?;
        }
        Ok(())
    }
}

struct Tuple {
    field: Field,
    values: Vec<F>,
    free: Vec<usize>,
    names: Vec<String>,
    circuit: Option<Vec<usize>>,
}

impl Tuple {
    fn closed((program, targets): (Vec<tex::Instruction>, Vec<F>)) -> Option<Self> {
        let (field, nodes) = Field::build(program)?;
        let values: Vec<_> = targets
            .iter()
            .map(|t| normalize(t.substitute(&nodes)))
            .collect();
        Some(Self::new(field, values))
    }

    fn new(field: Field, values: Vec<F>) -> Self {
        let (free, mut dependent) = field.eliminate(&values, 0..values.len());
        let circuit = (dependent.len() == 1).then(|| dependent.pop().unwrap().1);
        Self {
            names: labels(values.len()),
            circuit,
            field,
            values,
            free,
        }
    }

    fn verdict(&self, witness: Option<&Poly>) -> Independence {
        Independence::Rank {
            rank: self.free.len(),
            count: self.values.len(),
            basis: self.free.clone(),
            relation: witness.map(|p| (total(p), polynomial(p, &self.names))),
        }
    }

    fn ideal(&self) -> Vec<Poly> {
        if self.free.len() == self.values.len() {
            return vec![];
        }
        if let Some(indices) = &self.circuit
            && let Some(p) = ideal::ratio_circuit(&self.values, indices)
        {
            assert!(self.field.zero(&p.substitute(&self.values)));
            return vec![p];
        }
        let basis = self.field.ideal(&self.values);
        assert!(!basis.is_empty());
        basis
    }
}

/// Determine rank first; only search for an equation if it must exist.
pub fn independence(input: &str) -> Result<Independence, String> {
    let Some(t) = Tuple::closed(tex::tuple(input)?) else {
        return Ok(Independence::Undefined);
    };
    let witness = match t.values.len() - t.free.len() {
        0 => None,
        // A height-one prime has just one generator. Eliminate directly
        // instead of enumerating all monomials up to a possibly huge degree.
        1 => t.ideal().pop(),
        _ => t.field.shortest(&t.values, None),
    };
    Ok(t.verdict(witness.as_ref()))
}

/// Generate the full relation ideal, not just one equation per dependent entry.
pub fn relations(input: &str) -> Result<String, String> {
    let Some(t) = Tuple::closed(tex::tuple(input)?) else {
        return Ok("Undefined".into());
    };
    Ok(describe(t, true))
}

/// All rational polynomial identities of functions on their common domain.
pub fn laws(input: &str) -> Result<String, String> {
    let (field, values) = super::laws::compile(input)?;
    Ok(describe(Tuple::new(field, values), false))
}

fn describe(t: Tuple, signs: bool) -> String {
    let basis = t.ideal();
    let mut out = t.verdict(basis.first()).to_string();
    if basis.is_empty() {
        return format!("{out}\nRelation ideal: zero");
    }
    let equations = t.field.explain(&t.values, &t.free, &basis);
    for (i, p) in equations {
        let d = degree(&p, i);
        let signs = if signs && d > 1 {
            format!("; signs {}", t.field.signs(p.clone(), i, &t.values))
        } else {
            String::new()
        };
        write!(
            out,
            "\n{} (degree {d}{signs}): {} = 0",
            t.names[i],
            polynomial(&p, &t.names)
        )
        .unwrap();
    }
    let inherited = ideal::inherited(&basis, t.values.len());
    let mut joint = Vec::new();
    for (i, g) in basis.iter().enumerate() {
        let label = format!("g{}", i + 1);
        write!(out, "\n{label}: {} = 0", polynomial(g, &t.names)).unwrap();
        if !ideal::normal_form(g, &inherited).num.is_zero() {
            joint.push(label);
        }
    }
    write!(
        out,
        "\nOutside the subtuple ideal: {}",
        if joint.is_empty() {
            "none".into()
        } else {
            joint.join(", ")
        }
    )
    .unwrap();
    out
}

/// For a polynomial P (or lhs - rhs), return a certificate P = r + Σ qᵢgᵢ.
pub fn reduce(input: &str, expression: &str) -> Result<String, String> {
    let parsed = tex::tuple(input)?;
    let p = query::parse(expression, parsed.1.len())?;
    let Some(t) = Tuple::closed(parsed) else {
        return Ok("Undefined".into());
    };
    Ok(check(&t, p))
}

/// Test a candidate on the whole domain, not at sample parameter values.
pub fn check_law(input: &str, expression: &str) -> Result<String, String> {
    let (field, values) = super::laws::compile(input)?;
    let p = query::parse(expression, values.len())?;
    Ok(check(&Tuple::new(field, values), p))
}

fn check(t: &Tuple, p: F) -> String {
    let basis = t.ideal();
    let (qs, r) = ideal::certificate(&p.num, &basis);
    let unscale = |q: F| {
        normalize(F {
            num: q.num,
            den: q.den.mul(&p.den),
        })
    };
    let r = unscale(r);
    let zero = r.num.is_zero();
    assert_eq!(zero, t.field.zero(&p.substitute(&t.values)));
    let verdict = if zero {
        "Identity holds"
    } else {
        "Not an identity"
    };
    let mut out = format!(
        "{verdict}\nPolynomial: {}\nNormal form: {}",
        fraction(p.clone(), &t.names),
        fraction(r.clone(), &t.names)
    );
    if zero {
        let inherited = ideal::inherited(&basis, t.values.len());
        let test = match ideal::power_in(&p.num, &inherited, t.values.len()) {
            Some(1) => "member".to_string(),
            Some(k) => format!("not a member; first power in the ideal: {k}"),
            None => "no positive power belongs".to_string(),
        };
        write!(out, "\nSubtuple ideal: {test}").unwrap();
    }
    let mut sum = r;
    for (i, (q, g)) in qs.into_iter().zip(&basis).enumerate() {
        if q.num.is_zero() {
            continue;
        }
        let q = unscale(q);
        let j = i + 1;
        write!(
            out,
            "\ng{j}: {} = 0\nq{j}: {}",
            polynomial(g, &t.names),
            fraction(q.clone(), &t.names)
        )
        .unwrap();
        sum = sum.add(&F {
            num: q.num.mul(g),
            den: q.den,
        });
    }
    assert!(p.add(&sum.neg()).num.is_zero());
    out
}

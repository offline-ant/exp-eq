use super::{F, Field, Independence, Poly, Z, normalize, polynomial::degree};
use std::fmt::{self, Write};

impl fmt::Display for Independence {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        let Self::Rank { rank, count } = *self else {
            return out.write_str("Undefined");
        };
        let verdict = match (count, rank) {
            (1, 1) => "Transcendental",
            (1, 0) => "Algebraic",
            (n, r) if r == n => "Algebraically independent",
            _ => "Algebraically dependent",
        };
        let relation = if rank == count { "No" } else { "A" };
        write!(
            out,
            "{verdict}\nTranscendence degree: {rank} of {count}\n{relation} nonzero polynomial with rational coefficients vanishes on this input."
        )
    }
}

fn polynomial(p: &Poly, names: &[String]) -> String {
    let mut out = String::new();
    for (m, c) in p.0.iter().rev() {
        if c < &Z::ZERO {
            out.push('-');
        } else if !out.is_empty() {
            out.push('+');
        }
        let mut factors = vec![];
        if m.is_empty() || c.magnitude() != &1u32.into() {
            factors.push(c.magnitude().to_string());
        }
        for group in m.chunk_by(|a, b| a == b) {
            let name = &names[group[0]];
            factors.push(if group.len() == 1 {
                name.clone()
            } else {
                format!("{name}^{}", group.len())
            });
        }
        out.push_str(&factors.join("*"));
    }
    if out.is_empty() { "0".into() } else { out }
}

fn fraction(v: F, names: &[String]) -> String {
    let v = normalize(v);
    let a = polynomial(&v.num, names);
    if v.den.as_integer() == Some(1.into()) {
        return a;
    }
    let b = polynomial(&v.den, names);
    let a = if v.num.0.len() > 1 {
        format!("({a})")
    } else {
        a
    };
    let b = if v.den.as_integer().is_some() {
        b
    } else {
        format!("({b})")
    };
    format!("{a}/{b}")
}

fn exp(x: &str) -> String {
    if x == "1" {
        "e".into()
    } else {
        format!("exp({x})")
    }
}

// P(z) = a z^d + b. Return -b/a.
fn solve_linear(p: Poly, z: usize, d: usize) -> F {
    let mut num = Poly::default();
    let mut den = Poly::default();
    for (mut m, c) in p.0 {
        if m.last() == Some(&z) {
            m.truncate(m.len() - d);
            den.0.insert(m, c);
        } else {
            num.0.insert(m, -c);
        }
    }
    normalize(F { num, den })
}

impl Field {
    pub fn report(&self, target: &F) -> String {
        let space = self.support(target);
        let mut out = format!("Dimension: {}\n", space.len());
        let mut names = vec![];
        for (node, rule) in self.nodes.iter().zip(&self.rules) {
            let arg = fraction(node.arg.clone(), &names);
            names.push(match rule {
                Some(root) if root.degree == 2 => {
                    format!("sqrt({})", fraction(root.value.clone(), &names))
                }
                _ if node.log => format!("ln({arg})"),
                _ => exp(&arg),
            });
        }
        let mut graph = vec![];
        let mut labels = vec![];
        let mut expressions = vec![];
        for (i, c) in space.iter().enumerate() {
            let mut x = normalize(self.sum(c));
            let mut y = self.product(c);
            if x.num.as_integer().is_some_and(|a| a < Z::ZERO) && x.den.as_integer().is_some() {
                x = x.neg();
                y = y.inverse();
            }
            let xn = if c
                .iter()
                .zip(&self.pairs)
                .all(|(k, p)| *k == Z::ZERO || p.log)
            {
                format!("ln({})", fraction(y.clone(), &names))
            } else {
                fraction(x.clone(), &names)
            };
            let index = i + 1;
            writeln!(out, "x{index} = {xn}; y{index} = exp(x{index})").unwrap();
            labels.extend([format!("x{index}"), format!("y{index}")]);
            expressions.extend([xn.clone(), exp(&xn)]);
            graph.extend([x, y]);
        }
        let mut p = self.over_graph(&graph, target);
        let z = graph.len();
        let d = degree(&p, z);
        writeln!(out, "Degree: {d}").unwrap();
        let mut args = graph;
        args.push(target.clone());
        assert!(self.zero(&p.substitute(&args)));
        if d == 1 {
            let v = solve_linear(p, z, 1);
            let answer = if v.den.as_integer() == Some(1.into())
                && v.num.0.len() == 1
                && v.num.0.keys().next().unwrap().len() == 1
                && v.num.0.values().next() == Some(&1.into())
            {
                fraction(v, &expressions)
            } else {
                fraction(v, &labels)
            };
            write!(out, "Difference: {answer}").unwrap();
        } else {
            labels.push("z".into());
            if p.0
                .iter()
                .find(|(m, _)| m.iter().filter(|&&i| i == z).count() == d)
                .unwrap()
                .1
                < &Z::ZERO
            {
                for c in p.0.values_mut() {
                    *c = -&*c;
                }
            }
            if d == 2
                && !p
                    .0
                    .keys()
                    .any(|m| m.iter().filter(|&&i| i == z).count() == 1)
            {
                let sign = if self.positive(target) { "" } else { "-" };
                let square = solve_linear(p.clone(), z, 2);
                writeln!(out, "Difference: {sign}sqrt({})", fraction(square, &labels)).unwrap();
            } else {
                writeln!(out, "Difference: real root z").unwrap();
            }
            writeln!(out, "P(z) = {}", polynomial(&p, &labels)).unwrap();
            // Thom's lemma: the derivative signs distinguish the real roots.
            let mut q = p;
            let mut signs = vec![];
            for _ in 0..d {
                q = q.derivative(z);
                let a = q.substitute(&args);
                signs.push(if self.zero(&a) {
                    "0"
                } else if self.positive(&a) {
                    "+"
                } else {
                    "-"
                });
            }
            write!(out, "Derivative signs (orders 1..{d}): {}", signs.join(" ")).unwrap();
        }
        out
    }
}

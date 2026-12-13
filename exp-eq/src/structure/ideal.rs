//! The kernel of evaluation at a tuple of field elements.
use super::{F, Field, Poly, Z, gcd, normalize};
use std::{borrow::Borrow, collections::BTreeSet};

// Eliminate the graph (including the inverses) before the tuple. Within
// each block use graded reverse lexicographic order, later labels larger.
// Sorted lists compare at the *first* index where multiplicities differ.
fn key(m: &[usize], first: usize) -> (usize, &[usize], usize, &[usize]) {
    let (a, b) = m.split_at(m.partition_point(|&i| i < first));
    (a.len(), a, b.len(), b)
}

fn leading(p: &Poly, first: usize) -> (&Vec<usize>, &Z) {
    p.0.iter().max_by_key(|(m, _)| key(m, first)).unwrap()
}

pub(super) fn divides(a: &[usize], b: &[usize]) -> bool {
    let mut vars = b.iter();
    a.len() <= b.len() && a.iter().all(|i| vars.any(|j| i == j))
}

// a/gcd(a,b), also lcm(a,b)/b.
fn difference(a: &[usize], b: &[usize]) -> Vec<usize> {
    let mut vars = b.iter().peekable();
    let mut out = vec![];
    for i in a {
        while vars.next_if(|&j| j < i).is_some() {}
        if vars.next_if_eq(&i).is_none() {
            out.push(*i);
        }
    }
    out
}

fn multiple(p: &Poly, m: Vec<usize>, c: Z) -> Poly {
    p.mul(&Poly([(m, c)].into()))
}

// Pseudo-division maintains den * input = p + num + sum(q_i * g_i).
// Pass an empty slice to omit the quotient numerators during Buchberger.
fn divide(
    mut p: Poly,
    first: usize,
    basis: &[(Vec<usize>, impl Borrow<Poly>)],
    quotients: &mut [Poly],
) -> F {
    let mut num = Poly::default();
    let mut den = Z::from(1);
    while !p.is_zero() {
        let (m, c) = leading(&p, first);
        if let Some(i) = basis.iter().position(|(n, _)| divides(n, m)) {
            let (n, g) = &basis[i];
            let g = g.borrow();
            let d = &g.0[n];
            let factor = gcd(c.clone(), d.clone());
            let term = Poly([(difference(m, n), c / &factor)].into());
            let scale = d / factor;
            if scale != 1.into() {
                den *= &scale;
                for poly in [&mut p, &mut num].into_iter().chain(quotients.iter_mut()) {
                    for x in poly.0.values_mut() {
                        *x *= &scale;
                    }
                }
            }
            p = p.sub(&g.mul(&term));
            if let Some(q) = quotients.get_mut(i) {
                // The lead strictly decreases, so this monomial is new for g.
                q.0.extend(term.0);
            }
        } else {
            let m = m.clone();
            let c = p.0.remove(&m).unwrap();
            num.0.insert(m, c);
        }
    }
    F {
        num,
        den: Poly::integer(den),
    }
}

fn divisors(basis: &[Poly]) -> Vec<(Vec<usize>, &Poly)> {
    basis.iter().map(|g| (leading(g, 0).0.clone(), g)).collect()
}

/// The unique rational remainder for a Gröbner basis in the tuple order.
pub(super) fn normal_form(p: &Poly, basis: &[Poly]) -> F {
    normalize(divide(p.clone(), 0, &divisors(basis), &mut []))
}

/// Return q and r with p = sum(q_i * basis_i) + r and r in normal form.
pub(super) fn certificate(p: &Poly, basis: &[Poly]) -> (Vec<F>, F) {
    let mut quotients = vec![Poly::default(); basis.len()];
    let r = divide(p.clone(), 0, &divisors(basis), &mut quotients);
    let q = quotients
        .into_iter()
        .map(|num| {
            normalize(F {
                num,
                den: r.den.clone(),
            })
        })
        .collect();
    (q, normalize(r))
}

fn primitive(mut p: Poly, first: usize) -> (Vec<usize>, Poly) {
    let (m, c) = leading(&p, first);
    let m = m.clone();
    let mut d = p.0.values().fold(Z::ZERO, |d, c| gcd(d, c.clone()));
    if c < &Z::ZERO {
        d = -d;
    }
    for c in p.0.values_mut() {
        *c /= &d;
    }
    (m, p)
}

fn eliminate(equations: Vec<Poly>, first: usize) -> Vec<Poly> {
    let mut basis: Vec<(Vec<usize>, Poly)> = vec![];
    let mut pairs = BTreeSet::<(usize, usize, usize)>::new();
    let mut input = equations.into_iter();
    loop {
        let p = if let Some(p) = input.next() {
            p
        } else if let Some((_, i, j)) = pairs.pop_first() {
            let (a, f) = &basis[i];
            let (b, g) = &basis[j];
            let left = multiple(f, difference(b, a), g.0[b].clone());
            left.sub(&multiple(g, difference(a, b), f.0[a].clone()))
        } else {
            break;
        };
        let p = divide(p, first, &basis, &mut []).num;
        if p.is_zero() {
            continue;
        }
        // Buchberger's product criterion. Visit small lcm degrees first.
        let (m, p) = primitive(p, first);
        for (i, (n, _)) in basis.iter().enumerate() {
            let extra = difference(&m, n).len();
            if extra < m.len() {
                pairs.insert((n.len() + extra, i, basis.len()));
            }
        }
        basis.push((m, p));
    }
    // A pure tuple lead implies a pure tuple polynomial. In increasing
    // leading order all possible divisors of any term come first.
    basis.retain(|(m, _)| key(m, first).0 == 0);
    basis.sort_by(|(m, _), (n, _)| (m.len(), m).cmp(&(n.len(), n)));
    let mut out: Vec<(Vec<usize>, Poly)> = vec![];
    for (m, p) in basis {
        if !out.iter().any(|(n, _)| divides(n, &m)) {
            out.push(primitive(divide(p, first, &out, &mut []).num, first));
        }
    }
    let labels = |m: Vec<usize>| m.into_iter().map(|i| i - first).collect();
    out.into_iter()
        .map(|(_, p)| Poly(p.0.into_iter().map(|(m, c)| (labels(m), c)).collect()))
        .collect()
}

/// Leading monomials of the ideal of identities already discovered. A
/// polynomial on the remaining monomials cannot be a consequence of them.
pub(super) fn excluded(known: &[Poly]) -> Vec<Vec<usize>> {
    eliminate(known.to_vec(), 0)
        .iter()
        .map(|g| leading(g, 0).0.clone())
        .collect()
}

/// Sum of all one-coordinate deletion ideals, in the original tuple ring.
/// The input is the interreduced basis returned by `Field::ideal`.
pub(super) fn inherited(basis: &[Poly], count: usize) -> Vec<Poly> {
    let mut generators = vec![];
    let mut project = BTreeSet::new();
    for g in basis {
        let vars: BTreeSet<_> = g.0.keys().flatten().copied().collect();
        if vars.len() < count {
            generators.push(g.clone());
        }
        // If every reducer involving i has i in its lead, division of an
        // i-free relation uses only i-free reducers, already inherited.
        let lead = leading(g, 0).0;
        project.extend(vars.into_iter().filter(|i| !lead.contains(i)));
    }
    if generators.len() == basis.len() || basis.len() == 1 {
        // Every nonzero multiple of a single generator uses all its variables.
        return generators;
    }
    for i in project {
        // Move i to the elimination block, leaving its tuple slot empty.
        // Dropping that block then restores every surviving label in place.
        let lift = |m: &[usize]| {
            let mut vars: Vec<_> = m.iter().map(|&j| if j == i { 0 } else { j + 1 }).collect();
            vars.sort_unstable();
            vars
        };
        let equations = basis
            .iter()
            .map(|g| Poly(g.0.iter().map(|(m, c)| (lift(m), c.clone())).collect()))
            .collect();
        generators.extend(eliminate(equations, 1));
    }
    eliminate(generators, 0)
}

// Rabinowitsch's trick: p belongs to the radical of J iff adjoining
// 1-t*p makes the ideal the whole ring. If so, find the least positive k
// with p^k in J. Reduce between multiplications to keep powers small.
pub(super) fn power_in(p: &Poly, basis: &[Poly], count: usize) -> Option<usize> {
    let r = normal_form(p, basis);
    if r.num.is_zero() {
        return Some(1);
    }
    if basis.is_empty() {
        return None;
    }
    let mut system = basis.to_vec();
    system.push(multiple(&r.num, vec![count], 1.into()).sub(&Poly::integer(1.into())));
    if !eliminate(system, 0)
        .iter()
        .any(|g| g.as_integer().is_some())
    {
        return None;
    }
    let mut power = r.num.clone();
    for k in 2.. {
        power = normal_form(&power.mul(&r.num), basis).num;
        if power.is_zero() {
            return Some(k);
        }
    }
    unreachable!()
}

// A circuit of n ratios xᵢ = Lᵢ(t)/Mᵢ(t) of homogeneous linear forms in
// n variables gives a square system (xᵢMᵢ - Lᵢ)t = 0. Its determinant
// vanishes. If not identically zero, it must generate the circuit ideal:
// the irreducible generator needs every xᵢ and the determinant is affine
// in each. Compute it by fraction-free Gaussian elimination (Bareiss).
pub(super) fn ratio_circuit(tuple: &[F], indices: &[usize]) -> Option<Poly> {
    let mut vars = BTreeSet::new();
    for &i in indices {
        let v = &tuple[i];
        for m in v.num.0.keys().chain(v.den.0.keys()) {
            let [j] = m[..] else { return None };
            vars.insert(j);
        }
    }
    let n = indices.len();
    if n != vars.len() || n == 0 {
        return None;
    }
    let mut rows: Vec<Vec<Poly>> = indices
        .iter()
        .map(|&i| {
            let v = &tuple[i];
            vars.iter()
                .map(|&j| {
                    let mut entry = Poly::default();
                    if let Some(c) = v.num.0.get(&[j][..]) {
                        entry.0.insert(vec![], -c);
                    }
                    if let Some(c) = v.den.0.get(&[j][..]) {
                        entry.0.insert(vec![i], c.clone());
                    }
                    entry
                })
                .collect()
        })
        .collect();
    let mut prev = Poly::integer(1.into());
    for i in 0..n {
        let k = (i..n).find(|&k| !rows[k][i].is_zero())?;
        rows.swap(k, i); // overall sign immaterial
        let (top, below) = rows.split_at_mut(i + 1);
        let pivot = &top[i];
        for row in below {
            for j in i + 1..n {
                let det = pivot[i].mul(&row[j]).sub(&pivot[j].mul(&row[i]));
                row[j] = super::polynomial::divide(det, &prev).unwrap();
            }
        }
        prev = pivot[i].clone();
    }
    Some(primitive(prev, 0).1)
}

impl Field {
    /// Interreduced Gröbner basis over Q, scaled to primitive integers.
    pub(super) fn ideal(&self, tuple: &[F]) -> Vec<Poly> {
        // The field zero test multiplies by the selector and clears root
        // denominators. Inverting them and all target denominators makes
        // those steps reversible in the quotient by these equations.
        // Separate inverses avoid expanding a product of denominators.
        let mut factors = vec![&self.selector];
        factors.extend(self.rules.iter().flatten().map(|r| &r.value.den));
        factors.extend(tuple.iter().map(|x| &x.den));
        factors.retain(|p| p.as_integer().is_none());
        factors.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        factors.dedup_by(|a, b| a.0 == b.0);
        let inverse = self.rules.len();
        let first = inverse + factors.len();
        let mut equations = vec![];
        for (i, rule) in self.rules.iter().enumerate() {
            if let Some(r) = rule {
                equations
                    .push(multiple(&r.value.den, vec![i; r.degree], 1.into()).sub(&r.value.num));
            }
        }
        for (i, x) in tuple.iter().enumerate() {
            equations.push(multiple(&x.den, vec![first + i], 1.into()).sub(&x.num));
        }
        for (i, p) in factors.into_iter().enumerate() {
            equations.push(multiple(p, vec![inverse + i], 1.into()).sub(&Poly::integer(1.into())));
        }
        let basis = eliminate(equations, first);
        assert!(basis.iter().all(|p| self.zero(&p.substitute(tuple))));
        basis
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ideal(input: &str) -> Vec<Poly> {
        let (program, targets) = crate::tex::tuple(input).unwrap();
        let (field, values) = Field::build(&program).unwrap();
        let tuple: Vec<_> = targets
            .iter()
            .map(|x| normalize(x.substitute(&values)))
            .collect();
        field.ideal(&tuple)
    }

    fn poly(terms: &[(i32, &[usize])]) -> Poly {
        Poly(
            terms
                .iter()
                .map(|(c, m)| (m.to_vec(), Z::from(*c)))
                .collect(),
        )
    }

    fn check(input: &str, expected: &[Poly]) {
        check_basis(&ideal(input), expected);
    }

    fn check_basis(basis: &[Poly], expected: &[Poly]) {
        assert_eq!(basis.len(), expected.len(), "{basis:?}");
        for (p, q) in basis.iter().zip(expected) {
            assert_eq!(p.0, q.0);
        }
    }

    #[test]
    fn two_quadratic_relations_force_a_cubic_reducer() {
        check(
            r"e+\sqrt{2}, e-\sqrt{2}, e^2",
            &[
                poly(&[(1, &[0, 1]), (-1, &[2]), (2, &[])]),
                poly(&[(1, &[1, 1]), (1, &[0, 0]), (-2, &[2]), (-4, &[])]),
                poly(&[
                    (1, &[0, 0, 0]),
                    (-2, &[0, 2]),
                    (1, &[1, 2]),
                    (-4, &[0]),
                    (-2, &[1]),
                ]),
            ],
        );
    }

    #[test]
    fn selector_retains_the_joint_choice_of_roots() {
        check(
            r"\sqrt{2}, \sqrt{8}, 1/(\sqrt{8}+\sqrt{2})",
            &[
                poly(&[(1, &[1]), (-2, &[0])]),
                poly(&[(6, &[2]), (-1, &[0])]),
                poly(&[(1, &[0, 0]), (-2, &[])]),
            ],
        );
    }

    #[test]
    fn root_denominator_excludes_a_spurious_component() {
        // The unlocalized root equation is (e+2)(x1²-e-1) = 0.
        check(
            r"\sqrt{(e*e+3e+2)/(e+2)}, e, 2e",
            &[
                poly(&[(1, &[2]), (-2, &[1])]),
                poly(&[(1, &[0, 0]), (-1, &[1]), (-1, &[])]),
            ],
        );
    }

    #[test]
    fn overlapping_log_cycles_require_target_denominators() {
        // Without localization, setting all graph logs to zero leaves the tuple free.
        check(
            r"\log_3 2, \log_5 3, \log_7 5, \log_{11} 7, \log_2 {11}, \log_2 3",
            &[
                poly(&[(1, &[0, 5]), (-1, &[])]),
                poly(&[(1, &[1, 2, 3, 4]), (-1, &[5])]),
            ],
        );
    }

    #[test]
    fn normal_form_preserves_scalar_and_already_irreducible_terms() {
        let basis = ideal("e, -3e/2, 1/3");
        let p = poly(&[(1, &[0, 0]), (1, &[1]), (1, &[2])]);
        let r = normal_form(&p, &basis);
        assert_eq!(r.den.as_integer(), Some(6.into()));
        assert_eq!(r.num.0, poly(&[(6, &[0, 0]), (-9, &[0]), (2, &[])]).0);
        let relation = poly(&[(4, &[1, 1]), (-9, &[0, 0])]);
        assert!(normal_form(&relation, &basis).num.is_zero());
    }

    fn check_certificate(p: &Poly, basis: &[Poly]) {
        let (q, r) = certificate(p, basis);
        let expected = normal_form(p, basis);
        assert_eq!(r.num.0, expected.num.0);
        assert_eq!(r.den.0, expected.den.0);
        assert_eq!(q.len(), basis.len());
        let mut sum = r;
        for (a, g) in q.into_iter().zip(basis) {
            assert!(a.den.as_integer().unwrap() > Z::ZERO);
            sum = sum.add(&F {
                num: a.num.mul(g),
                den: a.den,
            });
        }
        assert_eq!(sum.num.0, p.mul(&sum.den).0);
    }

    #[test]
    fn certificate_rescales_earlier_quotients_and_keeps_fractions_for_zero_remainder() {
        let basis = ideal("e, -3e/2, 1/2");
        check_certificate(&poly(&[(1, &[0, 0, 0]), (1, &[1, 1]), (1, &[2])]), &basis);
        let relation = poly(&[(1, &[1]), (3, &[0, 2])]);
        let (q, r) = certificate(&relation, &basis);
        assert!(r.num.is_zero());
        assert!(q.iter().all(|a| a.den.as_integer() == Some(2.into())));
        check_certificate(&relation, &basis);
    }

    #[test]
    fn pairwise_power_relations_generate_the_cube_but_not_the_joint_identity() {
        let basis = ideal(r"\exp(2), \exp(3), \exp(5)");
        let j = inherited(&basis, 3);
        let pairs = vec![
            poly(&[(1, &[0; 3]), (-1, &[1; 2])]),
            poly(&[(1, &[0; 5]), (-1, &[2; 2])]),
            poly(&[(1, &[1; 5]), (-1, &[2; 3])]),
        ];
        check_basis(&j, &eliminate(pairs, 0));
        let p = poly(&[(1, &[0, 1]), (-1, &[2])]);
        assert!(normal_form(&p, &basis).num.is_zero());
        assert_eq!(normal_form(&p, &j).num.0, p.0);
        let cube = p.mul(&p).mul(&p);
        assert!(normal_form(&cube, &j).num.is_zero());
        check_certificate(&cube, &j);
    }

    #[test]
    fn singleton_radical_equations_do_not_couple_the_signs() {
        let basis = ideal(r"\sqrt{2}, \sqrt{8}");
        let j = inherited(&basis, 2);
        check_basis(
            &j,
            &[
                poly(&[(1, &[0, 0]), (-2, &[])]),
                poly(&[(1, &[1, 1]), (-8, &[])]),
            ],
        );
        let p = poly(&[(1, &[1]), (-2, &[0])]);
        assert!(normal_form(&p, &basis).num.is_zero());
        assert_eq!(normal_form(&p, &j).num.0, p.0);
    }

    #[test]
    fn full_support_reducers_can_be_inherited_even_when_all_circuits_are_singletons() {
        // Each radical is a polynomial in their sum. The two pair ideals
        // therefore generate x1 - x2 - x3, unlike the singleton ideals.
        let basis = ideal(r"\sqrt{2}+\sqrt{3}, \sqrt{2}, \sqrt{3}");
        let j = inherited(&basis, 3);
        check_basis(&j, &basis);
        let p = poly(&[(1, &[0]), (-1, &[1]), (-1, &[2])]);
        assert!(normal_form(&p, &j).num.is_zero());
    }
}

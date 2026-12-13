//! Relations in the original tuple variables. Differential elimination finds
//! supports; rational elimination on monomials recovers their polynomials.
use super::{F, Field, Poly, Z};

impl Field {
    // Search across all dependencies, not just the individual circuits.
    // An entry in no fundamental circuit is transcendental over the rest.
    // A relation involving it would have a nonzero coefficient polynomial
    // of lower total degree vanishing on the rest.
    pub(super) fn shortest(&self, tuple: &[F], max_degree: Option<usize>) -> Option<Poly> {
        let (_, dependent) = self.eliminate(tuple, 0..tuple.len());
        if dependent.is_empty() {
            return None;
        }
        let mut vars: Vec<_> = dependent.into_iter().flat_map(|(_, c)| c).collect();
        vars.sort_unstable();
        vars.dedup();
        self.witness(tuple, &vars, max_degree)
    }

    fn witness(&self, tuple: &[F], vars: &[usize], max_degree: Option<usize>) -> Option<Poly> {
        let values: Vec<_> = vars.iter().map(|&i| tuple[i].clone()).collect();
        let p = self.relation(&values, max_degree, None, &[])?;
        let mut p = Poly(
            p.0.into_iter()
                .map(|(m, c)| (m.into_iter().map(|i| vars[i]).collect(), c))
                .collect(),
        );
        self.verify_witness(tuple, &mut p);
        Some(p)
    }

    pub(super) fn verify_witness(&self, tuple: &[F], p: &mut Poly) {
        // The kernel gives primitive integer rows. Make the first term of
        // highest total degree positive, breaking ties in input order.
        let (_, lead) =
            p.0.iter()
                .min_by_key(|(m, _)| std::cmp::Reverse(m.len()))
                .unwrap();
        if lead < &Z::ZERO {
            for c in p.0.values_mut() {
                *c = -&*c;
            }
        }
        assert!(self.zero(&p.substitute(tuple)));
    }

    // Each extra entry has a unique circuit with the basis. Its irreducible
    // equation stays irreducible when the unused independent entries are
    // adjoined, so it is minimal over the entire basis.
    pub(super) fn explain(
        &self,
        tuple: &[F],
        basis: &[usize],
        ideal: &[Poly],
    ) -> Vec<(usize, Poly)> {
        let rest = (0..tuple.len()).filter(|i| !basis.contains(i));
        let (free, dependent) = self.eliminate(tuple, basis.iter().copied().chain(rest));
        assert_eq!(free, basis);
        dependent
            .into_iter()
            .map(|(i, support)| {
                // A reduced generator on this circuit is already its irreducible
                // equation. Any proper multiple would have a divisible lead.
                let equation = ideal
                    .iter()
                    .find(|p| p.0.keys().flatten().all(|j| support.contains(j)))
                    .cloned()
                    .unwrap_or_else(|| self.witness(tuple, &support, None).unwrap());
                (i, equation)
            })
            .collect()
    }

    pub(super) fn circuits(&self, tuple: &[F], max_degree: usize) -> Vec<Poly> {
        if max_degree == 0 {
            return vec![];
        }
        let (basis, dependent) = self.eliminate(tuple, 0..tuple.len());
        let mut supports: Vec<_> = dependent.into_iter().map(|(_, c)| c).collect();

        // Release one basis element at a time. We have the fundamental
        // circuits for *every* basis containing the unreleased elements.
        // For a new basis B omitting x, exchange x back in for b outside
        // the unreleased set. In B-b+x we already know the circuits for b
        // and each e outside B+x. If both contain x, their union minus x
        // lies in B+e and contains exactly one circuit, the one for e in B.
        // Otherwise the old circuit persists. Every circuit is fundamental
        // for some basis. Do not discard high-degree supports during this step.
        for x in basis {
            let through: Vec<_> = (0..supports.len())
                .filter(|&i| supports[i].contains(&x))
                .collect();
            for (k, &i) in through.iter().enumerate() {
                for &j in &through[..k] {
                    let mut union: Vec<_> = supports[i]
                        .iter()
                        .chain(&supports[j])
                        .copied()
                        .filter(|&a| a != x)
                        .collect();
                    union.sort_unstable();
                    union.dedup();
                    if supports.iter().any(|c| c.iter().all(|i| union.contains(i))) {
                        continue;
                    }
                    let (_, mut circuits) = self.eliminate(tuple, union);
                    supports.push(circuits.pop().unwrap().1);
                }
            }
        }
        supports.sort_by(|a, b| a.len().cmp(&b.len()).then(a.cmp(b)));
        supports
            .iter()
            .filter_map(|c| self.witness(tuple, c, Some(max_degree)))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{structure::normalize, tex};

    fn tuple(input: &str) -> (Field, Vec<F>) {
        let (program, targets) = tex::tuple(input).unwrap();
        let (field, values) = Field::build(&program).unwrap();
        let tuple = targets
            .iter()
            .map(|t| normalize(t.substitute(&values)))
            .collect();
        (field, tuple)
    }

    fn check(p: &Poly, terms: &[(i32, &[usize])]) {
        assert_eq!(
            p.0,
            terms
                .iter()
                .map(|&(c, m)| (m.to_vec(), Z::from(c)))
                .collect()
        );
    }

    #[test]
    fn minimum_total_degree_over_the_whole_tuple() {
        let (f, t) = tuple("e, e^2, 2e");
        check(&f.shortest(&t, None).unwrap(), &[(2, &[0]), (-1, &[2])]);

        // The quadratic beats every circuit: the three pairwise equations
        // have degrees 3, 5 and 5.
        let (f, t) = tuple("e^2, e^3, e^5");
        assert!(f.circuits(&t, 2).is_empty());
        assert!(f.shortest(&t, Some(1)).is_none());
        check(
            &f.shortest(&t, Some(2)).unwrap(),
            &[(1, &[0, 1]), (-1, &[2])],
        );
    }

    #[test]
    fn hidden_linear_and_quadratic_relations() {
        let (f, t) = tuple(r"\ln(12), \ln(18), \ln(72)");
        check(
            &f.shortest(&t, None).unwrap(),
            &[(4, &[0]), (1, &[1]), (-3, &[2])],
        );
        let (f, t) = tuple(r"e+\ln(2), e\ln(2), e^2+\ln(2)^2");
        check(
            &f.shortest(&t, None).unwrap(),
            &[(1, &[0, 0]), (-2, &[1]), (-1, &[2])],
        );
        let (f, t) = tuple(r"e+\sqrt{2}, e-\sqrt{2}");
        check(
            &f.shortest(&t, None).unwrap(),
            &[(1, &[0, 0]), (-2, &[0, 1]), (1, &[1, 1]), (-8, &[])],
        );
        let (f, t) = tuple(r"\sqrt{2}");
        check(&f.shortest(&t, None).unwrap(), &[(1, &[0, 0]), (-2, &[])]);
    }

    #[test]
    fn basis_explanations_include_constants_and_keep_original_indices() {
        let (f, t) = tuple(r"0, e^2, -6/4, \ln(3), e, \sqrt{2}, e/\ln(3)");
        let basis = f.independent_indices(&t);
        assert_eq!(basis, [1, 3]);
        let relations = f.explain(&t, &basis, &[]);
        assert_eq!(
            relations.iter().map(|(i, _)| *i).collect::<Vec<_>>(),
            [0, 2, 4, 5, 6]
        );
        check(&relations[0].1, &[(1, &[0])]);
        check(&relations[1].1, &[(2, &[2]), (3, &[])]);
        check(&relations[2].1, &[(1, &[4, 4]), (-1, &[1])]);
        check(&relations[3].1, &[(1, &[5, 5]), (-2, &[])]);
        check(&relations[4].1, &[(1, &[3, 3, 6, 6]), (-1, &[1])]);
        // Another basis can lower the target degree.
        check(
            &f.explain(&t, &[4, 3], &[])[4].1,
            &[(1, &[3, 6]), (-1, &[4])],
        );
    }

    #[test]
    fn independent_and_codimension_one_need_no_large_search() {
        let (f, t) = tuple(r"e, \ln(2), \ln(3), \ln(5), \ln(7), \ln(11), e^{11}");
        assert_eq!(f.independent_indices(&t), [0, 1, 2, 3, 4, 5]);
        assert!(f.circuits(&t[..6], 20).is_empty());
        assert!(f.shortest(&t[..6], Some(20)).is_none());
        assert!(f.shortest(&t, Some(10)).is_none());
        let c = f.circuits(&t, 11);
        assert_eq!(c.len(), 1);
        check(&c[0], &[(1, &[0; 11]), (-1, &[6])]);
    }

    #[test]
    fn all_simple_cycles_in_the_complete_graph_on_four_logs() {
        let (f, t) = tuple(r"\log_2 3,\log_2 5,\log_2 7,\log_3 5,\log_3 7,\log_5 7");
        assert_eq!(f.independent_indices(&t), [0, 1, 2]);
        assert!(f.circuits(&t, 1).is_empty());
        assert_eq!(f.circuits(&t, 2).len(), 6);
        let c = f.circuits(&t, 3);
        assert_eq!(c.len(), 7);
        check(&c[3], &[(1, &[3, 5]), (-1, &[4])]);
        check(&c[5], &[(1, &[0, 3, 5]), (-1, &[2])]);
    }

    #[test]
    fn degree_cutoff_does_not_prune_intermediate_circuits() {
        let (f, t) = tuple("e, e^7, 2e^7");
        let c = f.circuits(&t, 1);
        assert_eq!(c.len(), 1);
        check(&c[0], &[(2, &[1]), (-1, &[2])]);
    }

    #[test]
    fn reciprocal_sum_from_quadratic_bases() {
        // (3+sqrt(2))(5+sqrt(2)) = 17+8sqrt(2).
        let (f, t) = tuple(r"\log_{3+\sqrt{2}}(11),\log_{5+\sqrt{2}}(11),\log_{17+8\sqrt{2}}(11)");
        let c = f.circuits(&t, 2);
        assert_eq!(c.len(), 1);
        check(&c[0], &[(1, &[0, 1]), (-1, &[0, 2]), (-1, &[1, 2])]);
    }
}

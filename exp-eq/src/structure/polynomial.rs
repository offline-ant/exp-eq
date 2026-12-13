//! Recover polynomial relations by exact linear algebra on monomials.
use super::{
    F, Field, Poly, Z,
    linear::{clear, kernel},
};

pub fn degree(p: &Poly, var: usize) -> usize {
    p.0.keys()
        .map(|m| m.iter().filter(|&&i| i == var).count())
        .max()
        .unwrap_or(0)
}

fn total(p: &Poly) -> usize {
    p.0.keys().map(Vec::len).max().unwrap_or(0)
}

fn monomials(vars: &[usize], n: usize, prefix: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    if n == 0 {
        out.push(prefix.clone());
        return;
    }
    for (j, &i) in vars.iter().enumerate() {
        prefix.push(i);
        monomials(&vars[j..], n - 1, prefix, out);
        prefix.pop();
    }
}

fn polynomial(ms: &[Vec<usize>], coeffs: Vec<Z>) -> Poly {
    Poly(
        ms.iter()
            .cloned()
            .zip(coeffs)
            .filter(|(_, c)| *c != Z::ZERO)
            .collect(),
    )
}

impl Field {
    // With independent parameters, the kernel ideal is principal. Its first
    // nonzero element in total degree is the primitive defining polynomial.
    // For dependent parameters, restrict the last degree and discard
    // relations whose leading coefficient vanishes at the parameters.
    pub(super) fn relation(
        &self,
        tuple: &[F],
        max_degree: Option<usize>,
        required: Option<usize>,
        excluded: &[Vec<usize>],
    ) -> Option<Poly> {
        let last = tuple.len() - 1;
        let vars: Vec<_> = (0..=last).collect();
        let (nums, den) = clear(tuple);
        let mut ms = vec![vec![]];
        let mut columns = vec![Poly::integer(1.into())];
        for n in 1..=max_degree.unwrap_or(usize::MAX) {
            // All columns use denominator den^n. Multiplying the individual
            // denominators of every monomial together can swamp the search.
            if den.as_integer() != Some(1.into()) {
                for v in &mut columns {
                    *v = v.mul(&den);
                }
            }
            let mut next = vec![];
            monomials(&vars, n, &mut vec![], &mut next);
            let previous = ms.len();
            for m in next {
                if excluded.iter().any(|lead| super::ideal::divides(lead, &m)) {
                    continue;
                }
                if required.is_some_and(|d| m.iter().filter(|&&i| i == last).count() > d) {
                    continue;
                }
                columns.push(
                    m.iter()
                        .fold(Poly::integer(1.into()), |a, &i| a.mul(&nums[i])),
                );
                ms.push(m);
            }
            if ms.len() == previous {
                return None;
            }
            for c in self.monomial_kernel(&columns) {
                let p = polynomial(&ms, c);
                if let Some(d) = required {
                    let lead = Poly(
                        p.0.iter()
                            .filter(|(m, _)| m.iter().filter(|&&i| i == last).count() == d)
                            .map(|(m, c)| (m[..m.len() - d].to_vec(), c.clone()))
                            .collect(),
                    );
                    if self.zero(&lead.substitute(tuple)) {
                        continue;
                    }
                }
                return Some(p);
            }
        }
        None
    }

    pub fn minimal(&self, params: &[F], z: &F) -> Poly {
        let mut tuple = params.to_vec();
        tuple.push(z.clone());
        self.relation(&tuple, None, None, &[]).unwrap()
    }

    // Over Q(T,u), a formal linear combination separates all embeddings
    // of Q(T,extras) over Q(T). Its degree is the full extension degree.
    fn extension(&self, t: &[F], extras: &[F]) -> usize {
        if extras.is_empty() {
            return 1;
        }
        let mut params = t.to_vec();
        let u = F::variable(self.nodes.len());
        let mut z = extras[0].clone();
        if extras.len() > 1 {
            params.push(u.clone());
            for x in &extras[1..] {
                z = z.mul(&u).add(x);
            }
        }
        degree(&self.minimal(&params, &z), params.len())
    }

    pub fn over_graph(&self, graph: &[F], target: &F) -> Poly {
        // Recover affine answers (including all rationals) in one pass.
        let mut columns = vec![F::constant(1)];
        columns.extend_from_slice(graph);
        columns.push(target.clone());
        let ms: Vec<_> = std::iter::once(vec![])
            .chain((0..=graph.len()).map(|i| vec![i]))
            .collect();
        if let Some(c) = kernel(self.rows(&columns), columns.len())
            .into_iter()
            .find(|c| c.last().unwrap() != &Z::ZERO)
        {
            return polynomial(&ms, c);
        }
        if graph.is_empty() {
            return self.minimal(&[], target);
        }
        let (t, mut extra) = self.split(graph);
        assert_eq!(t.len() * 2, graph.len());
        let before = self.extension(&t, &extra);
        extra.push(target.clone());
        let d = self.extension(&t, &extra) / before;
        self.relation(&columns[1..], None, Some(d), &[]).unwrap()
    }

    // Adjoining a d-th root may split into several fields. Separate them
    // with a primitive element and keep a multiplier zero on every other
    // component, nonzero at the actual positive root.
    pub fn select_root(&mut self, root: &F, d: usize) {
        let free: Vec<_> = self
            .rules
            .iter()
            .enumerate()
            .filter(|(_, rule)| rule.is_none())
            .map(|(i, _)| F::variable(i))
            .collect();
        for k in 1usize.. {
            let z = self.primitive.add(&root.mul(&F::constant(k)));
            let mut p = self.minimal(&free, &z);
            if degree(&p, free.len()) != d * self.degree {
                continue;
            }
            let mut params = free;
            params.push(z.clone());
            while let Some((a, b)) = factor(&p) {
                let left = a.substitute(&params);
                let right = b.substitute(&params);
                let mut bits = 40;
                loop {
                    if let Some(values) = self.intervals(bits) {
                        if left.num.eval(&values, bits).excludes_zero() {
                            self.selector = self.selector.mul(&left.num);
                            p = b;
                            break;
                        }
                        if right.num.eval(&values, bits).excludes_zero() {
                            self.selector = self.selector.mul(&right.num);
                            p = a;
                            break;
                        }
                    }
                    bits *= 2;
                }
            }
            self.primitive = z;
            self.degree = degree(&p, params.len() - 1);
            return;
        }
    }
}

// Kronecker interpolation: a proper integer factor of total degree at most
// half has divisor values on a full-rank set of integer evaluation points.
fn factor(p: &Poly) -> Option<(Poly, Poly)> {
    let bound = total(p) / 2;
    if bound == 0 {
        return None;
    }
    let mut vars: Vec<_> = p.0.keys().flatten().copied().collect();
    vars.sort_unstable();
    vars.dedup();
    let mut ms = vec![];
    for n in 0..=bound {
        monomials(&vars, n, &mut vec![], &mut ms);
    }
    ms.retain(|m| {
        vars.iter()
            .all(|&i| m.iter().filter(|&&j| i == j).count() <= degree(p, i))
    });
    let mut rows = vec![];
    let mut choices = vec![];
    let mut point = vec![0; vars.len()];
    let width = total(p) + bound + 1;
    loop {
        let eval = |m: &Vec<usize>| {
            m.iter()
                .fold(Z::from(1), |a, i| a * point[vars.binary_search(i).unwrap()])
        };
        let v: Z = p.0.iter().map(|(m, c)| eval(m) * c).sum();
        if v != Z::ZERO {
            rows.push(ms.iter().map(eval).collect());
            if super::linear::basis(rows.clone()).len() < rows.len() {
                rows.pop();
            } else {
                choices.push(divisors(v, choices.is_empty()));
                if rows.len() == ms.len() {
                    break;
                }
            }
        }
        let mut i = 0;
        while point[i] + 1 == width {
            point[i] = 0;
            i += 1;
        }
        point[i] += 1;
    }
    let mut indices = vec![0; rows.len()];
    loop {
        let mut system = rows.clone();
        for (i, row) in system.iter_mut().enumerate() {
            row.push(-&choices[i][indices[i]]);
        }
        let mut c = kernel(system, ms.len() + 1).pop().unwrap();
        if c.pop().unwrap().magnitude() == &1u32.into() {
            let f = polynomial(&ms, c);
            if total(&f) > 0
                && let Some(q) = divide(p.clone(), &f)
            {
                return Some((f, q));
            }
        }
        let mut i = 0;
        loop {
            if i == indices.len() {
                return None;
            }
            indices[i] += 1;
            if indices[i] < choices[i].len() {
                break;
            }
            indices[i] = 0;
            i += 1;
        }
    }
}

fn divisors(n: Z, positive: bool) -> Vec<Z> {
    let n = Z::from(n.magnitude().clone());
    let mut d = Z::from(1);
    let mut out = vec![];
    while &d * &d <= n {
        if &n % &d == Z::ZERO {
            out.push(d.clone());
            if &d * &d != n {
                out.push(&n / &d);
            }
        }
        d += 1;
    }
    if !positive {
        out.extend(out.clone().into_iter().map(|x| -x));
    }
    out
}

fn leading(p: &Poly) -> Option<(&Vec<usize>, &Z)> {
    p.0.iter().max_by_key(|(m, _)| (m.len(), *m))
}

pub(super) fn divide(mut p: Poly, f: &Poly) -> Option<Poly> {
    let (m, c) = leading(f)?;
    let mut q = Poly::default();
    while let Some((n, d)) = leading(&p) {
        if d % c != Z::ZERO {
            return None;
        }
        let mut mono = n.clone();
        for v in m {
            mono.remove(mono.binary_search(v).ok()?);
        }
        let term = Poly(std::collections::BTreeMap::from([(mono.clone(), d / c)]));
        q.0.insert(mono, d / c);
        p = p.sub(&term.mul(f));
    }
    Some(q)
}

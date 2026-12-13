# Next steps for exp-eq

Start by making **Independence** show one exact polynomial relation when a
list is dependent. This turns a verdict into an identity the user can check.
It also gives an automatic discovery tool something concrete to report.

## 1. Find one relation of minimum total degree

Label the inputs `x1, x2, …` in their original order. For example:

| Input | Expected relation, up to sign |
| --- | --- |
| `\ln(12), \ln(18), \ln(72)` | `4*x1 + x2 - 3*x3 = 0` |
| `e+\ln(2), e\ln(2), e^2+\ln(2)^2` | `x1^2 - 2*x2 - x3 = 0` |
| `e+\sqrt{2}, e-\sqrt{2}` | `(x1 - x2)^2 - 8 = 0` |

Keep the [rank test](exp-eq/src/structure/linear.rs) first. If the tuple
is independent, there is no relation to find. If it is dependent:

1. Reuse the [polynomial search](exp-eq/src/structure/polynomial.rs) on the
   **whole tuple**. At degree `d`, evaluate all monomials of total degree
   **at most** `d` in the exact input field.
2. Find a nonzero rational linear relation among those values. The first
   degree with a nontrivial kernel is the minimum: every polynomial of
   lower degree was in an earlier search space.
3. Clear denominators, divide out the coefficient gcd and fix the sign.
   Verify the polynomial by exact substitution before displaying it.

Return one witness, not necessarily the shortest or the only one. Test that
`e, e^2, 2e` gives a **linear** relation even though the first two entries
already satisfy a quadratic. Include a single algebraic input, independent
inputs and domain errors. Start with the CLI, then show the same result in
WebAssembly. Keep **Stop**: there are `binomial(n+d, d)` columns at degree
`d` for `n` inputs.

## 2. Explain every dependent entry

Keep the original indices of a maximal algebraically independent subset
found by differential elimination. For each remaining entry, including
rational constants, recover its minimal polynomial over the field generated
by that subset. Clear denominators to display a relation in the original
labels. With `n` inputs of rank `r`, this gives `n-r` equations.

This answers a different question from step 1. Each equation must involve
its chosen entry. Together they need not generate every relation among the
inputs or distinguish all real roots.

## 3. Search for identities automatically

Start with a small, bounded family of constants, such as logs of positive
quadratic numbers. Check short tuples for low-degree relations. Remove
duplicates and identities inherited from smaller tuples. Report the inputs
and the verified polynomial so each result can be replayed in the calculator.
A degree limit with no match does **not** prove independence.

## What can wait

Transcendence classification already works: pass one expression to
[Independence](exp-eq/README.md#test-algebraic-independence). Relation
recovery adds a minimal polynomial when the value is algebraic.

Solving equations with unknowns is a separate problem. A relation among
known constants does not locate or represent the solution of `exp(x)+x=3`.
Treat that as a separate project, not a prerequisite for discovery.

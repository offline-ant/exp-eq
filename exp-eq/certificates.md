# Checking algebraic independence without the solver

A certificate proves that **no nonzero polynomial with rational coefficients**
vanishes on the tuple in the file. The checker verifies each application
of [Schanuel’s bound, Theorem 1.1](../references/schanuel.tex).

Select **Waldschmidt’s pair**, then **Create certificate**. Read the
**Schanuel’s bound** or choose **Download certificate**. Open **Guide & tools**
and select **Verify certificate file**. This works offline and checks the
tuple in the file, not the input box. Compare it with the tuple you intended.

From `exp-eq/`:

```sh
cargo run --quiet -- --certify 'e, e^e, e^{e^e}' > tower.txt
cargo run --quiet -- --verify tower.txt
cargo run --quiet --locked --manifest-path verifier/Cargo.toml -- tower.txt
```

The last command builds a [separate executable](verifier/main.rs) without
the field builder or any search code. Add `--offline` if the dependencies
are cached. Both commands use the same [checker](src/verifier.rs). It
shares the input parser, exact arithmetic and real interval bounds with
the solver. This is independence from the search, not a second implementation
of those primitives or a machine-checked proof of their correctness.

## Example: Waldschmidt’s pair

In his [2021 lectures, slide 30](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/IntroductionTranscendentalNumbersPart8.pdf#page=30),
Michel Waldschmidt asked whether $\ln 2$ and $2^{\ln 2}$ are algebraically
independent. Two applications of Schanuel’s bound suffice:

1. Set $x=\ln 2$. Since $x\ne0$ and $\exp(x)=2$, the bound forces $x$
   to be transcendental.
2. Now $x,x^2$ are linearly independent over the rationals. The field of
   these arguments and their exponentials is $\mathbb Q(x,2^{\ln 2})$.
   The bound gives transcendence degree at least two, so the two generators
   are algebraically independent.

## Example: three exponentials

Write $t_1=e$, $t_2=\exp(t_1)$ and $t_3=\exp(t_2)$.

1. The argument $1$ is nonzero. Schanuel gives transcendence degree at
   least one for $\mathbb Q(t_1)$, so $t_1$ is transcendental.
2. Now $1,t_1$ are linearly independent over the rationals. Schanuel gives
   transcendence degree at least two for $\mathbb Q(t_1,t_2)$. These two
   generators must be algebraically independent.
3. Thus $1,t_1,t_2$ are linearly independent over the rationals. Schanuel
   gives transcendence degree at least three for $\mathbb Q(t_1,t_2,t_3)$.

The proof rewrites repeated subexpressions in terms of generators
already checked.

## What the checker validates

The first line names the TeX tuple. The [producer](src/structure/proof.rs)
supplies witness lines starting with `>`. The checker reads the tuple,
replays its operations using these witnesses, and compares the entire
proof with the deductions, including the conclusion. It accepts UTF-8
text with LF or CRLF line endings.

- **Rewrite.** For previous pairs $y_i=\exp(x_i)$, prove
  $d x=\sum c_i x_i$ by checking the known side: the additive identity
  for an exponential or $y^d=\prod y_i^{c_i}$ for a logarithm. Here the
  $c_i$ are integers and $d$ is positive. For exponential rewrites $d=1$.
  The checker tests divisors for zero and proves log arguments positive
  even if $d$ is even.
- **Extend.** The new argument or its exponential is already a rational
  function of earlier generators. For a new exponential the witness can
  first divide its argument by a nonzero integer, then recover the result
  by an integer power. Prove rational linear independence of the arguments
  by coefficient rank after clearing denominators. For a new logarithm,
  use character rows instead, as described below. Schanuel now forces the
  new generator to be transcendental over the previous ones.
- **Jacobian.** The requested constants are rational functions of the
  independent generators. The witness gives an integer point where all
  denominators are nonzero and the Jacobian has full row rank. Thus a
  maximal minor is not identically zero. In characteristic zero this
  proves algebraic independence of the requested constants, not just of
  the intermediate generators.

For example, try `--certify '\ln(2), \ln(3), e^{1/\ln(2)}'`.
Each character row supplies a prime $p$, an element $w$ of prime order
$q$, a common point for the earlier generators and entries $k_i$. Check
that each $y_i$ reduces to a unit there and that
$w^{k_i}=y_i^{(p-1)/q}\bmod p$. Because the earlier generators are
algebraically independent, a product identity holds as a rational function
and survives these substitutions. [Full rank modulo $q$](discovery.md#reconstructing-the-matrix)
then excludes every primitive multiplicative relation.

## Scope

This format covers rational functions of independent exponential and log
generators with the rewrites above. It does not certify general algebraic
extensions, dependence, minimality or an entire relation ideal. The
ordinary solver can handle cases the checker cannot, including general
roots. Witness sampling, interval precision and rewrite sizes are limited.
Failure to produce or verify a certificate does **not** establish dependence.
Large expressions can still exhaust memory or time.

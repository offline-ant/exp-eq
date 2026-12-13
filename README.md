# exp-eq

An exact calculator for real constants built from integers, arithmetic,
exponentials, logarithms and roots. It finds polynomial identities and can
also rule out identities of **every degree**. It does not solve equations for
unknowns.

[Download the standalone calculator](https://github.com/offline-ant/exp-eq/raw/refs/heads/main/docs/index.html)
or open `docs/index.html` from a checkout. It runs offline in the browser.
Select an example to run it, or enter a number, equation, list or range
and press **Solve**. Open **Full report** for details. **Stop** cancels
the calculation.

## Two questions from the literature

**Four exponentials.** Put $t=\log_2 3$. Then $2^t=3$. Must $3^t$ be
transcendental? **Yes.** This is a [case of the four exponentials theorem](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/IntroductionTranscendentalNumbersPart8.pdf#page=56).

Write $a=\ln 2$ and $b=\ln 3$. Unique factorization makes $a,b$ linearly
independent over $\mathbb Q$. Since their exponentials are rational,
[Schanuel’s bound](references/schanuel.tex) makes $a,b$ algebraically
independent. Thus $a,b,b^2/a$ are linearly independent: multiply a proposed
relation by $a$ to get a polynomial in $a,b$. Applying the bound again
gives transcendence degree three for $\mathbb Q(a,b,3^t)$, since
$3^t=\exp(b^2/a)$. Choose **Create certificate** to
[check the argument without the solver](exp-eq/certificates.md).

**Seven terms.** For fast logarithms, write
$a(n)=\tfrac12\ln((n+1)/(n-1))$. Large $n$ gives fast convergence of
the series for $\operatorname{arctanh}(1/n)$. Can the seven terms with
$n=28799,57121,62425,74359,246401,388961,672281$ span the logarithms of
the first seven primes over the rationals?

[Johansson](https://mathoverflow.net/a/426179) points out one dependency.
The calculator finds **rank four**. Here is a short check. In the
order above, three of the returned identities give

$$x_5=x_2-x_4,\qquad x_6=x_3-x_4,\qquad x_7=x_2-x_3.$$

Double each equation and exponentiate to check it by rational arithmetic.
For the first four terms, take the exponents of the primes $7,5,13,11$
in $(n+1)/(n-1)$, modulo two. The four rows are

$$\begin{pmatrix}1&0&0&0\\1&1&0&0\\0&0&1&0\\0&1&0&1\end{pmatrix}.$$

This matrix is invertible. Any primitive integer relation on the first
four terms would have all coefficients even, a contradiction. So the
seven terms cannot span seven independent prime logarithms. The solver
gets the same lower bound by [modular characters](exp-eq/discovery.md#checking-a-modular-certificate),
without factoring the arguments.

**Fast ln 2** uses four terms that span the logarithms of the first
**four** primes. The calculator recovers the coefficients of
[Zare’s formula](https://mathoverflow.net/a/125687):

$$\ln 2=144a(251)+54a(449)-38a(4801)+62a(8749).$$

## 27 logarithms, one relation

Choose **27 logarithms**. Write $L_k=\ln(k+\sqrt{2})$ for
$2\le k\le28$. The calculator labels these `x1` through `x27`, so `x1` is
$L_2$. It finds

$$L_2+L_5+L_{10}+L_{11}=2L_3+L_4+L_{28}.$$

There are two separate things to prove:

1. **The equation holds.** Exponentiate both sides. Both products equal
   $1638+1036\sqrt{2}$ by exact multiplication.
2. **The first 26 logarithms are algebraically independent.** The report
   gives 26 rows of a matrix over $\mathbb F_3$, using primes up to 439.
   Full rank proves that the log arguments are multiplicatively independent.
   [Schanuel’s bound](references/Schanuel.lean) then gives algebraic
   independence of their logarithms.

In this example the equation expresses the last entry in terms of the first
26. Substituting it into any other polynomial identity leaves a polynomial
in 26 independent numbers, so it must vanish identically. Thus **every**
rational polynomial identity on this list is a multiple of the one above.
For a fixed family, Discover guarantees coverage through the requested degree.

The same search can **recover** a relation. It combines modular information
using the Chinese remainder theorem, reconstructs the exponent ratios and
checks the product exactly.

[Check a certificate](exp-eq/discovery.md#checking-a-modular-certificate) ·
[Why change the order?](exp-eq/discovery.md#why-change-the-order) ·
[Algorithm and termination proof](exp-eq/structure.md#deciding-logarithmic-relations)

## What the results mean

- For a number or a difference, the solver finds the
  [minimum exponential space](exp-eq/structure.md). It minimizes the space
  of arguments, not the length of a formula. Dimension zero means algebraic
  over the rationals.
- **Relations** gives a largest algebraically independent subset and
  generators for all polynomial identities over the rationals. Select
  **Check identity** to see a [division certificate](exp-eq/discovery.md#checking-an-identity)
  and whether identities on smaller lists suffice.
- **Express** distinguishes membership in the available field from being
  algebraic over it. Given only $e^2$, the target $e$ has degree two.
  Add $e^3$ and [a quotient suffices](exp-eq/README.md#express).
- **Discover** searches a list or family. **Replay & check** tests a
  match on just the entries it uses. **Generate**
  [samples expressions](exp-eq/discovery.md#generating-expressions-from-seeds)
  and ranks exact identities. It does not search exhaustively.

The field algorithm uses [Schanuel’s bound, Theorem 1.1](references/schanuel.tex).
The Rust implementation is not formally verified. Large calculations can
exhaust time or memory.

[Input, CLI and browser build](exp-eq/README.md) ·
[Relation discovery](exp-eq/discovery.md) ·
[Background on the real exponential field](https://arxiv.org/abs/2603.08365v3)

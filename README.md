# exp-eq

An exact calculator for real constants built from integers, arithmetic,
exponentials, logarithms and roots. It finds polynomial identities and can
also rule out identities of **every degree**. It does not solve equations for
unknowns.

[Download the standalone calculator](https://github.com/offline-ant/exp-eq/raw/refs/heads/main/docs/index.html)
or open `docs/index.html` from a checkout. It runs offline in the browser.
Pick an example, press **Solve**, then open **Proof** for the method and any
certificates. **Stop** cancels the calculation.

| Question | Use | Example |
| --- | --- | --- |
| Is a number algebraic or transcendental? What exponential arguments does it need? | **Analyze** | `e+\sqrt{2}` or two expressions to subtract |
| Which polynomial equations hold among these numbers? | **Relations** | `\ln(2), \ln(3), \ln(6)` |
| Can I find identities without guessing a formula? | **Discover** | `\ln([2..28]+\sqrt{2})`, total degree 1 |

## Try it: 27 logarithms, one relation

Choose **Discover → 27 logarithms**. Write $L_k=\ln(k+\sqrt{2})$ for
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
In general, Discover guarantees coverage only through the requested degree.

The same search can **recover** a relation. It combines modular information
using the Chinese remainder theorem, reconstructs the exponent ratios and
checks the product exactly. Try **Relations → Order 11** to see why no
fixed list of character orders suffices.

[Check a certificate](exp-eq/discovery.md#checking-a-modular-certificate) ·
[Why change the order?](exp-eq/discovery.md#why-change-the-order) ·
[Algorithm and termination proof](exp-eq/structure.md#deciding-logarithmic-relations)

## What the results mean

- **Analyze** finds the [minimum exponential space](exp-eq/structure.md)
  for a number or a difference. It minimizes the space of arguments, not
  the length of a formula. Dimension zero means algebraic over the rationals.
- **Relations** gives a largest algebraically independent subset and
  generators for all polynomial identities over the rationals. Enter an
  equation to see a [division certificate](exp-eq/discovery.md#checking-an-identity)
  and whether identities on smaller lists suffice.
- **Discover** searches a list or family. **Replay** sends the entries in a
  match to Relations for analysis without a degree cap.

The field algorithm uses Schanuel’s bound. A modular certificate proves a
specific independence claim, not the bound itself. The Rust implementation
is not formally verified. Large calculations can exhaust time or memory.

[Input, CLI and browser build](exp-eq/README.md) ·
[Relation discovery](exp-eq/discovery.md) ·
[Schanuel preprint](references/schanuel.tex) ·
[Background on the real exponential field](https://arxiv.org/abs/2603.08365v3)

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
| Can I express a target using only rational arithmetic on these constants? | **Express** | Given `e^2, e^3`, recover `e` |
| Which identities hold through a given degree? | **Discover** | `\ln([2..28]+\sqrt{2})`, total degree 1 |
| What if I have only starting values, not a family? | **Discover → Generate from seeds** | `2, 3, 5`, depth 3, degree 2 |
| Can I check an independence proof without the solver? | **Relations → Create certificate** | `e, e^e, e^{e^e}` |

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
For a fixed family, Discover guarantees coverage through the requested degree.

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
- **Express** distinguishes membership in the available field from being
  algebraic over it. Given only $e^2$, the target $e$ has degree two.
  Add $e^3$ and [a quotient suffices](exp-eq/README.md#express).
- **Discover** searches a list or family. **Replay** sends the entries in a
  match to Relations for analysis without a degree cap. **Generate from seeds**
  [samples expressions](exp-eq/discovery.md#generating-expressions-from-seeds)
  and ranks exact identities. It does not search exhaustively.

For a proof you can take away, select **Relations → Exponential tower**,
then **Create certificate** and **Download certificate**. **Verify file**
checks the claim in the file. The [standalone checker](exp-eq/certificates.md)
does the same without building the solver.

The field algorithm uses Schanuel’s bound. A modular certificate proves a
specific independence claim, not the bound itself. The Rust implementation
is not formally verified. Large calculations can exhaust time or memory.

[Input, CLI and browser build](exp-eq/README.md) ·
[Relation discovery](exp-eq/discovery.md) ·
[Schanuel preprint](references/schanuel.tex) ·
[Background on the real exponential field](https://arxiv.org/abs/2603.08365v3)

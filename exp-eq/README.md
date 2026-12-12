# exp-eq

Compare closed real expressions, find exact differences, or test algebraic
independence over the rationals. This is not a general
first-order solver. Run from this directory:

```sh
cargo run -- 'e^{\ln(2)+\ln(3)} = 6'
cargo run -- '\log_2(8) = 3'
cargo run -- 'e = 271828182845904523536/100000000000000000000'
```

The first two print `Equal`, the last `Different`. `Undefined` means that a
subexpression is outside its domain, even if it would cancel. Syntax errors
are separate. The CLI reports rounds and steps on an interactive terminal.

## Standalone page

Open [index.html](../docs/index.html) directly, or serve it at any path. It
embeds the WebAssembly, runs the solver in a worker and displays formulas
with MathML. Only on `roelof.solar` does it load the site's activity script;
expressions and results stay in the browser.

Rebuild after changing the solver or [page template](page.html):

```sh
rustup target add wasm32-unknown-unknown
./page.sh
```

GitHub Pages can serve the repository's `/docs` directory. For the personal
site, copy `../docs/index.html` to `applet/exp-eq/index.html` in `roelof.solar`.

## Find a signed difference

```sh
cargo run -- --difference 'e^{1+\ln(3)} = e^{1+\ln(2)}'  # e
cargo run -- --difference '\ln(6) = \ln(3)'              # \ln(2)
```

For `A = B`, try `C` in increasing size until `A = B + C` is proved. The
[generator](src/difference.rs) sees neither input. It counts one per digit,
`e`, unary `-`, `\ln`, `\sqrt`, or binary `+ - * / ^`. Grouping is free.
Generator order breaks ties. This minimizes size in that grammar, not TeX
length. The answer can still contain the inputs.

The first candidate is zero, so the original equality check also catches
undefined inputs. Later undefined candidates are skipped. The solver keeps
intervals and proved rules for the two inputs across candidates. It rejects
separated intervals immediately but never accepts a numerical match. It must
settle each smaller candidate first, so a single hard one can stall the search.

Use `Solver::difference` instead of `Solver::new`. After `step()` returns
`Found`, read `answer()`. In WebAssembly use `start_difference()` instead of
`start()`. Status 4 means the UTF-8 result is at `answer()` with byte length
`answer_len()`. Read it before starting a new search.

## Test algebraic independence

```sh
cargo run -- --independence '2^{\log_3 2}, 3^{\log_2 3}, \ln(2), \ln(3)'
cargo run -- --independence '2^{\log_3 2} - 3^{\log_2 3}'
cargo run -- --independence '\ln(12), \ln(18), \ln(72)'
```

The [test](src/independence.rs) uses Schanuel’s bound: for a tuple `z`, the
transcendence degree of `Q(z, exp(z))` is at least the linear rank of `z`
over `Q`. The [Lean statement](../references/Schanuel.lean) covers independent
complex tuples. Apply it to a rational basis chosen from the real tuple.
The file imports the proof from `OAI.NumberTheory.Transcendence.Schanuel.Proof`;
the Rust solver does not run Lean.

The first example has rank four: no nonzero polynomial with rational
coefficients vanishes on the four numbers. Put `a = ln(2)` and `b = ln(3)`.
Unique factorization gives linear independence of `a,b` over `Q`. Their
exponentials are rational, so the bound gives algebraic independence.
The four arguments `a,b,a²/b,b²/a` are then linearly independent: multiply
by `ab` to obtain four distinct monomials. The bound applied again gives
four algebraically independent generators: `a,b` and the two powers.
The second example, their difference, is therefore transcendental. The last
tuple has rank two: `3 ln(72) = 4 ln(12) + ln(18)`.

The solver splits rational log arguments into products and quotients of
pairwise coprime integers by taking gcds. It starts with their logs. At each
exponential it clears a common denominator and compares monomial coefficients
by exact elimination. An argument outside the previous rational span raises
the linear rank by one. Its exponential is the only new generator, so by the
bound it raises the transcendence degree by one. A dependent argument gives
a product of rational powers instead. For a root of an exponential generator,
the solver uses the root as generator and rewrites earlier values in it.

Finally, the inputs are rational functions of independent generators. In
characteristic zero their formal Jacobian rank equals their transcendence
degree. Full row rank means algebraic independence; for a single expression
this means transcendence. A lower rank proves dependence.

`independence(input)` takes one expression or a comma-separated list. It
returns `Independence::Rank`, `Undefined` or `NotProved` in one call. Syntax
errors are separate. Logs must have positive rational arguments expressed
using integer arithmetic and division. This includes the implicit logs in
powers other than `e^{x}`. Roots of rational bases and large substitution
powers can give `NotProved`, not evidence of dependence. As for equality,
polynomial expansion can exhaust resources. The page runs the call in a
worker that you can stop.

In WebAssembly write the input as below and call `independence()` instead of
`start()`. The absolute return value is the UTF-8 byte length at `text()`;
a negative value indicates a syntax error. A report contains a verdict, a
newline and an explanation.

## Input

Omit math delimiters. The [parser](src/tex.rs) accepts
a subset of TeX, not macros or variables:

- Integers, `e`, `+ - * /`, `\cdot`, `\times`, `\frac{a}{b}`, parentheses
  and braces. Juxtaposition before a group, command or `e` multiplies.
- `\exp(x)`, `e^{x}`, `\ln(x)`, `\log(x)` (natural), `\log_{b}(x)`.
  Log arguments and bases must be positive; bases cannot equal one.
- `a^{b}` means `\exp(b \ln(a))` and `\sqrt{a}` means `a^{1/2}`.
  Both require **strictly positive** `a`, even for integer exponents.

Use braces for compound exponents and parentheses for function arguments.
For example, `\ln e^2` means `\ln(e^2)`, not `\ln(e)^2`.

## Driving the search

`Solver::new` parses the equation. Call `step()` until it returns a status
other than `Searching`. Stop calling it to pause. No clock, threads, files,
randomness or solver service are needed. `round()` reports the current bound
on the sum of absolute relation coefficients. Each round tries finitely many
vectors. A step refines the enclosures or tries one vector. Neither the work per
step nor the total number of rounds has a practical bound. Report counts, not
percent complete. Use a worker if the caller must remain responsive.

```sh
cargo test
rustup target add wasm32-unknown-unknown
cargo build --release --lib --target wasm32-unknown-unknown
node tests/wasm.mjs
```

The [WebAssembly smoke test](tests/wasm.mjs) shows the whole host interface.
Each instance holds one solver. Write UTF-8 bytes at `input(length)`, then
call `start()`. A nonzero return is the error length at `text()`. After a
successful start, `step()` returns 0 searching, 1 equal, 2 different or 3
undefined. The module needs no imports. Re-read `memory.buffer` after calls
that may grow memory.

## Why equality and difference verdicts are sound

[Intervals](src/interval.rs) use integer endpoints with a common binary scale.
Each round increases precision. For positive arguments, repeated squaring
bounds the exponential between `(1+x/n)^n` and `(1-x/n)^(-n)` for `n > x`.
Negative arguments use reciprocals. Logarithms use range reduction and a
series with a tail bound. Separation proves inequality. Overlap proves nothing.

For equality, [the search](src/lib.rs) represents each function call by a
pair `(x_i, y_i)` with `exp(x_i) = y_i`. One coordinate is the input, a
rational function of earlier outputs. The other is a new variable. The search
tries integer relations with `d > 0`:

```text
d x_i = sum(k_j x_j)   iff   y_i^d = product(y_j^k_j),  j < i.
```

It must **prove** the equation on the input side before using the output
side as a substitution. For a log this determines the new variable; for an
exp it determines a positive integer power of it. [Polynomial reduction](src/algebra.rs)
substitutes in reverse order and clears known nonzero denominators.

Sometimes a rule admits more roots than the intended one. For `s = sqrt(4)`,
`s^2 = 4` alone does not reduce `s - 2` to zero. The search also tries integer
polynomials `H` that intervals prove nonzero. Here `H = s + 2` works because
`H (s - 2)` reduces to zero. A zero test also settles a pending domain check,
such as a denominator whose interval keeps containing zero.

## Why expect the equality search to terminate?

The termination argument uses the bound in the [preprint](../references/schanuel.tex).
Equality and difference verdicts do not depend on it.

Induct over the function calls. If `x_i` is rationally dependent on earlier
`x` coordinates, the integer search eventually tries such a relation. Its
input side involves only earlier outputs, so by induction it can be proved.
Otherwise the output is transcendental over the earlier field: the rational
rank has risen by one, and so must the transcendence degree. Indeed, dependent
steps are algebraic, each other step adds at most one, and Schanuel gives the
matching lower bound on every prefix.

To see why the zero tests suffice, take a finite family of polynomials that
vanish at the actual outputs. At a transcendental step all their coefficients
in the newest variable vanish. At an algebraic step the known rule gives a
square-free polynomial `F(T) = T^d - a` over the earlier field (for `d > 1`,
`a > 0`). The minimal polynomial `M` of the output divides every member of
the family. Multiplying by `F/M` makes them all divisible by `F`, and `F/M`
is nonzero at that output. Clear coefficient denominators. After reduction,
all remaining coefficients vanish at the earlier outputs. Apply the same
argument to that finite family of coefficients. The product of these factors
is one suitable `H`; the solver need not compute `M` or factor anything.

Every fixed integer vector is retried at arbitrarily high precision. The
cofactor encoding repeats every polynomial (insert cancelling terms), so
it eventually meets the needed vector after the earlier rules are known.
Nonzero quantities eventually separate from zero. This is an argument about
unbounded search, not a guarantee of time or memory on a finite machine.
Expanding polynomials, enumerating relations and representing large integers
can all exhaust resources, particularly in wasm32.

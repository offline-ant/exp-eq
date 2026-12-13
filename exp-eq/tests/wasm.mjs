import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const bytes = readFileSync('target/wasm32-unknown-unknown/release/exp_eq.wasm');
const { instance: { exports: wasm } } = await WebAssembly.instantiate(bytes);

function solve(mode, input) {
    const text = new TextEncoder().encode(input);
    const ptr = wasm.input(text.length);
    new Uint8Array(wasm.memory.buffer, ptr, text.length).set(text);
    const length = wasm[mode]();
    const output = new Uint8Array(wasm.memory.buffer, wasm.text(), Math.abs(length));
    const report = new TextDecoder().decode(output);
    if (length < 0) throw new Error(report);
    return report;
}

assert.equal(solve('difference', 'e+1'), solve('difference', 'e+1=0'));
assert.throws(() => solve('equality', 'e+1'), /expected =/);
assert.equal(solve('difference', '2^{32} = 641*67004170'),
    'Dimension: 0\nDegree: 1\nDifference: -38654705674');
assert.equal(solve('difference', String.raw`e+\sqrt{2}=0`), `Dimension: 1
x1 = 1; y1 = exp(x1)
Degree: 2
Difference: real root z
P(z) = z^2-2*y1*z+y1^2-2
Derivative signs (orders 1..2): + +`);
assert.equal(solve('equality', String.raw`\ln(\sqrt{4}) = \ln(2)`), 'Equal');
assert.equal(solve('equality', 'e = 271828182845904523536/100000000000000000000'), 'Not equal');
for (const [tuple, verdict, rank] of [
    [String.raw`2^{\log_3 2}, 3^{\log_2 3}, \ln(2), \ln(3)`, 'Algebraically independent', '4 of 4'],
    [String.raw`\ln(\ln(2)), \ln(2), \sqrt{\ln(2)}`, 'Algebraically dependent', '2 of 3'],
    [String.raw`\sqrt{2}`, 'Algebraic', '0 of 1'],
    [String.raw`\ln(e+1)`, 'Transcendental', '1 of 1'],
]) {
    const lines = solve('independence', tuple).split('\n');
    assert.equal(lines[0], verdict);
    assert.equal(lines[1], `Transcendence degree: ${rank}`);
}
for (const mode of ['equality', 'difference', 'independence']) {
    const suffix = mode === 'independence' ? '' : ' = 0';
    assert.equal(solve(mode, String.raw`0/(\sqrt{4}-2)` + suffix), 'Undefined');
    assert.throws(() => solve(mode, 'x' + suffix), /expected a constant/);
}

const cycle = String.raw`\log_{16}4,\log_4{33},\log_{33}{16}`;
assert.match(solve('independence', cycle), /Transcendence basis: x2\nMinimum degree 1: 2\*x1-1 = 0/);
assert.match(solve('relations', cycle), /g2: x2\*x3-2 = 0\nOutside the subtuple ideal: none$/);
assert.match(solve('reduce', cycle + ';x1*x2*x3=1'), /Normal form: 0\nSubtuple ideal: member[\s\S]*q2: 1\/2$/);
assert.match(solve('reduce', 'e^2,e^3,e^5;x1*x2=x3'), /first power in the ideal: 3/);
assert.match(solve('reduce', 'e,-3e/2,1/3;x1^2/2+x2+x3'), /Normal form: \(3\*x1\^2-9\*x1\+2\)\/6/);
assert.match(solve('discover', String.raw`\ln([1..20]+\sqrt{5});1`), /Matches: 3 /);
assert.match(solve('discover', 'e^2,e^3,e^5;2'), /Additional relations\nx1, x2, x3: x1\*x2-x3 = 0/);
assert.throws(() => solve('reduce', '1/0;x2'), /outside the tuple/);
assert.throws(() => solve('discover', 'e;bad'), /degree/);
assert.equal(solve('relations', '1/0'), 'Undefined');

assert.match(solve('express', 'e^2,e^3;e'), /Degree: 1\nz = x2\/\(x1\)$/);
assert.match(solve('express', 'e^2;-e'), /P\(z\) = z\^2-x1\nDerivative signs .*: - \+$/);
assert.match(solve('express', ';e'), /^Transcendental over Q\n/);
assert.equal(solve('express', 'e;1/0'), 'Undefined');
assert.throws(() => solve('express', 'e'), /expected available; target/);
assert.throws(() => solve('express', 'e;1,2'), /expected one target/);

const generated = solve('generate', '2,3,5;+,*,/,ln,exp,sqrt;3;2');
assert.match(generated, /through depth 3;[\s\S]*total degree <= 2/);
const [, tuple, identity] = generated.match(/Tuple: (.+)\nPolynomial: (.+)\nProof: .*exact substitution gives 0/);
assert.match(solve('reduce', `${tuple};${identity}`), /^Identity holds/);
assert.throws(() => solve('generate', '2;ln;1'), /expected seeds; operations; depth; degree/);
assert.throws(() => solve('generate', '2;ln;-1;1'), /nonnegative depth/);
assert.throws(() => solve('generate', '2;ln;1;bad'), /nonnegative degree/);
assert.throws(() => solve('generate', '2;sin;1;1'), /operations/);

const tower = 'e, e^e, e^{e^e}';
const certificate = solve('certify', tower);
assert.match(certificate, /Schanuel on \(1, t1, t2\): trdeg_Q Q\(t1, t2, t3\) >= 3/);
assert.equal(solve('verify', certificate), `Verified assuming Schanuel: algebraically independent over Q: ${tower}`);
assert.throws(() => solve('verify', certificate.replace('> rewrite 1 1', '> rewrite 1 2')), /false rewrite identity/);
assert.throws(() => solve('verify', certificate.replace('assuming Schanuel', 'unconditionally')), /does not match/);
assert.throws(() => solve('verify', ''), /missing tuple/);
assert.throws(() => solve('certify', String.raw`e+\sqrt{2}`), /unsupported/);
assert.throws(() => solve('certify', 'e,e^2'), /dependent tuple/);
assert.throws(() => solve('certify', '1/0'), /undefined/);

const higherOrder = solve('relations', String.raw`\ln(2^{210})`);
assert.match(higherOrder, /Modular rank 1 over F_11 .*largest prime 23/);
assert.match(higherOrder, /Rows p: 23\n/);
assert.match(solve('relations', String.raw`\ln(64),\ln(243),\ln(131072/1594323)`),
    /Minimum degree 1: 30\*x3\+78\*x2-85\*x1 = 0/);

// Independently reconstruct the modular minor from the reported prime/root
// pairs and the displayed family, without any field operations from Rust.
const [family, proof] = solve('discover', String.raw`\ln([2..28]+\sqrt{2});1`).split('\n\nProof\n');
assert.match(family, /Transcendence degree: 26 of 27/);
assert.match(family, /Matches: 1 .*\nMinimal dependent sets\n.*: -x27\+x10\+x9\+x4-x3-2\*x2\+x1 = 0$/);
assert.match(proof, /^Modular rank 26 over F_3 .*largest prime 439\nInconclusive for primes p ≤ 439 so far: order 2 reached rank 25\.\n/);
assert.match(proof, /least positive primitive root g modulo p/);
const columns = [...proof.matchAll(/^x(\d+) = ln\(t\+(\d+)\)$/gm)].map(([, i, k], j) => {
    assert.equal(+i, j + 1);
    assert.equal(+k, j + 2);
    return +k;
});
assert.equal(columns.length, 26);
const matrix = [...proof.matchAll(/\((\d+),(\d+)\)/g)].map(([, prime, root]) => {
    const p = +prime, r = +root;
    assert.equal(p % 3, 1);
    for (let d = 2; d * d <= p; ++d) assert.notEqual(p % d, 0);
    assert.equal(r * r % p, 2);
    // Check the generator convention independently by measuring orders.
    let g = 2;
    for (; g < p; ++g) {
        let y = g, order = 1;
        while (y !== 1) { y = y * g % p; ++order; }
        if (order === p - 1) break;
    }
    assert(g < p);
    let w = 1;
    for (let j = 0; j < (p - 1) / 3; ++j) w = w * g % p;
    assert.notEqual(w, 1);
    assert.equal(w ** 3 % p, 1);
    return columns.map(k => {
        let a = 1;
        for (let j = 0; j < (p - 1) / 3; ++j) a = a * (r + k) % p;
        const c = [1, w, w * w % p].indexOf(a);
        assert(c >= 0);
        return c;
    });
});
assert.equal(matrix.length, columns.length);
for (let i = 0; i < columns.length; ++i) {
    const j = matrix.findIndex((row, j) => j >= i && row[i]);
    assert(j >= i, `missing pivot ${i}`);
    [matrix[i], matrix[j]] = [matrix[j], matrix[i]];
    for (let k = i + 1; k < matrix.length; ++k) {
        matrix[k] = matrix[k].map((x, l) => (matrix[i][i] * x - matrix[k][i] * matrix[i][l] + 6) % 3);
    }
}

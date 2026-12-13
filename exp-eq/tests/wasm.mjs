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
const functions = String.raw`\log_{a*b} c,\log_{b*c} a,\log_{c*a} b`;
const law = solve('laws', functions).split('\n').find(line => line.startsWith('g1: ')).slice(4);
assert.match(solve('laws', `${functions};${law}`), /^Identity holds\n/);
assert.match(solve('laws', `${functions};x1*x2*x3=1`), /^Not an identity\n/);
assert.throws(() => solve('reduce', '1/0;x2'), /outside the tuple/);
assert.throws(() => solve('discover', 'e;bad'), /degree/);
assert.throws(() => solve('laws', String.raw`\ln(a+b)`), /expected a product/);
assert.equal(solve('relations', '1/0'), 'Undefined');

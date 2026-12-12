import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const bytes = readFileSync('target/wasm32-unknown-unknown/release/exp_eq.wasm');
const { instance: { exports: wasm } } = await WebAssembly.instantiate(bytes);

function write(equation) {
    const text = new TextEncoder().encode(equation);
    const ptr = wasm.input(text.length);
    new Uint8Array(wasm.memory.buffer, ptr, text.length).set(text);
}

function start(equation, begin = wasm.start) {
    write(equation);
    const len = begin();
    if (len) {
        const message = new Uint8Array(wasm.memory.buffer, wasm.text(), len);
        throw new Error(new TextDecoder().decode(message));
    }
}

assert.throws(() => start('x = 0'), /expected a constant/);
for (const [equation, expected] of [
    [String.raw`\log_2(8) = 3`, 1],
    ['e = 3', 2],
    [String.raw`\ln(0) = 1`, 3],
]) {
    start(equation);
    assert.equal(wasm.round(), 0);
    let status = 0;
    for (let i = 0; i < 1000 && !status; i++) status = wasm.step();
    assert.equal(status, expected);
    if (expected === 1) assert.ok(wasm.round() > 1);
}

start(String.raw`\ln(6) = \ln(3)`, wasm.start_difference);
let status = 0;
for (let i = 0; i < 1000 && !status; i++) status = wasm.step();
assert.equal(status, 4);
const answer = new Uint8Array(wasm.memory.buffer, wasm.answer(), wasm.answer_len());
assert.equal(new TextDecoder().decode(answer), String.raw`\ln(2)`);

for (const [tuple, expected] of [
    [String.raw`2^{\log_3 2}, 3^{\log_2 3}, \ln(2), \ln(3)`, /^Algebraically independent\n.*Jacobian rank 4 of 4/],
    [String.raw`\ln(2), \ln(4)`, /^Algebraically dependent\n/],
    [String.raw`\sqrt{2}`, /^Not proved\n/],
    ['1/0', /^Undefined\n/],
]) {
    write(tuple);
    const len = wasm.independence();
    assert.ok(len > 0);
    assert.match(new TextDecoder().decode(new Uint8Array(wasm.memory.buffer, wasm.text(), len)), expected);
}
write('e,');
assert.ok(wasm.independence() < 0);

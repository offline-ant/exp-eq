#!/bin/sh
set -eu
cd "$(dirname "$0")"
cargo build --locked --release --lib --target wasm32-unknown-unknown
mkdir -p ../docs
{
    sed '/^WASM$/,$d' page.html
    base64 -w 0 target/wasm32-unknown-unknown/release/exp_eq.wasm
    sed '1,/^WASM$/d' page.html
} > ../docs/index.html

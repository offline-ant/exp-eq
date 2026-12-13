//! Exact comparison and algebraic structure of closed real expressions.
mod algebra;
mod interval;
mod structure;
mod tex;
mod verifier;
#[cfg(target_arch = "wasm32")]
mod wasm;

pub use structure::{
    Independence, certify, difference, discover, equality, express, generate, independence, reduce,
    relations,
};
pub use verifier::verify;

//! Exact comparison and algebraic structure of closed real expressions.
mod algebra;
mod interval;
mod structure;
mod tex;
#[cfg(target_arch = "wasm32")]
mod wasm;

pub use structure::{
    Independence, difference, discover, equality, independence, reduce, relations,
};

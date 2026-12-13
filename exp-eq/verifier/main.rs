#[path = "../src/algebra.rs"]
mod algebra;
#[path = "../src/interval.rs"]
mod interval;
#[path = "../src/tex.rs"]
pub mod tex;
#[path = "../src/verifier.rs"]
mod verifier;

fn main() -> Result<(), String> {
    let [path]: [String; 1] = std::env::args()
        .skip(1)
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "usage: exp-eq-verify FILE")?;
    let text = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    println!("{}", verifier::verify(&text)?);
    Ok(())
}

//! Bounded search for minimal dependent sets in a family of constants.
use super::{F, Field, Z, ideal, labels, normalize, report::polynomial, tex};
use std::{collections::BTreeSet, fmt::Write};

const LIMIT: usize = 64;
const RANGE: &str = "expected [lo..hi] with unsigned decimal integers";

fn endpoint(s: &str) -> Result<Z, String> {
    if !s.bytes().all(|b| b.is_ascii_digit()) {
        return Err(RANGE.into());
    }
    s.parse().map_err(|_| RANGE.into())
}

pub(super) fn expand(input: &str) -> Result<Vec<String>, String> {
    let input = input.replace(['\r', '\n'], " ");
    // Preserve TeX thin spaces in the spelling used for replay.
    let commas = input
        .match_indices(',')
        .filter_map(|(i, _)| (!input[..i].ends_with('\\')).then_some(i));
    let too_many = || format!("family exceeds {LIMIT} inputs before removing duplicates");
    let mut out = vec![];
    let mut start = 0;
    for end in commas.chain([input.len()]) {
        let mut tail = input[start..end].trim();
        start = end + 1;
        if out.len() == LIMIT {
            return Err(too_many());
        }
        let mut forms = vec![String::new()];
        while let Some((literal, rest)) = tail.split_once('[') {
            let (range, suffix) = rest.split_once(']').ok_or(RANGE)?;
            let (lo, hi) = range.split_once("..").ok_or(RANGE)?;
            let (lo, hi) = (endpoint(lo)?, endpoint(hi)?);
            if lo > hi {
                return Err("range start exceeds range end".into());
            }
            let width = usize::try_from(hi - &lo + 1u32).map_err(|_| too_many())?;
            if width > (LIMIT - out.len()) / forms.len() {
                return Err(too_many());
            }
            let mut next = vec![];
            for prefix in forms {
                for i in 0..width {
                    next.push(format!("{prefix}{literal}{}", &lo + i));
                }
            }
            forms = next;
            tail = suffix;
        }
        for mut form in forms {
            form.push_str(tail);
            out.push(form);
        }
    }
    Ok(out)
}

/// Expand ranges left to right, retaining the first spelling of each value.
/// Recover circuit equations and complete the ideal through the degree cap.
pub fn discover(input: &str, degree: usize) -> Result<String, String> {
    let inputs = expand(input)?;
    let count = inputs.len();
    let (program, targets) = tex::tuple(&inputs.join(" , "))?;
    let Some((field, values)) = Field::build(&program) else {
        return Ok("Undefined".into());
    };
    let mut tuple: Vec<F> = vec![];
    let mut sources = vec![];
    let logs = super::modular::logs(&program, &values, &targets);
    let mut kept = vec![];
    for ((source, target), log) in inputs.into_iter().zip(targets).zip(logs) {
        let x = normalize(target.substitute(&values));
        let minus_x = x.neg();
        if !tuple.iter().any(|y| field.zero(&y.add(&minus_x))) {
            tuple.push(x);
            sources.push(source);
            kept.push(log);
        }
    }
    let n = tuple.len();
    let names = labels(n);
    let basis = field.independent_indices(&tuple);
    let rank = basis.len();
    let mut out = format!("Distinct inputs: {n} of {count}\nTranscendence degree: {rank} of {n}");
    for (name, source) in names.iter().zip(sources) {
        write!(out, "\n{name} = {source}").unwrap();
    }
    let mut matches = if rank == n {
        vec![]
    } else {
        field.circuits(&tuple, degree)
    };
    let circuits = matches.len();
    // Circuit equations can miss even linear relations between algebraic
    // constants. Search the standard monomials of the known ideal. Graded
    // division never increases degree, so no kernel means coverage through
    // the cap. A height-one prime already has a single circuit generator.
    if n - rank > 1 && degree > 0 {
        loop {
            let excluded = ideal::excluded(&matches);
            let Some(mut p) = field.relation(&tuple, Some(degree), None, &excluded) else {
                break;
            };
            field.verify_witness(&tuple, &mut p);
            matches.push(p);
        }
    }
    let count = matches.len();
    write!(out, "\nMatches: {count} (total degree <= {degree})").unwrap();
    if count == 0 {
        out.push_str(if rank == n {
            "\nThe inputs are algebraically independent."
        } else {
            "\nDependent, but no relation within this degree bound."
        });
    }
    for (i, p) in matches.into_iter().enumerate() {
        if i == 0 && circuits != 0 {
            out.push_str("\nMinimal dependent sets");
        }
        if i == circuits {
            out.push_str("\nAdditional relations");
        }
        let support: BTreeSet<_> = p.0.keys().flatten().collect();
        let vars: Vec<_> = support.into_iter().map(|&i| names[i].as_str()).collect();
        write!(out, "\n{}: {} = 0", vars.join(", "), polynomial(&p, &names)).unwrap();
    }
    field.append_proof(&mut out, &kept, &basis);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::structure::query;

    #[test]
    fn log_grid_finds_all_three_rectangles() {
        let out = discover(r"\log_{[2..3]}([13..15])", 2).unwrap();
        let mut lines = out.lines();
        assert_eq!(lines.next(), Some("Distinct inputs: 6 of 6"));
        assert_eq!(lines.next(), Some("Transcendence degree: 4 of 6"));
        for (i, input) in lines.by_ref().take(6).enumerate() {
            assert_eq!(
                input,
                format!(r"x{} = \log_{{{}}}({})", i + 1, 2 + i / 3, 13 + i % 3)
            );
        }
        assert_eq!(lines.next(), Some("Matches: 3 (total degree <= 2)"));
        assert_eq!(lines.next(), Some("Minimal dependent sets"));
        for (support, expected) in [
            ("x1, x2, x4, x5", "x1*x5-x2*x4"),
            ("x1, x3, x4, x6", "x1*x6-x3*x4"),
            ("x2, x3, x5, x6", "x2*x6-x3*x5"),
        ] {
            let (vars, equation) = lines.next().unwrap().split_once(": ").unwrap();
            assert_eq!(vars, support);
            assert_eq!(
                query::parse(equation, 6).unwrap().num.0,
                query::parse(expected, 6).unwrap().num.0
            );
        }
        assert_eq!(lines.next(), None);
    }

    #[test]
    fn keep_first_spelling_of_each_field_value_on_one_line() {
        let out = discover("\\sqrt{4},2, e\\,\\ln(2), e\\ln(4)/2, e^\n{[1..2]}", 2).unwrap();
        assert!(out.starts_with(
            r"Distinct inputs: 4 of 6
Transcendence degree: 2 of 4
x1 = \sqrt{4}
x2 = e\,\ln(2)
x3 = e^ {1}
x4 = e^ {2}
Matches: 2 "
        ));
        assert!(out.contains("\nx1: x1-2 = 0\nx3, x4: "));
    }

    #[test]
    fn degree_cap_applies_to_the_whole_ideal() {
        let t = "e^2,e^3,e^5";
        let out = discover(t, 1).unwrap();
        assert!(out.contains("Transcendence degree: 1 of 3"));
        assert!(out.ends_with("Dependent, but no relation within this degree bound."));
        let out = discover(t, 2).unwrap();
        assert!(out.ends_with("Additional relations\nx1, x2, x3: x1*x2-x3 = 0"));
        let out = discover(r"\sqrt{2},\sqrt{8}", 1).unwrap();
        assert!(out.ends_with("Additional relations\nx1, x2: -x2+2*x1 = 0"));
    }

    #[test]
    fn check_every_domain_and_reject_malformed_input() {
        for input in [r"0,0/([1..3]-2)", r"\log_{[1..3]}(2)", r"0\ln([0..1])"] {
            assert_eq!(discover(input, 0).unwrap(), "Undefined");
        }
        for input in [
            "",
            "e,",
            "e,,e",
            "(e,e)",
            r"e\ ,e",
            "[2..1]",
            "[+1..3]",
            "[-1..3]",
            "[1..]",
            "[..1]",
            "[1_0..12]",
            "[1..2",
            "1]",
            "[1...3]",
        ] {
            assert!(discover(input, 1).is_err(), "{input}");
        }
    }

    #[test]
    fn limit_counts_the_cartesian_product_before_deduplication() {
        assert_eq!(expand("[0..7]*[1..8]").unwrap().len(), LIMIT);
        for input in [
            "0*[0..7]*[1..8],0",
            "e,[0..7]*[1..8]",
            "[0..9999999999999999999999999]",
        ] {
            assert!(discover(input, 1).unwrap_err().contains("64"));
        }
        assert_eq!(
            expand("[18446744073709551615..18446744073709551616]").unwrap(),
            ["18446744073709551615", "18446744073709551616"]
        );
    }
}

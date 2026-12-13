use exp_eq::{generate, reduce, relations};

const OPS: &str = "+,*,/,ln,exp,sqrt";

#[test]
fn mixed_search_ranks_and_replays_non_inherited_identities() {
    let report = generate("2,3,5", OPS, 3, 2).unwrap();
    let (summary, findings) = report.split_once("\n\n").unwrap();
    assert!(summary.contains("Not exhaustive."));
    assert!(summary.contains("Subtuple tests:"));
    assert!(findings.starts_with(
        r"Tuple: \ln(2), \ln(3), \ln(2*3)
Polynomial: -x3+x2+x1 = 0
Proof: x1 = ln(2); x2 = ln(3); x3 = ln(3)+ln(2); exact substitution gives 0"
    ));
    assert!(findings.contains(r"Tuple: \exp(2), \exp(3), \exp(5)"));
    assert!(findings.contains(r"Tuple: \sqrt{2}, \sqrt{3}, \sqrt{2*3}"));
    for result in findings.split("\n\n") {
        let mut lines = result.lines();
        let tuple = lines.next().unwrap().strip_prefix("Tuple: ").unwrap();
        let p = lines.next().unwrap().strip_prefix("Polynomial: ").unwrap();
        assert!(lines.next().unwrap().starts_with("Proof: "));
        let remainder = lines
            .next()
            .unwrap()
            .strip_prefix("Subtuple remainder: ")
            .unwrap();
        assert_ne!(remainder, "0");
        let check = reduce(tuple, p).unwrap();
        assert!(check.starts_with("Identity holds"), "{check}");
        assert!(!check.contains("Subtuple ideal: member"), "{check}");
        assert!(relations(tuple).unwrap().contains("g1: "));
    }
}

#[test]
fn degree_and_depth_bound_different_searches() {
    for (ops, depth, degree) in [("*,ln", 1, 1), ("ln", 3, 2), ("exp", 1, 2), (OPS, 3, 0)] {
        assert!(
            generate("2,3", ops, depth, degree)
                .unwrap()
                .contains("Matches: 0")
        );
    }
    let linear = generate("2,3", " *, ln, ln ", 2, 1).unwrap();
    assert!(linear.contains(r"Tuple: \ln(2), \ln(3), \ln(2*3)"));
    assert!(
        generate("2,3", "exp", 1, 3)
            .unwrap()
            .contains("Polynomial: x1^3-x2^2 = 0")
    );
}

#[test]
fn exact_deduplication_preserves_the_first_tex_spelling() {
    let report = generate(
        r"\ln(2), \ln(4)/2, \sqrt{2}, \sqrt{8}/2, [2..3], 6/2",
        "*",
        0,
        2,
    )
    .unwrap();
    assert!(report.starts_with("Distinct seeds: 4 of 7\nGenerated: 0 "));
    let report = generate(r"e\,e, e^2, e^3, e^5", "+", 0, 2).unwrap();
    assert!(report.contains(r"Tuple: e\,e, e^3, e^5"));
    // exp(ln(2)) equals a seed; a new spelling is not a new value.
    assert!(
        generate("2", "ln,exp", 2, 2)
            .unwrap()
            .contains("Generated: 2 ")
    );
}

#[test]
fn discard_definitions_and_full_support_consequences() {
    assert!(generate("e", "*", 1, 2).unwrap().contains("Matches: 0"));
    let report = generate(r"\sqrt{2}+\sqrt{3}, \sqrt{2}, \sqrt{3}", "+", 0, 1).unwrap();
    assert!(report.contains("Subtuple tests: 1 of 1"));
    assert!(report.contains("Matches: 0"));
}

#[test]
fn distinguish_invalid_seeds_from_skipped_generated_domains() {
    for input in ["1/0,2", r"\ln(0)", r"\sqrt{-1}"] {
        assert_eq!(generate(input, OPS, 3, 2).unwrap(), "Undefined");
    }
    let report = generate("0,-1,2,3", "ln,/,sqrt", 2, 1).unwrap();
    assert!(report.contains(r"Tuple: \ln(2), \ln(3), \ln(2/3)"));
    assert!(!report.contains("/0"));
}

#[test]
fn reject_malformed_or_oversized_requests_and_bound_deep_growth() {
    for (seeds, ops, depth, degree) in [
        ("", OPS, 1, 1),
        ("2,", OPS, 1, 1),
        ("2", "", 1, 1),
        ("2", "ln,,*", 1, 1),
        ("2", "-", 1, 1),
        ("2", OPS, 5, 1),
        ("2", OPS, 1, 4),
        ("[1..13]", OPS, 1, 1),
        (r"\sqrt{\sqrt{2}}", OPS, 2, 2),
        (r"\exp(999999999999999999)", OPS, 1, 1),
    ] {
        assert!(generate(seeds, ops, depth, degree).is_err());
    }
    let report = generate("2,999999999999999999", "sqrt,exp", 4, 2).unwrap();
    assert!(report.contains("Generated: 3 "));
    assert!(report.contains("invalid or unsupported attempts"));
}

#[test]
fn rational_square_roots_do_not_depend_on_the_log_basis() {
    let report = generate("4,2,8", "sqrt", 1, 1).unwrap();
    assert_eq!(report, generate("2,4,8", "sqrt", 1, 1).unwrap());
    assert!(report.contains(
        r"Tuple: \sqrt{2}, \sqrt{8}
Polynomial: -x2+2*x1 = 0"
    ));
    let seeds = generate(r"\ln(4),\sqrt{2},\sqrt{8}/2", "sqrt", 0, 1).unwrap();
    assert!(seeds.starts_with("Distinct seeds: 2 of 3"));

    // Replay in the harder order: log(1/2) is a third of log(1/8),
    // but no degree-six extension is needed to take its square root.
    let report = generate("1/8,1/2", "sqrt", 1, 1).unwrap();
    let tuple = r"\sqrt{1/8}, \sqrt{1/2}";
    assert!(report.contains(&format!("Tuple: {tuple}\nPolynomial: -x2+2*x1 = 0")));
    assert!(
        reduce(tuple, "-x2+2*x1")
            .unwrap()
            .starts_with("Identity holds")
    );
    assert!(
        relations(tuple)
            .unwrap()
            .contains("Outside the subtuple ideal: g1")
    );
}

use exp_eq::express;

#[test]
fn a_dependent_generator_can_lower_the_degree() {
    assert_eq!(
        express("e^2", "e").unwrap(),
        "Algebraic over Q(x1) but not in it\nTranscendence degree: 1 -> 1 with z\nDegree: 2\nP(z) = z^2-x1\nDerivative signs (orders 1..2): + +"
    );
    assert_eq!(
        express("e^2,e^3", "e").unwrap(),
        "In Q(x1, x2)\nTranscendence degree: 1 -> 1 with z\nDegree: 1\nz = x2/(x1)"
    );
    let report = express("0, e^2, e^2, 3, e^3", "e").unwrap();
    assert!(report.starts_with("In Q(x1, x2, x3, x4, x5)\n"));
    assert!(report.ends_with("z = x5/(x2)"));
    let report = express("e^2, e^4", "-e").unwrap();
    assert!(report.ends_with("P(z) = z^2-x1\nDerivative signs (orders 1..2): - +"));
}

#[test]
fn a_short_quotient_bypasses_high_extension_degrees() {
    let report = express("e^50, e^51", "e").unwrap();
    assert!(report.ends_with("Degree: 1\nz = x2/(x1)"));
    // Neither x1*z nor (x2-x3)*z gives a usable denominator.
    let report = express("0, e^2, e^2", "e").unwrap();
    assert!(report.contains("Degree: 2\nP(z) = z^2-x2"));
}

#[test]
fn rational_functions_and_algebraic_coefficients() {
    for (available, target, value) in [
        (r"\ln(2), \ln(3)", r"\ln(6)", "x2+x1"),
        (r"e, \ln(2)", r"1/(e-\ln(2))", "1/(-x2+x1)"),
        (r"e, \ln(2)", r"e\,\ln(2)", "x1*x2"),
        (r"\sqrt{2}, \sqrt{3}", r"\sqrt{6}", "x1*x2"),
    ] {
        let report = express(available, target).unwrap();
        assert!(
            report.ends_with(&format!("Degree: 1\nz = {value}")),
            "{report}"
        );
    }
    let report = express(r"\sqrt{2}", r"\sqrt{2}+\sqrt{3}").unwrap();
    assert!(report.contains("Degree: 2\nP(z) = z^2-2*x1*z-1"));
    // The leading coefficient need not be positive at the available tuple.
    let report = express("-e^2", "e^{-1}").unwrap();
    assert!(report.ends_with("P(z) = x1*z^2+1\nDerivative signs (orders 1..2): - -"));
}

#[test]
fn rank_increase_rules_out_any_polynomial_over_the_tuple() {
    for (available, target) in [(r"\ln(2), \ln(3)", r"2^{\ln(3)}"), (r"e, \ln(2)", "e^e")] {
        assert_eq!(
            express(available, target).unwrap(),
            "Transcendental over Q(x1, x2)\nTranscendence degree: 2 -> 3 with z"
        );
    }
    assert_eq!(
        express("e^2, e^4", "e^e").unwrap(),
        "Transcendental over Q(x1, x2)\nTranscendence degree: 1 -> 2 with z"
    );
}

#[test]
fn empty_tuple_means_the_rationals() {
    assert_eq!(
        express(" ", "-6/4").unwrap(),
        "In Q\nTranscendence degree: 0 -> 0 with z\nDegree: 1\nz = -3/2"
    );
    let report = express("", r"\sqrt{2}-\sqrt{3}").unwrap();
    assert!(
        report.ends_with("Degree: 4\nP(z) = z^4-10*z^2+1\nDerivative signs (orders 1..4): + - - +")
    );
    assert!(
        express("", "e")
            .unwrap()
            .starts_with("Transcendental over Q\n")
    );
}

#[test]
fn validate_both_inputs_before_evaluation() {
    for (available, target) in [("0/0,e", "1"), ("e", r"0\ln(-2)"), ("", "1/(e^2-e*e)")] {
        assert_eq!(express(available, target).unwrap(), "Undefined");
    }
    for (available, target) in [
        ("", ""),
        ("e,", "1"),
        ("e\\", "1"),
        ("e=e", "1"),
        ("1/0", "e,e"),
        ("e", "e=e"),
        ("", "1,2"),
    ] {
        assert!(express(available, target).is_err(), "{available}; {target}");
    }
}

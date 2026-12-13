use exp_eq::{certify, verify};

fn round_trip(tuple: &str) -> String {
    let proof = certify(tuple).unwrap_or_else(|e| panic!("{tuple}: {e}"));
    let answer = verify(&proof).unwrap();
    assert_eq!(
        answer,
        format!("Verified: algebraically independent over Q: {tuple}")
    );
    assert!(proof.contains("Schanuel's bound (Theorem 1.1"));
    assert!(proof.ends_with(&format!(
        "Conclusion: algebraically independent over Q: {tuple}"
    )));
    proof
}

#[test]
fn powers_associate_to_the_right_and_every_prefix_is_proved() {
    for input in ["e, e^e, e^{e^e}", "e,e^e,e^e^e"] {
        let proof = round_trip(input);
        assert_eq!(proof.matches("Schanuel's bound on (").count(), 3);
        assert!(proof.contains("Schanuel's bound on (1, t1, t2): trdeg_Q Q(t1, t2, t3) >= 3"));
        assert!(proof.contains("Jacobian rank 3 of (t1, t2, t3)"));
    }
}

#[test]
fn rational_functions_rewrites_and_mixed_log_exp_graphs() {
    for input in [
        "e^{2/3}+e^{-1/2}, e^{e^2}",
        "(e+1)/(e-1), e^{1/e}, e^{1/(e+1)}",
        r"e+\ln(2), e\ln(2)",
        r"\ln(4)+\ln(2), \ln(3)-\ln(6)/2",
        r"\ln(e+1), e, \ln(\ln(3))",
        r"\ln(2/3), \ln(5/7), \ln((e+1)/(e-1))",
        r"2^{\log_3 2}, 3^{\log_2 3}, \ln(2), \ln(3)",
        r"e^{\ln(6)-\ln(3)}+e, \ln(e)+\ln(3)",
    ] {
        round_trip(input);
    }
}

#[test]
fn large_powers_of_sums_stop_before_expansion() {
    let small = round_trip(r"e^{2\ln(1+e+e^e)}");
    let forged = small.replace("> rewrite 1 0 0 2", "> rewrite 1 0 0 -4096");
    for result in [certify(r"e^{4096\ln(1+e+e^e)}"), verify(&forged)] {
        assert!(result.unwrap_err().contains("monomial pairs"));
    }
}

#[test]
fn dependent_undefined_and_unsupported_are_not_certificates() {
    for input in [
        "",
        "e,",
        "e=e",
        "7",
        "e, e^2",
        "e^e,e^{e+1}/e",
        "e, (e+1)/(e-1)",
        r"\ln(2),\ln(4)",
        r"\ln(2),\ln(3),\ln(6)",
        r"\ln(-2)",
        r"e+0\ln(0)",
        r"e+0/(e^2-e*e)",
        r"\log_1(7)",
        r"e+\sqrt{2}",
    ] {
        assert!(certify(input).is_err(), "{input}");
    }
}

#[test]
fn lf_and_crlf_allow_only_one_optional_final_line_ending() {
    let proof = round_trip("e");
    for eol in ["\n", "\r\n"] {
        let text = proof.replace('\n', eol);
        verify(&text).unwrap();
        verify(&format!("{text}{eol}")).unwrap();
        assert!(verify(&format!("{text}{eol}{eol}")).is_err());
        assert!(verify(&text.replacen(eol, &format!("{eol}{eol}"), 1)).is_err());
        assert!(verify(&format!("{text}\r")).is_err());
        assert!(verify(&text.replace("extend 1", "extend\r1")).is_err());
    }
}

#[test]
fn neither_narrative_nor_claim_can_override_the_mathematics() {
    let input = "e,e^e";
    let proof = round_trip(input);
    for bad in [
        String::new(),
        format!("{proof}\n> extra"),
        proof.lines().take(6).collect::<Vec<_>>().join("\n"),
        proof.replacen(input, "e,e^2", 1),
        proof.replace(input, "e,e^2"),
        proof.replace("Theorem 1.1", "Theorem 1.2"),
        proof.replace("algebraically independent", "algebraically dependent"),
        proof.replace("Q-linear rank 2", "Q-linear rank 1"),
        proof.replace("Schanuel's bound on (1, t1)", "Schanuel's bound on (1, 2)"),
        proof.replace("> rewrite 1 1", "> rewrite 1 -1"),
        proof.replace("> extend 1", "> extend 0"),
    ] {
        assert!(verify(&bad).is_err(), "{bad}");
    }
    // Forged steps fail on their mathematical premises, not only the text comparison.
    let bad = proof.replace("> rewrite 1 1", "> extend 1");
    assert_eq!(verify(&bad).unwrap_err(), "dependent exponential arguments");
    let bad = proof.replace("> rewrite 1 1", "> rewrite 1 2");
    assert_eq!(verify(&bad).unwrap_err(), "false rewrite identity");
}

#[test]
fn character_values_orders_and_rank_are_checked() {
    let proof = round_trip(r"\ln(2),\ln(3)");
    let last = proof
        .lines()
        .rfind(|s| s.starts_with("> characters"))
        .unwrap();
    // A verifier that merely regenerated the solver's order-2 witness
    // would reject this valid alternative over F_3.
    let alternative = "> characters 3 ; 7 2 at 0 => 2 1 ; 13 3 at 0 => 1 1";
    verify(&proof.replace(last, alternative)).unwrap();
    for forged in [
        "> characters 4 ; 5 4 at 0 => 1 1 ; 7 6 at 0 => 0 1",
        "> characters 2 ; 9 8 at 0 => 1 1 ; 7 6 at 0 => 0 1",
        "> characters 2 ; 5 1 at 0 => 1 1 ; 7 6 at 0 => 0 1",
        "> characters 2 ; 5 4 at 0 => 0 1 ; 7 6 at 0 => 0 1",
        "> characters 2 ; 5 4 at 0 => 1 1 ; 5 4 at 1 => 1 1",
        "> characters 2 ; 3 2 at 0 => 1 0 ; 7 6 at 0 => 0 1",
        "> characters 2 ; 5 4 at 0 => 1",
    ] {
        assert!(verify(&proof.replace(last, forged)).is_err(), "{forged}");
    }
}

#[test]
fn singular_and_undefined_jacobian_points_fail() {
    for input in ["e*e", "1/e"] {
        let proof = round_trip(input);
        let point = proof.lines().find(|s| s.starts_with("> jacobian")).unwrap();
        assert_eq!(
            verify(&proof.replace(point, "> jacobian 0")).unwrap_err(),
            "invalid Jacobian witness"
        );
    }
}

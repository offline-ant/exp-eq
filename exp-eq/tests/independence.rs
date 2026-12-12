use exp_eq::{Independence, independence};

fn check(tuple: &str, expected: usize) {
    let Independence::Rank { rank, count, .. } = independence(tuple).unwrap() else {
        panic!("no rank for {tuple}");
    };
    assert_eq!(rank, expected, "{tuple}");
    assert_eq!(count, tuple.replace(r"\,", "").split(',').count());
}

#[test]
fn schanuel_on_successive_extensions() {
    check(r"2^{\log_3 2}, 3^{\log_2 3}, \ln(2), \ln(3)", 4);
    check(r"2^{\log_3 2}-3^{\log_2 3}", 1);
    check("e, e^e, e^{e^e}", 3);
    check("e^2, e, e^{-1/3}", 1);
    check("e^2, e^{e^2}, e, e^{e*e}", 2);
    check("e^{2/3}/(e^{1/3}*e^{1/3})", 0);
    check(r"e^{1/\ln(2)}, e^{1/\ln(3)}, e^{1/\ln(2)+1/\ln(3)}", 2);
    check(r"e, e^2, e^{1+\ln(3)}, e^{-1}", 1);
    check(r"e^{\ln(12)-\ln(6)}, e^0", 0);
}

#[test]
fn exact_rank_instead_of_counting_generators() {
    check(r"\ln(12), \ln(18), \ln(72)", 2);
    check(r"\ln(2/3), \ln(9/4)", 1);
    check(r"\log_2(3), \log_3(2)", 1);
    check(r"e+\ln(2), e\ln(2)", 2);
    check(r"e/\ln(2), (e+\ln(2))/\ln(2)", 1);
    check(r"e/e, e-e, \ln(1), \ln(4)-2\ln(2), 7", 0);
    check(r"e\,\ln(2)", 1);
}

#[test]
fn no_verdict_for_unhandled_extensions_or_domain_errors() {
    for input in [r"\sqrt{2}", r"\ln(e+1)", r"2^{1/3}"] {
        assert!(matches!(
            independence(input),
            Ok(Independence::NotProved(_))
        ));
    }
    for input in [
        r"1/0",
        r"\log_1(7)",
        r"0\ln(-2)",
        r"\ln(0)",
        r"e, 1/(\ln(4)-2\ln(2))",
        r"1/(e^2-e*e)",
    ] {
        assert_eq!(independence(input), Ok(Independence::Undefined), "{input}");
    }
    for input in ["", "e,", "e = e", "2, x", ",2"] {
        assert!(independence(input).is_err());
    }
}

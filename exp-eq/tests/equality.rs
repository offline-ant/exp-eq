use exp_eq::equality;
use std::process::Command;

fn solve(eq: &str, expected: &str) {
    assert_eq!(equality(eq).unwrap(), expected, "{eq}");
}

#[test]
fn exact_identities() {
    for eq in [
        r"\frac{2}{3} + 1/3 = 1",
        r"\log_{2}\left(8\right) = 3",
        r"\ln e^2 = 2",
        r"\ln(e)^2 = 1",
        r"\ln(6) = \ln(2) + \ln(3)",
        r"\ln(1/2) = -\ln 2",
        r"\exp(-2) \cdot e^2 = 1",
        r"e^{\ln(2)} = 2",
        r"e^{e+1} = e^e e",
        r"\ln(2^{\sqrt{2}}) = \sqrt{2}\ln(2)",
        r"\sqrt{2}\sqrt{2} = 2",
    ] {
        solve(eq, "Equal");
    }
}

#[test]
fn selects_the_real_branch_of_a_reducible_radical() {
    solve(r"\sqrt{4} = 2", "Equal");
    solve(r"\sqrt{4} = -2", "Not equal");
}

#[test]
fn beyond_double_precision() {
    solve(
        "e = 271828182845904523536/100000000000000000000",
        "Not equal",
    );
    solve("e^{-50} = 0", "Not equal");
    solve(r"\ln(1/2) = -7/10", "Not equal");
}

#[test]
fn check_domains_before_cancelling() {
    for eq in [
        r"0 \cdot \ln(-1) = 0",
        r"\log_1(7) = 0",
        r"\ln(e^0-1) = 1",
        r"1/(\ln(6)-\ln(2)-\ln(3)) = 0",
        r"1/0 = 1/0",
    ] {
        solve(eq, "Undefined");
    }
}

#[test]
fn invalid_input_is_not_a_verdict() {
    for eq in [
        r"\sin(1) = 2",
        "e = x",
        "1 = 1 = 1",
        r"\ln(2 = 1",
        "1 2 = 12",
        "e+1",
    ] {
        assert!(equality(eq).is_err(), "{eq}");
    }
}

#[test]
fn default_cli_compares_but_difference_also_accepts_a_single_expression() {
    let run = |args: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_exp-eq"))
            .args(args)
            .output()
            .unwrap();
        assert!(output.status.success(), "{args:?}");
        String::from_utf8(output.stdout).unwrap()
    };
    assert_eq!(run(&["e = 3"]), "Not equal\n");
    assert_eq!(
        run(&["--difference", "e+1"]),
        run(&["--difference", "e+1 = 0"])
    );
}

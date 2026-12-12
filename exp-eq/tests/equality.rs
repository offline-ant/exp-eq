use exp_eq::{
    Solver,
    Status::{self, *},
};

fn solve(eq: &str, expected: Status) -> usize {
    let mut solver = Solver::new(eq).unwrap();
    for _ in 0..100_000 {
        let result = solver.step();
        if result != Searching {
            assert_eq!(result, expected, "{eq}");
            assert_eq!(solver.step(), result);
            return solver.round();
        }
    }
    panic!("{eq} still searching at round {}", solver.round());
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
        solve(eq, Equal);
    }
}

#[test]
fn selects_the_real_branch_of_a_reducible_radical() {
    solve(r"\sqrt{4} = 2", Equal);
    solve(r"\sqrt{4} = -2", Different);
}

#[test]
fn beyond_double_precision() {
    assert!(
        solve(
            r"e = 271828182845904523536/100000000000000000000",
            Different
        ) > 1
    );
    assert!(solve(r"e^{-50} = 0", Different) > 1);
    solve(r"\ln(1/2) = -7/10", Different);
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
        solve(eq, Undefined);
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
    ] {
        assert!(Solver::new(eq).is_err(), "{eq}");
    }
}

#[test]
fn signed_difference_in_size_order() {
    for (eq, answer) in [
        (r"e^{1+\ln(3)} = e^{1+\ln(2)}", "e"),
        (r"\ln(6) = \ln(3)", r"\ln(2)"),
        (r"\ln(e) = 1", "0"),
        ("2 = 3", "(-1)"),
        ("1 = 1/2", "(1/2)"),
    ] {
        let mut solver = Solver::difference(eq).unwrap();
        let result = (0..100_000)
            .map(|_| solver.step())
            .find(|&s| s != Searching);
        assert_eq!(result, Some(Found), "{eq}");
        assert_eq!(solver.step(), Found);
        assert_eq!(solver.answer(), Some(answer));
        solve(&format!("{eq} + ({answer})"), Equal);
    }
}

#[test]
fn undefined_input_is_not_a_rejected_candidate() {
    let mut solver = Solver::difference("1/0 = 0").unwrap();
    assert_eq!(solver.step(), Undefined);
    assert_eq!(solver.step(), Undefined);
    assert_eq!(solver.answer(), None);
}

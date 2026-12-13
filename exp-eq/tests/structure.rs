use exp_eq::difference;
use std::process::Command;

fn check(input: &str, dimension: usize, degree: usize, answer: &str) -> String {
    let report = difference(input).unwrap();
    assert!(
        report.starts_with(&format!("Dimension: {dimension}\n")),
        "{input}: {report}"
    );
    assert!(
        report
            .lines()
            .any(|line| line == format!("Degree: {degree}")),
        "{input}: {report}"
    );
    assert!(
        report
            .lines()
            .any(|line| line == format!("Difference: {answer}")),
        "{input}: {report}"
    );
    report
}

#[test]
fn cli_recovers_large_integer_without_enumerating_digits() {
    let output = Command::new(env!("CARGO_BIN_EXE_exp-eq"))
        .args(["--difference", "2^{32} = 641*67004170"])
        .output()
        .unwrap();
    assert!(output.status.success());
    assert_eq!(
        String::from_utf8(output.stdout).unwrap(),
        "Dimension: 0\nDegree: 1\nDifference: -38654705674\n"
    );
}

#[test]
fn noncoordinate_minimum_and_cancelled_generators() {
    check(r"\ln(6) = \ln(3)", 1, 1, "ln(2)");
    check(r"e^{1+\ln(3)} = e^{1+\ln(2)}", 1, 1, "e");
    check(
        r"\ln(304278004998+215157040700\sqrt{2})=3\ln(3363+2378\sqrt{2})",
        1,
        1,
        "ln(2)",
    );
    check(
        r"\log_{19601+13860\sqrt{2}}(22619537+15994428\sqrt{2})=0",
        0,
        1,
        "5/3",
    );
    check(r"2^{\log_3 2}=3^{\log_2 3}", 4, 1, "-y4+y3");
    check(r"e^{e^e}=0", 3, 1, "exp(exp(e))");
    check(r"\ln(e^{e+1})=e", 0, 1, "1");
    check(r"\ln(e+1)=0", 2, 1, "ln(e+1)");
    check(r"2^{\sqrt{2}}=0", 2, 1, "exp(ln(2)*sqrt(2))");
}

#[test]
fn polynomial_is_minimal_over_the_displayed_pairs() {
    // sqrt(2) is in Q(y1), but not Q(x1), for x1 = ln(1+sqrt(2)).
    let report = check(r"\ln(1+\sqrt{2})\sqrt{2}=0", 1, 1, "x1*y1-x1");
    assert!(report.contains("x1 = ln(sqrt(2)+1)"));
    let report = check(r"e+\sqrt{2}=0", 1, 2, "real root z");
    assert!(report.contains("P(z) = z^2-2*y1*z+y1^2-2"));
    let report = check(r"\sqrt{2}+\sqrt{3}=0", 0, 4, "real root z");
    assert!(report.contains("P(z) = z^4-10*z^2+1"));
    assert!(report.ends_with("+ + + +"));
    let report = check(r"0=\sqrt{2}", 0, 2, "-sqrt(2)");
    assert!(report.ends_with("- +"));
}

#[test]
fn select_root_before_testing_relations_and_domains() {
    check(r"\sqrt{2}=\sqrt{8}/2", 0, 1, "0");
    check(r"\sqrt{e*e}=0", 1, 1, "e");
    for input in [
        r"1/(\sqrt{4}-2)=0",
        r"0\ln(-2)=1",
        r"\log_1(7)=0",
        r"1/(e^{\ln(2)}-2)=3",
    ] {
        assert_eq!(difference(input).unwrap(), "Undefined");
    }
    assert!(difference("1=2=3").is_err());
}

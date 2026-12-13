use exp_eq::{Independence, check_law, discover, independence, laws, reduce, relations};
use std::process::Command;

#[test]
fn a_specific_cycle_has_more_relations_than_the_universal_one() {
    let cycle = r"\log_{16}4, \log_4{33}, \log_{33}{16}";
    let general = r"\log_a b, \log_b c, \log_c a";
    let report = relations(cycle).unwrap();
    assert!(report.contains("Transcendence basis: x2\nMinimum degree 1: 2*x1-1 = 0"));
    assert!(report.contains("g1: 2*x1-1 = 0\ng2: x2*x3-2 = 0\nOutside the subtuple ideal: none"));
    let certificate = reduce(cycle, "x1*x2*x3=1").unwrap();
    assert!(certificate.contains("Normal form: 0\nSubtuple ideal: member"));
    assert!(certificate.contains("q1: x2*x3/2"));
    assert!(certificate.ends_with("q2: 1/2"));
    assert!(
        check_law(general, "x1*x2*x3=1")
            .unwrap()
            .contains("no positive power belongs")
    );
    assert!(
        check_law(general, "2*x1=1")
            .unwrap()
            .starts_with("Not an identity")
    );
}

#[test]
fn minimum_across_multiple_circuits_and_jointness() {
    let Independence::Rank {
        basis, relation, ..
    } = independence("e, e^2, 2e").unwrap()
    else {
        panic!()
    };
    assert_eq!(basis, [0]);
    assert_eq!(relation.unwrap().0, 1);
    let input = "e^2,e^3,e^5";
    assert!(
        reduce(input, "x1*x2=x3")
            .unwrap()
            .contains("first power in the ideal: 3")
    );
    assert!(
        reduce(input, "(x1*x2-x3)^3")
            .unwrap()
            .contains("Subtuple ideal: member")
    );
    assert!(
        relations("e,e^{100},0")
            .unwrap()
            .contains("x2 (degree 1): x1^100-x2 = 0")
    );
    assert!(reduce("1/0", "bad").is_err());
}

#[test]
fn exact_joint_root_choices_and_independent_square_classes() {
    let t = r"\sqrt{2}, \sqrt{3}, \sqrt{5}, \sqrt{30}, \sqrt{15/2}";
    for p in ["x1*x2*x3=x4", "2*x5=x4"] {
        assert!(reduce(t, p).unwrap().starts_with("Identity holds"));
    }
    let report = relations(r"\sqrt{2}, -\sqrt{8}").unwrap();
    assert!(report.contains("x2 (degree 2; signs - +): x2^2-8 = 0"));
    assert!(report.contains("g1: x2+2*x1 = 0"));
    assert!(
        reduce(r"\sqrt{2}, -\sqrt{8}", "x2+2*x1")
            .unwrap()
            .contains("no positive power belongs")
    );
}

#[test]
fn symmetric_logarithms_and_polynomial_certificates_round_trip() {
    let input =
        r"\log_{b*c*d*f} a,\log_{c*d*f*a} b,\log_{d*f*a*b} c,\log_{f*a*b*c} d,\log_{a*b*c*d} f";
    let report = laws(input).unwrap();
    assert!(report.contains("Transcendence degree: 4 of 5"));
    let p = report
        .lines()
        .find_map(|s| s.strip_prefix("Minimum degree 5: "))
        .unwrap();
    assert!(p.starts_with("4*x1*x2*x3*x4*x5+3*"));
    assert!(check_law(input, p).unwrap().starts_with("Identity holds"));
    assert!(!report.contains("signs"));
}

#[test]
fn family_cli_can_replay_a_quadratic_log_discovery() {
    let family = r"\ln([1..20]+\sqrt{5})";
    let result = Command::new(env!("CARGO_BIN_EXE_exp-eq"))
        .args(["--discover", family, "1"])
        .output()
        .unwrap();
    assert!(result.status.success());
    let report = String::from_utf8(result.stdout).unwrap();
    assert_eq!(report.trim_end(), discover(family, 1).unwrap());
    assert!(report.contains("Matches: 3 "));
    let sources: Vec<_> = report
        .lines()
        .skip(2)
        .take(20)
        .map(|s| s.split_once(" = ").unwrap().1)
        .collect();
    let equation = report
        .lines()
        .find_map(|s| s.strip_prefix("x1, x2, x3: "))
        .unwrap();
    assert!(
        reduce(&sources[..3].join(","), equation)
            .unwrap()
            .starts_with("Identity holds")
    );
}

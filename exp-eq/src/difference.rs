use crate::{Check, Solver, Status, tex};

pub(crate) struct Difference {
    equation: String,
    candidate: String,
    input_ops: usize,
    input_vars: usize,
    remaining: Box<dyn Iterator<Item = String> + Send>,
}

impl Solver {
    /// Given A = B, find the first C for which the solver proves A = B + C.
    pub fn difference(equation: &str) -> Result<Self, String> {
        let mut solver = Self::new(equation)?;
        let mut candidates = (1..).flat_map(expressions);
        solver.difference = Some(Difference {
            equation: equation.to_owned(),
            candidate: candidates.next().unwrap(), // Test zero with the original equation.
            input_ops: solver.check.equation.program.len(),
            input_vars: 0,
            remaining: Box::new(candidates),
        });
        Ok(solver)
    }

    /// The verified expression, available after `Status::Found`.
    pub fn answer(&self) -> Option<&str> {
        let search = self.difference.as_ref()?;
        (self.check.status == Status::Equal).then_some(search.candidate.as_str())
    }
}

impl Difference {
    pub fn step(&mut self, check: &mut Check) -> Status {
        if matches!(check.status, Status::Different | Status::Undefined) {
            if self.candidate == "0" {
                if check.status == Status::Undefined {
                    return Status::Undefined;
                }
                self.input_vars = check.values.len();
            }
            // Appending +C leaves the input program unchanged. Keep its
            // enclosures and proved rules, discarding the previous C only.
            self.candidate = self.remaining.next().unwrap();
            check.equation = tex::parse(&format!("{} + ({})", self.equation, self.candidate))
                .expect("generated expression must parse");
            check.pairs.truncate(self.input_vars);
            check.rules.truncate(self.input_vars);
            check.values.truncate(self.input_vars);
            check.status = Status::Searching;
            check.evaluate(self.input_ops);
        } else {
            check.step();
        }
        match check.status {
            Status::Equal => Status::Found,
            Status::Undefined if self.candidate == "0" => Status::Undefined,
            _ => Status::Searching,
        }
    }
}

// Size counts digits, e, and operators. Parentheses and braces cost nothing.
fn expressions(size: usize) -> Box<dyn Iterator<Item = String> + Send> {
    if size == 1 {
        return Box::new("0123456789e".chars().map(|c| c.to_string()));
    }
    let unary = expressions(size - 1).flat_map(|x| {
        let mut forms = vec![
            format!("(-{x})"),
            format!("\\ln({x})"),
            format!("\\sqrt{{{x}}}"),
        ];
        if x != "0" && x.bytes().all(|b| b.is_ascii_digit()) {
            forms.extend((0..10).map(|d| format!("{x}{d}")));
        }
        forms
    });
    let binary = (1..size - 1).flat_map(move |left| {
        expressions(left).flat_map(move |a| {
            expressions(size - left - 1).flat_map(move |b| {
                [
                    format!("({a}+{b})"),
                    format!("({a}-{b})"),
                    format!("({a}*{b})"),
                    format!("({a}/{b})"),
                    format!("({a}^{{{b}}})"),
                ]
            })
        })
    });
    Box::new(binary.chain(unary))
}

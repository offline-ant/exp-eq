//! One independent session per WebAssembly instance. The host writes UTF-8
//! into the buffer returned by input(), then calls start() and step().
use crate::Solver;
use std::cell::RefCell;

thread_local! {
    static TEXT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
    static SOLVER: RefCell<Option<Solver>> = const { RefCell::new(None) };
}

#[unsafe(no_mangle)]
pub extern "C" fn input(len: usize) -> *mut u8 {
    TEXT.with_borrow_mut(|text| {
        text.resize(len, 0);
        text.as_mut_ptr()
    })
}

/// Returns zero on success or the UTF-8 error length.
#[unsafe(no_mangle)]
pub extern "C" fn start() -> usize {
    begin(Solver::new)
}

#[unsafe(no_mangle)]
pub extern "C" fn start_difference() -> usize {
    begin(Solver::difference)
}

fn begin(parse: fn(&str) -> Result<Solver, String>) -> usize {
    TEXT.with_borrow_mut(|text| {
        let result = std::str::from_utf8(text)
            .map_err(|e| e.to_string())
            .and_then(parse);
        match result {
            Ok(solver) => {
                SOLVER.set(Some(solver));
                0
            }
            Err(error) => {
                SOLVER.set(None);
                *text = error.into_bytes();
                text.len()
            }
        }
    })
}

/// One-shot report in text(). A negative length indicates a syntax error.
#[unsafe(no_mangle)]
pub extern "C" fn independence() -> i32 {
    TEXT.with_borrow_mut(|text| {
        let report = std::str::from_utf8(text)
            .map_err(|e| e.to_string())
            .and_then(crate::independence);
        let (sign, message) = match report {
            Ok(result) => (1, result.to_string()),
            Err(error) => (-1, error),
        };
        *text = message.into_bytes();
        sign * i32::try_from(text.len()).unwrap()
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn text() -> *const u8 {
    TEXT.with_borrow(|text| text.as_ptr())
}

#[unsafe(no_mangle)]
pub extern "C" fn step() -> u8 {
    SOLVER.with_borrow_mut(|s| s.as_mut().unwrap().step() as u8)
}

#[unsafe(no_mangle)]
pub extern "C" fn round() -> usize {
    SOLVER.with_borrow(|s| s.as_ref().unwrap().round())
}

#[unsafe(no_mangle)]
pub extern "C" fn answer() -> *const u8 {
    SOLVER.with_borrow(|s| s.as_ref().unwrap().answer().unwrap().as_ptr())
}

#[unsafe(no_mangle)]
pub extern "C" fn answer_len() -> usize {
    SOLVER.with_borrow(|s| s.as_ref().unwrap().answer().unwrap().len())
}

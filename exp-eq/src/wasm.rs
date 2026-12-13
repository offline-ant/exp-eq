//! The host writes UTF-8 at input(len). Each calculation replaces it with
//! a report at text() and returns its byte count, negative for syntax errors.
use std::cell::RefCell;

thread_local! {
    static TEXT: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

#[unsafe(no_mangle)]
pub extern "C" fn input(len: usize) -> *mut u8 {
    TEXT.with_borrow_mut(|text| {
        text.resize(len, 0);
        text.as_mut_ptr()
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn text() -> *const u8 {
    TEXT.with_borrow(|text| text.as_ptr())
}

fn report<T: ToString>(solve: fn(&str) -> Result<T, String>) -> i32 {
    TEXT.with_borrow_mut(|text| {
        let result = std::str::from_utf8(text)
            .map_err(|e| e.to_string())
            .and_then(solve);
        let (sign, message) = match result {
            Ok(value) => (1, value.to_string()),
            Err(error) => (-1, error),
        };
        *text = message.into_bytes();
        sign * i32::try_from(text.len()).unwrap()
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn difference() -> i32 {
    report(crate::difference)
}

#[unsafe(no_mangle)]
pub extern "C" fn equality() -> i32 {
    report(crate::equality)
}

#[unsafe(no_mangle)]
pub extern "C" fn independence() -> i32 {
    report(crate::independence)
}

#[unsafe(no_mangle)]
pub extern "C" fn relations() -> i32 {
    report(crate::relations)
}

#[unsafe(no_mangle)]
pub extern "C" fn reduce() -> i32 {
    report(|text| {
        let (tuple, p) = text.split_once(';').ok_or("expected tuple; polynomial")?;
        crate::reduce(tuple, p)
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn discover() -> i32 {
    report(|text| {
        let (input, d) = text.split_once(';').ok_or("expected family; degree")?;
        crate::discover(
            input,
            d.trim()
                .parse()
                .map_err(|_| "expected a nonnegative degree")?,
        )
    })
}

#[unsafe(no_mangle)]
pub extern "C" fn laws() -> i32 {
    report(|text| match text.split_once(';') {
        Some((tuple, p)) => crate::check_law(tuple, p),
        None => crate::laws(text),
    })
}

/*
    The tract in frequency in a page (wasm32-unknown-unknown; public/voice-fx/voice-spectra-wasm.js calls it): the page
    writes into memory it asks for (alloc) one text -- the speaker's name, then each key=value argument, each on a line,
    then an empty line and the speaker file's text -- and asks (answer) for the JSON, whose bytes it reads at the pointer
    answered, their count from answer_length; an error comes back as {"error": ...}. Nothing is read from a file. */
use std::cell::RefCell;

thread_local! {
    static ANSWER: RefCell<Vec<u8>> = const { RefCell::new(Vec::new()) };
}

#[no_mangle]
pub extern "C" fn alloc(length: usize) -> *mut u8 {
    let mut bytes = Vec::<u8>::with_capacity(length);
    let pointer = bytes.as_mut_ptr();
    std::mem::forget(bytes);
    pointer
}

#[no_mangle]
pub extern "C" fn dealloc(pointer: *mut u8, length: usize) {
    unsafe { drop(Vec::from_raw_parts(pointer, 0, length)) }
}

#[no_mangle]
pub extern "C" fn answer(pointer: *const u8, length: usize) -> *const u8 {
    let asked = unsafe { std::slice::from_raw_parts(pointer, length) };
    let text = String::from_utf8_lossy(asked);
    let json = match text.split_once("\n\n") {
        Some((head, speaker)) => {
            let mut lines = head.lines();
            let name = lines.next().unwrap_or_default();
            let args: Vec<String> = lines.map(String::from).collect();
            crate::answer(name, speaker, &args).unwrap_or_else(|e| format!("{{\"error\":{}}}", crate::quoted(&e)))
        }
        None => "{\"error\":\"no speaker given\"}".to_string(),
    };
    ANSWER.with(|a| {
        *a.borrow_mut() = json.into_bytes();
        a.borrow().as_ptr()
    })
}

#[no_mangle]
pub extern "C" fn answer_length() -> usize {
    ANSWER.with(|a| a.borrow().len())
}

//! `foiley snap` (which runs `foiley-studio snap`) documents exit status 1
//! for argument errors; other usage errors keep clap's status 2.
#![cfg(feature = "snap")]

use std::process::Command;

fn status(args: &[&str]) -> Option<i32> {
    let output = Command::new(env!("CARGO_BIN_EXE_foiley-studio")).args(args).output().unwrap();
    assert!(!output.stderr.is_empty(), "{args:?}: no usage message");
    output.status.code()
}

#[test]
fn snap_usage_errors_exit_with_status_1() {
    assert_eq!(status(&["--bogus"]), Some(2));
    assert_eq!(status(&["snap", "--bogus"]), Some(1));
    assert_eq!(status(&["--threads", "1", "snap", "--size", "big"]), Some(1));
    assert_eq!(status(&["--threads=1", "snap", "--size", "big"]), Some(1));
}

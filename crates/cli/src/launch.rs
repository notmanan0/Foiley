//! `foiley` is the headless command-line tool; Foiley Studio is the
//! `foiley-studio` companion binary next to it (or on `PATH`), so that a
//! command-line start never loads the windowing and GL libraries.
//!
//! * `foiley studio [files]` (alias `gui`) runs `foiley-studio [files]`;
//!   `foiley snap ...` runs `foiley-studio snap ...`.
//! * `foiley <file>`, an existing file that is not a command name, is short
//!   for `foiley studio <file>`.
//! * Started from the desktop (Windows: double-click, "Open with", a file
//!   dropped on the exe, a shortcut), any start that is not a command opens
//!   Studio.
//! * Everything else is the command line, unchanged.  A start whose stdin is
//!   a pipe or a file never opens a window: with no command it is XFoil.
//!
//! Windows: `foiley.exe` is a console program, so shells wait for it and
//! print its output.  `foiley.manifest` (embedded by `build.rs`) sets
//! `consoleAllocationPolicy = detached`: started from Explorer on Windows 11
//! 24H2 or later it gets no console window at all.  Older Windows creates one
//! for it; `foiley` then starts `foiley-studio` detached and exits.

use std::ffi::OsString;
use std::path::{Path, PathBuf};

/// Insert `studio` into `args` (argv, program name first) when this start
/// means the GUI.  `commands` are the subcommand names and aliases.
pub fn route(args: &mut Vec<OsString>, commands: &[&str]) {
    if stdin_has_input() {
        return;
    }
    let studio = match args.get(1).map(|a| a.to_string_lossy()) {
        None => from_desktop(),
        Some(a) => !a.starts_with('-') && !commands.iter().any(|c| *c == a.as_ref()) && (from_desktop() || Path::new(&*a).is_file()),
    };
    if studio {
        args.insert(1, "studio".into());
    }
}

/// Run `foiley-studio --threads N <args>` and wait for it; from the
/// desktop, start it without a console and return at once.
pub fn studio(threads: usize, args: Vec<OsString>) -> Result<(), String> {
    let exe = studio_exe().ok_or_else(|| format!("Foiley Studio is not installed: `{STUDIO}` was not found next to foiley or on PATH"))?;
    let mut cmd = std::process::Command::new(&exe);
    cmd.arg("--threads").arg(threads.to_string()).args(args);
    if from_desktop() {
        #[cfg(windows)]
        {
            use std::os::windows::process::CommandExt;
            const DETACHED_PROCESS: u32 = 0x0000_0008;
            cmd.creation_flags(DETACHED_PROCESS);
        }
        cmd.spawn().map_err(|e| format!("cannot start {}: {e}", exe.display()))?;
        return Ok(());
    }
    let status = cmd.status().map_err(|e| format!("cannot start {}: {e}", exe.display()))?;
    match status.code() {
        Some(0) => Ok(()),
        // the companion has printed its own message
        Some(code) => std::process::exit(code),
        None => Err(format!("{} was terminated", exe.display())),
    }
}

const STUDIO: &str = if cfg!(windows) { "foiley-studio.exe" } else { "foiley-studio" };

/// `foiley-studio` next to this executable, else on `PATH`.
fn studio_exe() -> Option<PathBuf> {
    let sibling = std::env::current_exe().ok().and_then(|e| e.parent().map(|d| d.join(STUDIO)));
    if let Some(s) = sibling.filter(|s| s.is_file()) {
        return Some(s);
    }
    std::env::split_paths(&std::env::var_os("PATH")?).map(|d| d.join(STUDIO)).find(|p| p.is_file())
}

/// Started from the desktop, not from a terminal.
#[cfg(windows)]
fn from_desktop() -> bool {
    // 0: no console (the detached policy at work), 1: a console Windows
    // created just for this process.  From a terminal the shell shares it.
    win::console_processes() <= 1
}

#[cfg(not(windows))]
fn from_desktop() -> bool {
    // Linux / macOS desktops start programs through a launcher entry,
    // which can say `foiley studio %F` itself.
    false
}

#[cfg(windows)]
fn stdin_has_input() -> bool {
    win::stdin_is_pipe_or_file()
}

#[cfg(not(windows))]
fn stdin_has_input() -> bool {
    use std::io::IsTerminal;
    !std::io::stdin().is_terminal()
}

#[cfg(windows)]
mod win {
    use std::ffi::c_void;
    use std::os::windows::io::AsRawHandle;

    #[link(name = "kernel32")]
    extern "system" {
        fn GetConsoleProcessList(list: *mut u32, count: u32) -> u32;
        fn GetFileType(file: *mut c_void) -> u32;
    }

    const FILE_TYPE_DISK: u32 = 1;
    const FILE_TYPE_PIPE: u32 = 3;

    /// Processes attached to this process's console (0: no console).
    pub fn console_processes() -> u32 {
        let mut ids = [0u32; 4];
        // SAFETY: the buffer holds `ids.len()` entries; a larger count is
        // returned, not written.
        unsafe { GetConsoleProcessList(ids.as_mut_ptr(), ids.len() as u32) }
    }

    pub fn stdin_is_pipe_or_file() -> bool {
        let h = std::io::stdin().as_raw_handle();
        // SAFETY: GetFileType accepts any handle value, invalid ones included
        !h.is_null() && matches!(unsafe { GetFileType(h) }, FILE_TYPE_DISK | FILE_TYPE_PIPE)
    }
}

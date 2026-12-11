//! Started from the desktop (Explorer, or by `foiley` from the desktop)
//! rather than from a terminal: then there is no console to keep.

/// Started from the desktop, not from a terminal.
#[cfg(windows)]
pub fn from_desktop() -> bool {
    // 0: no console (detached), 1: a console Windows created just for this
    // process.  From a terminal the shell (and `foiley`) share it.
    win::console_processes() <= 1
}

#[cfg(not(windows))]
pub fn from_desktop() -> bool {
    false
}

/// Leave a console Windows created just for this process.
pub fn free_console() {
    #[cfg(windows)]
    win::free_console();
}

#[cfg(windows)]
mod win {
    use std::ffi::c_void;

    #[link(name = "kernel32")]
    extern "system" {
        fn GetConsoleProcessList(list: *mut u32, count: u32) -> u32;
        fn FreeConsole() -> i32;
        fn GetFileType(file: *mut c_void) -> u32;
        fn GetStdHandle(which: u32) -> *mut c_void;
        fn SetStdHandle(which: u32, handle: *mut c_void) -> i32;
    }

    const FILE_TYPE_CHAR: u32 = 2;
    /// STD_INPUT_HANDLE, STD_OUTPUT_HANDLE, STD_ERROR_HANDLE
    const STD_HANDLES: [u32; 3] = [-10i32 as u32, -11i32 as u32, -12i32 as u32];

    /// Processes attached to this process's console (0: no console).
    pub fn console_processes() -> u32 {
        let mut ids = [0u32; 4];
        // SAFETY: the buffer holds `ids.len()` entries; a larger count is
        // returned, not written.
        unsafe { GetConsoleProcessList(ids.as_mut_ptr(), ids.len() as u32) }
    }

    /// Leave the console Windows created for this process (it closes), and
    /// clear the standard handles that pointed at it, which is what a
    /// windowed program starts with; redirected handles are kept.
    pub fn free_console() {
        // SAFETY: plain Win32 calls on this process's own standard handles
        unsafe {
            let console: Vec<u32> = STD_HANDLES.into_iter().filter(|&w| GetFileType(GetStdHandle(w)) == FILE_TYPE_CHAR).collect();
            FreeConsole();
            for w in console {
                SetStdHandle(w, std::ptr::null_mut());
            }
        }
    }
}

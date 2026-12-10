//! Loader-cost control for the existing no-argument, piped-script entry point.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let mut session = foiley::cli::Session::new(foiley::cli::Input::stdin());
    session.run(None);
    foiley::flush_out();
}

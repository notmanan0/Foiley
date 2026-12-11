//! Loader-cost control for the existing no-argument, piped-script entry point.
#[global_allocator]
static ALLOCATOR: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() {
    let mut session = foiley_foil2d::script::Session::new(foiley_foil2d::script::Input::stdin());
    session.run(None);
    foiley_foil2d::flush_out();
}

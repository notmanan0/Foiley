//! Windows (MSVC): embed `foiley-studio.manifest`, so that started from
//! Explorer it gets no console window (see `src/main.rs`), and give its main
//! thread an 8 MB stack.

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=foiley-studio.manifest");
    let var = |k: &str| std::env::var(k).unwrap_or_default();
    if var("CARGO_CFG_TARGET_OS") == "windows" && var("CARGO_CFG_TARGET_ENV") == "msvc" {
        let manifest = std::path::Path::new(&var("CARGO_MANIFEST_DIR")).join("foiley-studio.manifest");
        println!("cargo:rustc-link-arg-bin=foiley-studio=/MANIFEST:EMBED");
        println!("cargo:rustc-link-arg-bin=foiley-studio=/MANIFESTINPUT:{}", manifest.display());
        println!("cargo:rustc-link-arg-bin=foiley-studio=/STACK:8388608");
    }
}

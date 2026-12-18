# Build and runtime requirements

Use a Rust 2024 toolchain with Cargo, C and C++ compilers, make, CMake, pkg-config,
and Clang with libclang for native htslib bindings. Build from the committed lockfile
with `cargo build --release --locked`. The CLI and the packaged tests do not require Python.

The Linux acceptance environment uses Debian 12 x86_64 and Rust 1.94.1.
With Rust installed, a Debian build environment can use
`apt-get install build-essential cmake pkg-config clang libclang-dev`.
Run `cargo test --release --locked` to check the source build.

The FASTQ workflow includes BGZF and Tabix support through rust-htslib.
Parquet output uses Zstandard. Built-in presets and the S4 offset CSV are
compiled into the executable.

For S4 BCL input, provide bcl-convert or Docker with the
`zymoresearch/bcl-convert` image. Validate the conversion log before
using a new BCL configuration. Passing an existing FASTQ file bypasses conversion.

# Build and runtime requirements

Use a Rust 2024 toolchain with Cargo, C and C++ compilers, make, CMake, pkg-config,
and Clang with libclang for native htslib bindings. Build from the committed lockfile
with `cargo build --release --locked`. The CLI and the packaged tests do not require Python.

The FASTQ workflow includes BGZF and Tabix support through rust-htslib.
Parquet output uses Zstandard. Built-in presets and the S4 offset CSV are
compiled into the executable.

For S4 BCL input, provide bcl-convert or Docker with the
`zymoresearch/bcl-convert` image. Validate the conversion log before
using a new BCL configuration. Passing an existing FASTQ file bypasses conversion.

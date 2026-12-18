# OpenTools

OpenTools is a Rust CLI for spatial sequencing. It locates samples on
Illumina S4, GeneMind and custom chips, exports spot coordinates, and
corrects and tags FASTQ reads.

## What changed in 1.0.0

- Coming from 0.2.0, use `build-chip` and `build-reference` to create a v4 chip, Parquet coordinates and a correction index. Keep rc.2 data and indexes.
- `tilesmatch` requires 100,000 distinct usable barcodes by default. Use `-n 10000` for the rc.2 sample size and cutoff.
- You can reuse output directories. Use `--force` to replace files. Rebuilding a chip invalidates its tile index.

See the [upgrade and index rebuild guide](docs/FORMATS.md#upgrading-to-100) and [changelog](CHANGELOG.md).

## Install

Install the [build dependencies](docs/DEPENDENCIES.md) first. To build from the 1.0.0 source directory, run

```sh
cargo install --path . --locked
opentools --version
```

For the crates.io release, use `cargo install opentools --version '=1.0.0' --locked`.

## Quick start

For an S4 chip and an OpenST library with 32 bp barcodes in R1, build
the chip once and locate the sample.

```sh
opentools build-chip --chip-preset illumina-s4 -1 chip.fq.gz -o chip
opentools tilesmatch -I chip -1 sample_R1.fq.gz -o matches.json
```

The default cutoff is 0.0001. For smaller inputs, reduce `-n` or
use `-n 0` to read all barcodes (cutoff 0.1). Set `--threshold` to override.

Review the ranked regions in `matches.json`. If candidate 1 is the
region you want, export its coordinates and correction index.

```sh
opentools build-reference -I chip --matches matches.json --candidate-id 1 -o sample
```

The outputs are `sample/coordinates.parquet` and `sample/barcode.index`.
Run `opentools --help` to list commands or `opentools demux --help` for tagging instructions.

# OpenTools

OpenTools is a Rust CLI for spatial sequencing. It locates samples on
Illumina S4, GeneMind and custom chips, exports spot coordinates, and
corrects and tags FASTQ reads.

## What changed since 0.2.0

- `build-chip` replaces `touchbarcode`. Chip geometry and library layout now use separate presets.
- `build-reference` replaces `makewhitelist` and writes Parquet coordinates and a reusable barcode index.
- For external whitelists, use `build-index` before `correctbarcode` or `demux`.

From 0.2.0, rebuild chip tables and correction indexes. From rc.1, keep
v4 chips and `barcode.index`. Move any old `tiles.index` aside and run
`opentools build-tile-index -I chip` to restore accelerated searches.
See the [changelog](CHANGELOG.md) for migration details.

## Install the release candidate

From the rc.2 source directory with [build dependencies](docs/DEPENDENCIES.md) installed, run

```sh
cargo install --path . --locked
opentools --version
```

Once rc.2 is published, use `cargo install opentools --version '=1.0.0-rc.2' --locked`.

## Quick start

For an S4 chip and an OpenST library with 32 bp barcodes in R1, build
the chip once and locate the sample.

```sh
opentools build-chip --chip-preset illumina-s4 -1 chip.fq.gz -o chip
opentools tilesmatch -I chip -1 sample_R1.fq.gz -o matches.json
```

Review the ranked regions in `matches.json`. If candidate 1 is the
region you want, export its coordinates and correction index.

```sh
opentools build-reference -I chip --matches matches.json --candidate-id 1 -o sample
```

The outputs are `sample/coordinates.parquet` and `sample/barcode.index`.
Run `opentools --help` to list commands or `opentools demux --help` for tagging instructions.

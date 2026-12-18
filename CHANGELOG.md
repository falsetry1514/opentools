# opentools 1.0.0

First stable Rust CLI release for chip construction, tile matching, reference
export, barcode correction and FASTQ demultiplexing.

The pre-1.0 aliases for demux, build-chip and tilesmatch have been removed.
See the [option migration table](docs/CLI.md#cli-compatibility).

## Upgrading from 0.2.0

Rebuild chip tables and correction indexes from the original inputs.
Use separate hardware and library presets. Replace `touchbarcode` with
`build-chip` and `makewhitelist` with `build-reference`. For external
whitelists, run `build-index` before `correctbarcode` or `demux`.
See the [index rebuild guide](docs/FORMATS.md#upgrading-to-100) for commands.

## Upgrading from rc.1

Keep v4 chip tables and OTBC10v6 correction indexes. Rebuild incompatible
tile indexes with `opentools build-tile-index -I chip --force`.

## Upgrading from rc.2

Existing chip tables, reference coordinates, tile indexes and barcode indexes can be reused.
Older candidate JSON remains valid input to `build-reference`.

- `tilesmatch` now requires 100,000 distinct usable barcodes by default. Positive `-n N`
  requires N distinct usable barcodes and defaults to a cutoff of N / 1,000,000,000.
  Use `-n 10000` for the rc.2 default size and cutoff. Short inputs now fail explicitly.
  For all available barcodes use `-n 0` (cutoff 0.1). An explicit `--threshold` takes precedence.
- The larger sample can change boundary tiles and increase runtime. Candidate maps adapt
  to terminal width. JSON gains `opentools_version` and `parameters`, including the search method.
- Replacing existing coordinates with `build-reference --no-index --force` removes the
  previous reference's `barcode.index`. Changing an S4 chip to a different platform
  removes its obsolete `barcode_stats.tsv` on success.
- Output directories can be reused. Missing parents are created. Existing result files,
  including `tilesmatch -o` reports, require `--force`. Failed publication attempts to restore old files.
- `build-chip --force` removes an obsolete `tiles.index` on success. Run `build-tile-index` to rebuild it.
- `preset export --all` stages the complete set. `preset import --force` replaces a user preset
  with the same name and type. Built-in names remain reserved.

# opentools 1.0.0-rc.2

## Upgrading from rc.1

Keep v4 chip directories and existing `barcode.index` files. Move each
OTTILE02 `tiles.index` aside before running `opentools build-tile-index -I chip`.
With the index absent, `tilesmatch` scans through Tabix. Use `--full` to
bypass an existing index when searching the whole chip.

## Changes

- Pack temporary reference barcodes in base 5 to reduce scratch storage. The Parquet schema stays unchanged.

- Share external sorting across chip, reference and tile-index construction. Oversized partitions keep stable tile/Y order and one Parquet row group per barcode bucket. The reference path may use additional temporary disk for spot IDs and barcode counts.

- Adapt file use to the process limit and check scratch space before partitioning. Tile index sorting now defaults to an automatic budget capped at 8 GiB. Explicit `--memory` and `--temp-dir` still take precedence.
- User presets can locate the home directory without HOME. The editor falls back to nano or vi.

- Verify OTTILE03 block checksums on lookup and reject earlier tile indexes.
- Skip all-N sample barcodes before sampling. Require a hit on every passing tile even at zero cutoff.
- Check scanned tile counts and candidate barcode positions. Reject unused optional demux inputs.
- Stage FASTQ, correction and tile report files before publication. Preserve explicit JSON output when progress is redirected.

# opentools 1.0.0-rc.1

Release candidate for the standalone Rust CLI. This release changes commands and file formats from 0.2.0. Keep existing references until the new outputs have been validated.

## Upgrading from 0.2.0

| Previous workflow | Replacement |
| --- | --- |
| `touchbarcode` | Run `build-chip --chip-preset illumina-s4 -1 chip.fq.gz -o chip` or select `genemind` or a custom chip TOML. Pass an S4 BCL run explicitly with `--bcl RUN_DIR`. FASTQ directories and background FastQC are no longer supported. |
| `tilesmatch` | Use `tilesmatch -I chip -1 sample.fq.gz -o matches.json`. Review ranked candidates before selecting a one-based ID. |
| `makewhitelist` | Use `build-reference -I chip --matches matches.json --candidate-id 1 -o reference` or supply `--tile-list`. |
| `barcode-index build` | Use `build-index -w whitelist.txt -o barcode.index`. |
| `correctbarcode` | Provide an existing index with `--index`. Put correction options in the library preset. |

Rebuild old chip tables from source. Keep the v4 `chip.json`, headerless four-column `barcodes.txt.gz` and Tabix index together. Raw XY pairs must be unique per tile. Rebuild pre-v6 correction indexes with `build-index` or `build-reference`. Update scripts that depend on the old command names, output columns, or Rust modules.

## New workflows

- Manage chip and library presets separately with `preset`. The default library is `openst32bc`. Select `openst28bc` explicitly for 28 bp. Combine oriented segments in preset order across synchronized R1, R2, I1 and I2 files.
- Optionally run `build-tile-index` to accelerate tile matching. Without the index, matching scans eligible tiles. Use `--full` to bypass the index. Matching treats N on either side as a wildcard.
- Export six Parquet columns with `build-reference` and one correction index entry per distinct barcode. The footer records applied tile offsets, calibration, grouping and counts. Spot IDs encode the numeric tile and raw XY. Use `--no-index` for barcodes longer than 32 bp.
- Use `demux` to correct and tag FASTQ reads, extract UMIs, filter reads and write statistics.
- Choose exact, one-substitution or fixed-width one-edit correction. By default query N counts as a mismatch on concrete indexes and acts as a wildcard on N-aware indexes. Edit mode requires a concrete index. Queries containing N cannot use shifts.

## Installation and validation

Install with `cargo install opentools --version "=1.0.0-rc.1" --locked`. See README.md for examples. The package includes built-in presets and S4 offsets. The crate does not include Python bindings.

This candidate has been tested with chip subsets. Full production runs and GeneMind matching against real sample libraries remain to be validated.

# opentools 0.2.0

Changes since opentools 0.1.2-beta (commit `27bff52`).

## Behavior changes

- **`touchbarcode`** detects BCL directories, run-level FASTQ files or directories, and per-tile FASTQ directories. For BCL input, it runs BCL Convert once, then streams the resulting FASTQ in a single pass and writes BGZF in batches. Existing FASTQ can be used directly. Extraction retains barcodes containing N, low-quality reads, and duplicate coordinates. BGZF output includes header and footer metadata, and htslib builds the standard `.tbi` index. FastQC runs in the background for run-level FASTQ.
- **`tilesmatch`** builds a temporary NMatcher from sampled reads and treats N as a wildcard on either side. The match rate is the number of distinct matching chip barcodes divided by the total number of records in the tile. The default workflow runs a coarse scan followed by a targeted scan. Use `--full` for a full scan. Tiles that meet the threshold are grouped by lane, surface, and four-neighbor adjacency. `--report minimal|full` controls report detail, and `--quiet` prints the tile IDs for the top-ranked block.
- **`makewhitelist`** replaces `dedupbarcode`. It writes all barcode-to-coordinate records, a whitelist of distinct barcode sequences, and `chip_info.tsv`. A barcode can map to multiple coordinates.
- **`barcode-index build`** and **`correctbarcode`** add reusable `OTBC10v2` indexes and N-aware correction for 2–32 bp barcodes. Correction accepts zero or one substitution. Candidates are ranked by fewer mismatches, then by more matching A/C/G/T positions. The command supports configurable ambiguity handling, a correction table, and edit counts. Rebuild existing `OTBC10v1` indexes from their whitelists.

## Fixes

- Report contextual errors for malformed FASTQ headers, short reads, missing requested tiles, noncontiguous records for the same tile, and decreasing y coordinates within a tile in run-level FASTQ. Reverse complementation converts unknown bases to N.
- Validate tile IDs against the Illumina S4 lane, surface, swath, and tile ranges. Deduplicate tile lists and read coordinate records across the full contig. Fix the `tilesmatch -q` option conflict.
- Fix the internal demultiplexer writing R1 records to the R2 output. FASTQ iteration borrows the reader buffer and copies only data that needs to outlive the record.
- Limit correction bitmaps to valid barcode positions so padding bits do not inflate support for 28 bp barcodes. Detect all-N barcodes at the full 32 bp width.

## Migration and known issues

- Pass FASTQ as the positional input to `touchbarcode` in place of `--from-fastq` or `--fastq-dir`. The previous quality and pattern filters have been removed. Barcode modes are `openst28bc`, `openst32bc`, and `custom`.
- In tests with BCL Convert 4.2.7, rerunning with `--force` in an existing output directory appended FASTQ data, and passing multiple separate values to `--tiles` produced output only for the first tile. This release uses the same argument passing. Use an empty directory for each BCL conversion and check the conversion report for multi-tile runs. Previously verified FASTQ can also be supplied directly.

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

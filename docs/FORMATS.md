# File formats

Treat a chip, a candidate report and a sample reference as separate artifacts.
Keep `chip_id` as text and Parquet spot and tile IDs as integers. Check the command exit code before
consuming output. Reuse directories freely. Replacing existing files requires `--force`. Do not parse human-readable progress.

## Upgrading to 1.0.0

The 1.x compatibility policy covers documented Rust CLI commands, preset TOML
and data formats. Readers should accept additional JSON keys and Parquet
metadata. Preserve the original FASTQ or BCL, presets, whitelist and tile
selection. Binary indexes are derived files. Their internal encoding may
change during 1.x. Incompatible versions are rejected with a rebuild hint.

| Input | Action |
| --- | --- |
| 0.2.0 or a chip without a v4 manifest | Rebuild from the original reads with `build-chip` in a new directory. Repeat matching and reference export using the new chip ID. |
| rc.1 | Keep the v4 chip and OTBC10v6 barcode index. Replace older tile indexes using the same chip. |
| rc.2 | Keep v4 chips, OTTILE03, OTBC10v6, existing references and candidate reports. No format migration is needed. |
| Old candidate JSON | Verify the chip ID and candidate before use. Reports predating 1.0.0 may omit the version and parameters. |
| Missing or incompatible index | Follow the relevant rebuild procedure below. Do not mix files from different chips or regions. |

### Rebuilding indexes

- **Chip coordinates.** Keep `barcodes.txt.gz.tbi` beside its matching BGZF table.
  If either is lost or damaged, restore the matching chip directory from backup
  or run `build-chip` again from the original reads. A new chip ID requires new matches.
- **Tile lookup.** `tiles.index` is optional. With no index, `tilesmatch` scans through
  Tabix. Use `--full` to bypass an incompatible index for a full scan. Rebuild
  the index beside the original chip, allowing space for the old and new files
  and sorting scratch space.
- **Barcode correction.** Rebuild an external whitelist index with the original whitelist
  and correction preset. For a spatial reference, repeat the original selection
  with the same chip and library preset. This replaces both the coordinates and
  the index. Verify the selection first. Use a new output directory if unsure.
  A successful `--no-index --force` replacement removes the previous reference index.

```sh
# Tile lookup
opentools build-tile-index -I chip --force
# Correction from an external whitelist
opentools build-index -w whitelist.txt --preset openst32bc -o barcode.index --force
# Correction and coordinates from an existing chip and candidate
opentools build-reference -I chip --matches matches.json --candidate-id 1 --preset openst32bc -o sample --force
```

For direct tile selection reuse the original `--tile-list` instead of the
candidate arguments. Reuse explicit prefix or preset overrides where applicable.

## Chip directory

| File | Contract |
| --- | --- |
| `chip.json` | Required v4 manifest. Check `version`, `chip_id`, `chip_type`, `columns`, `barcode_length`, `barcode_pos`, `spot_id_encoding`, `tiles`, `n_tiles` and `n_spots`. |
| `barcodes.txt.gz` | Headerless BGZF, tab-separated. Each row contains the tile name, raw X, raw Y and barcode in that order. |
| `barcodes.txt.gz.tbi` | Tabix index for that exact table. Keep the manifest, data and index in the same directory. |
| `barcode_stats.tsv` | Illumina S4 only. Build summary with record count, tile count, barcode length and completion time. |
| `tiles.index` | Optional reverse lookup from barcode to chip tiles. OTTILE03 stores 4092 payload bytes per full block followed by a 4-byte little-endian CRC32. The last block is unpadded. Queries verify the blocks they read. Rebuild older tile indexes. Rebuild after replacing the chip. |

The manifest calls the first field `tile_id`. Treat it as a **text lookup
key** in the BGZF table. The keys of the manifest's `tiles` object are
decimal numeric IDs serialized as strings. Use the entry's `name` for Tabix
and `label` for the region label. For example, S4 name 11101 has lane 1
and label 1101. GeneMind name R001C045 maps to numeric ID 1045.
Custom uses row × 1000 + column. S4 includes the lane in its numeric ID.

Raw X and Y each range from 0 through 4,194,303. A tile must not have
duplicate XY pairs. Each chip has a fixed barcode width of 2–64 bases.
Do not apply offsets during chip table import. Local S4 and Custom offsets
are recorded per tile. GeneMind coordinates are already global.

Use the chip directory or the BGZF path as `--reference`. Without
`tiles.index`, matching scans the eligible tiles. An incompatible index
raises an error. Use `--full` to bypass the index for a full Tabix scan.
It conflicts with `--tile-list`.

## Candidate JSON

Use `tilesmatch -o matches.json` for a file or `--json` for stdout. Missing parent directories are created. Use `--force` to replace a previous report, including when no candidates pass.
The human-readable report and `--quiet` output are unsuitable as
`build-reference --matches` input.

| Key | Meaning |
| --- | --- |
| `chip_id`, `chip_type` | Identity of the source chip. Reject a report from a different chip. |
| `sample` | Single path string or an object keyed by the used read sources. |
| `sample_barcode_pos` | One position string or an ordered array of position strings. Preserve array order. |
| `opentools_version` | CLI version that generated this report (added in 1.0.0). |
| `parameters` | Effective `num_barcode` (0 means all), `threshold` and `min_block_tiles`. `search_mode` is `index` or `scan`. `full` records explicit `--full`. `tile_list` is the sorted set of requested labels or null for unrestricted search. Older reports omit this object. |
| `sampled` | Number of distinct sampled library barcodes. The default is 100,000. A positive request must be met in full. Zero requests the whole stream. |
| `scores[]` | Per tile, `tile`, `geometry`, `matched`, `total`, `ratio`. |
| `candidates[]` | Ranked regions with one-based `candidate_id`, `tiles`, `lane`, `surface`, `n_tiles`, `matched`, `avg_matched`, `avg_ratio` and display `grid`. |

For each tile, count distinct matching chip barcodes and divide by all
records on that tile. Discard all-N sample barcodes before counting distinct sequences. Partial N wildcards apply on either side. Every passing tile needs a hit, even at zero cutoff. The inclusive cutoff defaults to N / 1,000,000,000 (0.0001 for 100,000) for positive N and 0.1 for `-n 0`. Four-neighbor connected blocks require at least
four passing tiles by default. The block ratio is the arithmetic mean of
the per-tile ratios. For example, three tiles scoring 1 and a fourth
scoring 0.5 produce 0.875. Rank by total hits, mean hits, mean ratio and
tile count, descending, then smallest tile ID ascending. An empty
candidate list is a valid search result. Stop before building a reference.

## Sample reference directory

`build-reference` writes `coordinates.parquet` and, unless `--no-index`
is selected, `barcode.index`. The sample directory may already exist.
Use `--force` to replace existing results. When `--no-index --force` replaces
existing coordinates, it removes the old reference index on success.
An index without a previous coordinates file is left alone. Require one lane and a single S4 surface per
region. The `--matches` and `--candidate-id` pair is mutually exclusive
with `--tile-list`. Direct tile selection leaves `sample_fastq`,
`sample_barcode_pos` and `candidate_id` null. Never infer sample orientation
from the chip barcode.

### Parquet projection

Rows represent physical spots. A barcode can occur on multiple rows.
All six fields are required. The writer uses Zstandard level 3.

| Column | Logical type | Meaning |
| --- | --- | --- |
| `spot_id` | UInt64 | Encoded tile and raw XY. Scope by chip_id for cross-chip joins. |
| `tile_id` | UInt32 | Numeric tile identifier. |
| `barcode` | UTF-8 | Chip barcode used for joins to corrected sample barcodes. |
| `x_pos`, `y_pos` | Float64 | Physical coordinates in µm after offsets and calibration. |
| `n_coordinates` | UInt32 | Number of spots for this barcode across the selected reference before sample filtering. |

The consumer decides whether to discard or duplicate multi-position
counts. Keep sample QC, UMI deduplication, tissue selection, binning and
matrix row IDs outside this table.

### Footer and grouping

Read the UTF-8 JSON value at `opentools.reference` in the Parquet key-value
metadata. `build-reference --json` prints the same object. Check
`version = 1`, `coordinate_schema = "six_columns_v1"`, `unit = "um"`
and the physical schema. Older references can share the metadata version.
Check the encoding before attempting to decode an ID.

- `partition = "crc32"` and `parts = 128`. Hash the stored barcode bytes with standard CRC32 and take the result modulo 128. Use the decimal bucket number as a **string key** in `groups`. Its value is the zero-based row group index. Missing buckets are empty. A bucket number is not necessarily its row group index.
- Each group sorts by barcode and unsigned spot ID. Compare the full barcode after selecting a group. For bulk joins read each needed group once.
- `n_spots` counts rows. `n_barcodes` counts distinct barcodes. `n_barcodes_with_n` counts distinct barcodes containing N. `n_multi_barcodes` counts repeated barcodes. `n_multi_spots` includes every row belonging to those barcodes.
- `lane` is shared by the region. Here `tiles` is keyed by **label**, unlike the chip manifest. Invert its `tile_id` values for numeric lookup. Each entry stores `reads`, raw `bounds` in xmin, ymin, xmax, ymax order and the effective `dx`, `dy`.
- `barcode_pos` describes chip extraction. Use `sample_barcode_pos` for sample extraction. The metadata does not define sample UMI or payload intervals. Retain the exact library preset separately.
- `index_layout` describes the correction backend when indexed. A null `prefix_len` can indicate automatic layout and does not imply a missing index.

### Restore the omitted fields

Only apply this calculation for `spot_id_encoding = "tile20_x22_y22"`.
Use unsigned integer operations. Do not cast IDs to floating point.
The calculation below uses axis order X, Y.

```text
tile_id = spot_id >> 44
x_raw = (spot_id >> 22) & 0x3fffff
y_raw = spot_id & 0x3fffff
global = [x_raw + tile.dx, y_raw + tile.dy]
position = (global - transform.origin) / transform.scale
stored = round_ties_even(position * 100000) / 100000
```

Use the original Float64 operation order. `transform.origin` and
`transform.scale` each have two values. A global chip has zero offsets.
The original CSV is unnecessary. The stored physical columns are ready
to use directly. Applying offsets or dividing by scale again corrupts them.

## Correction index, text input and output

`barcode.index` starts with the eight ASCII bytes `OTBC10v6`. It is
distinct from both `tiles.index` and Tabix. Use the CLI to load and validate
the complete file, including CRC32. Rebuild earlier formats. The whitelist
contains one barcode per first whitespace-delimited field, with an optional
count that does not affect correction. All barcodes must have one width in
2–32 bp. Blank lines, comments starting with # and barcode or cell_bc
headers are skipped. Duplicate sequences collapse to a single entry. Both text readers normalize lowercase A, C, G, T and N to uppercase.

Omit `--prefix-len` to let the builder choose the layout. An explicit value
forces a dense directory and must be between 1 and 12 and at most half the
barcode width. A fixed value of 10 excludes widths below 20. An index build
and a query may use a correction-only preset. See the correction policy in the argument parser documentation.

`correctbarcode` takes the first field of each parsed query and writes TSV
columns `barcode`, `match`, `edit` in input order. `--no-header` removes
the header. An exact hit is `=`. The codes S, I and D carry a one-based
position and base, for example `S4>T`. Unresolved ties produce `*\tA`,
other rejections `*\tX`. `--stats-out` writes `edit` and `n`.
The query reader processes batches. Discard stdout if the command fails
after emitting partial results.

## Tagged FASTQ and QC tables

`demux` writes only accepted templates. The FASTQ header contains
`CB:Z:` for the corrected barcode and, when a UMI is configured, `UR:Z:`
and `UY:Z:` for UMI bases and quality. Output sequences are selected by
`sample.seq1` and `sample.seq2` from the original templates. A second output
requires R2. Without explicit slicing the outputs default to full R1 and R2.

- `--stats` produces tab-separated `metric` and `value`. Count a pair once. Check that `input_templates = output_templates + discarded_templates`. Rejection counters are `no_match`, `ambiguous`, `invalid_length`, `umi_contains_n` and `umi_homopolymer`.
- `barcode_exact` and `barcode_corrected` count successful correction before UMI filtering and final slicing. For output yield use `output_templates`. Segment QC includes bases, Q30 bases, Ns and Phred sums.
- `--cycle-stats` writes `mate`, `cycle`, `bases`, `q30`, `n`, `phred_sum` for original inputs. Mate values are R1, R2, I1 and I2. Cycles start at 1.

## Implementation details for diagnostics

The current tile index chooses a prefix width, N window and tile ordinal
width from the chip metadata. Only OTTILE03 is accepted. Run
`opentools build-tile-index -I chip --force`, or use `tilesmatch --full` to bypass it.

Both correction builders plan from unique barcodes in ASCII order.
The automatic layout can use a direct bitmap, split hash or dense prefix
directory. The OTBC10v6 header records the signature, width, dense prefix
width (zero otherwise), count, backend, N policy, auxiliary hash flag and
dense radix. The trailing CRC32 covers the header after the signature and
the payload. The reader processes up to 65,536 valid queries per batch.
Malformed records, invalid bases and incorrect widths are input errors.
Use the query file's original ordering when assigning results back to reads.

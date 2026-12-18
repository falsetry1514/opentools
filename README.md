# OpenTools Rust CLI

Install this release candidate with `cargo install opentools --version "=1.0.0-rc.1" --locked`.
See the [migration guide](CHANGELOG.md) before upgrading from 0.2.0 and
[build prerequisites](docs/DEPENDENCIES.md) for native dependencies.

Build with `cargo build --release --locked`. The standalone executable is
`target/release/opentools`. No Python interpreter or external offset table is
required for the standard three-stage FASTQ workflow.

```sh
opentools build-chip --chip-preset illumina-s4 -1 chip.fq.gz -o chip
opentools tilesmatch -I chip/barcodes.txt.gz -1 sample_R1.fq.gz -o matches.json
opentools build-reference -I chip/barcodes.txt.gz --matches matches.json --candidate-id 1 -o sample
```

GeneMind, Custom and Illumina S4 default to openst32bc. The chip barcode is
read1:-:0-32 and the sample barcode is read1:+:0-32. Override with
`--preset layout.toml`. Supply an S4 BCL run with RunInfo.xml via `--bcl RUN_DIR`. Pass FASTQ files directly. BCL conversion
requires bcl-convert or Docker. All chip tables have four columns (tile_id, x_raw, y_raw, barcode).
Reference export applies the offsets in chip.json once. For any chip, optionally run
`opentools build-tile-index -I chip --memory 8G -@ 16` after chip construction.
This creates tiles.index for v4 chips with 2–64 bp barcodes. The index stores
its prefix length, N window length and tile ordinal width. These are selected
from the manifest's spot count, barcode length and tile count. The existing
OTTILE01 S4 indexes remain readable. Allow 12, 16 or 28 scratch bytes per spot
under --temp-dir (default system temp), as printed at startup. The memory
budget limits the sorting buffer. Other buffers are additional.
With no tiles.index, tilesmatch scans all eligible tiles using Tabix.
The --tile-list option restricts either search to the requested tile IDs or
labels. Use --full to force Tabix over the whole chip. An index mismatch
is an error.

Always supply --chip-preset illumina-s4, genemind or a hardware TOML at build time.
The library preset defines barcode positions independently. For Lane01:R12C34
with tile-local coordinates, use this hardware TOML:

```toml
[chip]
type = "custom"
lane_pattern = "Lane[0-9]+"
tile_pattern = "R(?P<row>[0-9]{2})C(?P<col>[0-9]{2})"
offsets = "offsets.csv"
width_um = 7500
height_um = 5500
```

CSV columns are puck_id,x_offset,y_offset. Use one row per tile, e.g.
`tile_R12C34,100.5,-20`. Omit offsets for global Custom coordinates.
Custom stores raw XY, saves offsets in chip.json and fits using whole-chip global bounds.

The streaming and sorted writers build the Tabix index while writing BGZF.
Keep chip.json, barcodes.txt.gz and barcodes.txt.gz.tbi together. The BGZF
contains data rows only. Column names and chip settings are stored in chip.json.
Use either the directory or barcodes.txt.gz for -I. Both downstream commands require
the adjacent v4 chip.json. Only build-chip accepts --chip-preset.
Each tile must have unique raw XY pairs. Both coordinates must fit in 22 unsigned bits.
The reference stores a uint64 spot_id encoded as (numeric_tile_id << 44) | (x_raw << 22) | y_raw.
Rebuild or migrate older tables before using them. Use --full to bypass the reverse index.
Inspect the ranked candidates before choosing a one-based candidate ID.

For a known region, replace both candidate arguments with `--tile-list 11101 11102`
or GeneMind labels such as `--tile-list R001C045 R001C046`.
The output contains only barcode.index and coordinates.parquet. The Parquet key `opentools.reference` stores JSON
statistics, tile bounds and row group metadata. Use --json to print it.
Each distinct barcode enters the index once, even when it covers multiple spots.
Use --no-index for coordinate-only export.
GeneMind divides both global axes by 3.7 raw units per micrometer by default.
S4 defaults to 26.5. Set scale_factor under [chip] in the hardware TOML
to change either platform's scale. Custom uses paired width_um and height_um.

## External whitelist

```sh
opentools build-index --whitelist whitelist.txt.gz --output barcode.index
opentools correctbarcode --index barcode.index -i queries.txt -o corrected.tsv
```

The first barcode sets the width (2–32 bp). All other barcodes must match it.
Both build-index and build-reference write OTBC10v6. Readers accept only OTBC10v6. Rebuild older barcode indexes.
Both entry points plan the layout from unique barcodes in ASCII order.
The CLI sorts and deduplicates fixed-width bitplanes in place and ignores counts.
The public read_whitelist API retains merged, saturating counts. Reference export
closes the Parquet file with planned metadata before building the index.

The header stores the magic, width, dense prefix width (zero otherwise), count,
backend tag, N policy flag, auxiliary hash flag and dense radix. The last four
bytes store CRC32 over the header after the magic and the payload.
The planner in src/index/barcode/layout.rs selects a direct bitmap, split
hash or dense prefix directory. --prefix-len forces dense storage. Ties use
prefer-concrete or unique. Presets specifying first must be updated.

correctbarcode reuses the query and result buffers for batches of up to 65,536
valid rows. It preserves row order and counts across batches. Check the exit
status when using stdout because a late input error can follow earlier output.

## FASTQ sources

Use -1/--read1, -2/--read2, --index1 and --index2. For build-chip use
-1 for R1 FASTQ or --bcl for an S4 BCL run (R1 only, exclusive with FASTQ options). For tilesmatch -R is an alias for -1.
Both default to openst32bc regardless of chip width. Explicitly select
--preset openst28bc for a 28 bp OpenST layout. Chip barcode accepts a single position or a list. Repeat --chip-barcode to concatenate oriented segments across synchronized sources (2–64 bp total). Both OpenST layouts work across platforms. Custom sample segments are
oriented separately and concatenated in sample.barcode array order before deduplication.
Read IDs and counts are checked through the sampled records. Use -n 0
for the entire stream. Single-source results keep the sample path string.
Multiple sources use a JSON object and multiple positions use an ordered array.

```sh
opentools tilesmatch -I chip -1 R1.fq -2 R2.fq --preset split.toml
```

correctbarcode writes one barcode/match/edit row for every parsed query.
Unresolved ties are * and A, other rejections are * and X. File outputs
must be new. Use --no-header to skip the TSV header.

## Experiment presets

Pass --preset with a built-in name, installed name or TOML path. Use
opentools preset list/show/add/edit/import/export/remove to manage named presets.
Built-ins are compiled from presets/chip and presets/library. Each user preset
occupies one TOML under ~/.config/opentools/presets/chip or library.
Use `opentools preset add library rna --from openst32bc -u read2:+:0-9`
to derive an independent copy. Repeated -b or -u replaces the corresponding
array in argument order. Use `opentools preset import split.toml` for an existing file.

Example split.toml:

```toml
name = "split"
[chip]
barcode = "read1:-:0-32"
[sample]
barcode = ["read2:-:0-16", "read1:+:8-24"]
[correction]
whitelist_n = "auto"
algorithm = "substitution"
ambiguous = "prefer-concrete"
```

whitelist_n accepts auto, allow (force N-aware) and reject. Omitted query_n
defaults to mismatch on concrete indexes and wildcard on N-aware indexes.
Explicit reject discards N queries. All-N queries never match. exact allows
zero errors, substitution allows one, and edit adds a single fixed-width
shift on concrete indexes and N-free queries. Insertion into the query
truncates its last base. Deletion pads from the reference tail. UMI and
sequence intervals stay fixed. No posterior probability is computed.

## Tile matching diagnostics

Set `OPENTOOLS_TILESMATCH_TIMING=1` to log stage durations in seconds to stderr.
The scan timings include Tabix access, BGZF decoding, row parsing, matching
and deduplication. Each Tabix worker reuses a reader and a hit set.
N is a wildcard on either side. Within a tile, count each distinct matching
chip barcode once and divide by the total row count. The correction preset
does not change these rules.

The six coordinate columns are spot_id, tile_id, barcode, x_pos, y_pos and n_coordinates.
The opentools.reference footer identifies six_columns_v1. Its tiles map preserves label,
tile_id and effective dx/dy. Apply (raw + offset - transform.origin) / transform.scale
per axis and round ties to even at five decimal places. Each CRC32 partition buffers
at most 32 KiB of records before spilling to an anonymous staging file. Sorting still
requires memory for the largest partition, plus the unique barcode collection when indexed.

## FASTQ tagging

For a sample with barcode in R1 and payload in R2, supply a library preset
that sets `sample.seq1 = "read2:+:0-end"` and defines `sample.barcode`.
Add `sample.umi` if needed. Then run

```sh
opentools demux -1 R1.fq.gz -2 R2.fq.gz --preset sample.toml \
  --barcode-index sample/barcode.index -o tagged.fq.gz --stats stats.tsv
```

Inspect `opentools demux --help` for paired output, cycle statistics and UMI filters.

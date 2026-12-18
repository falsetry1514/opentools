## CLI compatibility

Within 1.x, scripts can rely on the documented command names, option meanings,
preset keys and machine-readable outputs. Additional optional flags and fields
may appear. Use long names and read JSON or TSV for automation. Progress,
terminal maps, help wording and diagnostics can change. Check exit status.
Use `opentools --version` and retain the command and presets for each run.
Pin explicit sampling and correction settings when comparing results.

Update scripts that use pre-1.0 aliases. The following options were removed.

| Command | Removed | Replacement |
| --- | --- | --- |
| `demux` | --r1, --r2 | --read1, --read2 |
| demux | --out1, --out2 | --output, --paired-output |
| demux | --index | --barcode-index |
| demux | -j | --cores |
| build-chip | --tiles | --tile-list |
| tilesmatch | --barcode-file | --reference |
| build-chip, tilesmatch | --threads | --cores |

The index input for correctbarcode remains --index.

The rc.2 defaults correspond to `tilesmatch -n 10000 --threshold 0.00001`
when at least 10,000 distinct usable barcodes are available. For fewer, use
`-n 0 --threshold 0.00001` to process all available barcodes with that cutoff.
The 1.0.0 default cutoff for `-n 0` alone is 0.1.

## Input and preset rules

- `--chip-preset` is mandatory on `build-chip`. It accepts a built-in chip, a saved name or a path. Later commands read the v4 manifest. There is no chip autodetection.
- `--preset` specifies the library. The default is `openst32bc`, independent of chip width. Select `openst28bc` explicitly on both sides for the 28 bp layout. The 32 bp intervals are `0-32` and the 28 bp intervals are `2-30`. Chip orientation is minus and sample orientation is plus for both.
- Use `-1`, `-2`, `--index1` and `--index2` for named FASTQ sources. Supply files, one per source. For S4, `build-chip --bcl RUN_DIR` replaces all FASTQ inputs and supports R1 only. Build and search reject unused or missing sources. Demux always requires R1. The short option `-I` means chip reference on spatial commands and index-read 2 on demux. Prefer long options in scripts.
- Positions use `source:strand:start-end` with zero-based, end-exclusive offsets in the original read. The literal end in `read2:+:9-end` resolves per record. Minus reverses quality order and reverse-complements bases. Orient each fragment first, then concatenate in TOML order. Match read IDs and record counts across inputs. Sampling verifies the consumed prefix only.
- Per-user names live under `~/.config/opentools/presets/{chip,library}` by default. Built-ins are read-only. Use a new name with `--from` to derive a preset. Explicit repeated segments replace the inherited list. Use paths to pin configurations in a reproducible run.

### Output paths

Result commands create missing parent directories and accept existing directories.
Add `--force` to replace regular output files, including a `tilesmatch` report.
Input files, duplicate destinations and symbolic links at file targets are rejected.
Files are staged before publication. On a reported failure the writer attempts to
restore previous files. Multiple paths are committed sequentially. Avoid concurrent
writers, wait for command completion and allow room for old and new files.
Standard output cannot be rolled back.

- `build-chip --force` removes the old `tiles.index` on success. Rebuild it with `build-tile-index` if needed.
- Replacing an S4 chip with another platform removes the old S4 statistics file.
- `build-reference --no-index --force` removes the old `barcode.index` when replacing existing coordinates.
- `preset export --all --force` replaces the exported TOML set and preserves unrelated files.
- `preset import FILE --force` updates a user preset of the same name and type. Built-ins are read-only.

### Selecting a reference region

Use `--matches matches.json --candidate-id 1` for the first ranked block or
`--tile-list` for direct selection. Direct selection omits sample positions.
For 33–64 bp, use `--no-index`. This excludes `--preset` and `--prefix-len`.

### Chip example

For a header containing `Lane01:R12C34` and tile-local XY, save the following as `hardware.toml`.

```toml
[chip]
type = "custom"
lane_pattern = "Lane[0-9]+"
tile_pattern = "R(?P<row>[0-9]{2})C(?P<col>[0-9]{2})"
offsets = "offsets.csv"
width_um = 7500
height_um = 5500
```

The CSV starts with `puck_id,x_offset,y_offset`. Example row
`tile_R12C34,100.5,-20`. Omit offsets for global XY. Custom fits both
dimensions against the whole chip. A zero span cannot be calibrated.
For Illumina S4 and GeneMind the default raw units per µm are 26.5 and 3.7,
respectively. Set `scale_factor` in the hardware TOML to override the default.
GeneMind coordinates are global and reject offsets.

### Library example

This layout constructs 32 bases on each side from two 16 bp fragments.
For chip construction supply R1 and I1. For tile matching supply R1 and R2.
The optional UMI occupies bases 16 through 21 of R2, using zero-based offsets.

```toml
name = "split"
[chip]
barcode = ["read1:-:0-16", "index1:+:0-16"]
[sample]
barcode = ["read2:-:0-16", "read1:+:8-24"]
umi = ["read2:+:16-22"]
seq1 = "read2:+:22-end"
[correction]
whitelist_n = "auto"
algorithm = "substitution"
ambiguous = "prefer-concrete"
```

### Correction policy

A file containing just `[correction]` is sufficient for `build-index`
and `correctbarcode`. Both index builders read `whitelist_n`. The index
itself determines the N policy at query time. Rebuilding is necessary
to change its type.

| Setting | Accepted values | Effect |
| --- | --- | --- |
| `whitelist_n` | `auto` (default), `allow`, `reject` | Detect N in unique barcodes, force an N-aware index, or reject N at build time |
| `query_n` | `mismatch`, `wildcard`, `reject` | Omit for mismatch on concrete indexes and wildcard on N-aware indexes. All-N queries never match. |
| `algorithm` | `exact`, `substitution` (default), `edit` | Zero errors, up to one substitution, or also one fixed-width shift |
| `ambiguous` | `prefer-concrete` (default), `unique` | Resolve a tie by preference or require a unique best match |

Edit requires a concrete index. A query containing N cannot use a shift.
An insertion or deletion uses the same extracted width, truncating or
padding the end. UMI and output positions stay fixed. Tile matching has
its own bilateral N wildcard rule regardless of correction settings. Entirely N sample barcodes do not count toward the sampling limit. Each passing tile must have a hit even with `--threshold 0`.

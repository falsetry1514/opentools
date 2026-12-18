# Barcode matching and spatial coordinates

## Tile matching

Sample segments are oriented and concatenated in preset order. Skip all-N
barcodes before collecting distinct samples. All chips require 100,000 distinct
usable barcodes by default. A positive `-n N` requires exactly N distinct
barcodes and sets the cutoff to N / 1,000,000,000. If the input ends early,
the search fails before scoring. With `-n 0`, use all distinct usable barcodes
and a cutoff of 0.1. Empty and all-N inputs fail. An explicit `--threshold`
overrides the cutoff without changing the sample requirement. Above one billion, an explicit cutoff is required.
A passing tile must have at least one hit and a ratio at or above the cutoff.
A tile scores
one hit per distinct matching chip barcode divided by the total number of
records in the tile. N on either side acts as a wildcard. Correction presets
do not change tile matching. A full scan can be requested with `--full`.

## Correction

Use a fixed length of 2–32 bases for the correction index. Duplicate whitelist
sequences collapse to a single entry. Optional counts do not change scoring.
The default algorithm permits one substitution. Exact mode allows zero errors.
Edit mode also considers a single shift at a fixed read width, with terminal
padding or truncation. It requires a concrete index and excludes shifted
matches for queries containing N.

With automatic N detection, a whitelist containing N selects an N-aware
index. Query N then defaults to a wildcard. Otherwise it defaults to a
mismatch. An all-N query is rejected. For substitution scoring, candidates
with fewer mismatches win, followed by more concrete matching positions.
The ambiguity policy selects a preferred concrete candidate or requires
a unique best match. See the correction section of the library TOML preset.

## Coordinates

Each spot appears once, including spots with repeated barcodes.
The reference groups by CRC32(barcode) modulo 128, then sorts by barcode
and unsigned spot ID. The grouping map in the footer skips empty buckets.
The low 22 bits of spot_id are raw Y, the next 22 are raw X and the upper
20 are the numeric tile ID. Retain chip_id for cross-chip joins.

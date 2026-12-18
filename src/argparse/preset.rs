// ------------------
// 1. std
// ------------------
use std::path::PathBuf;

// ------------------
// 2. external crates
// ------------------
use clap::{Args, Subcommand};

// ------------------
// 3. inner crate
// ------------------
// (none)

#[derive(Subcommand)]
pub enum PresetAction {
    /// List names, types, origins and descriptions.
    List,
    /// Print TOML by name or file path.
    Show { preset: String },
    /// Create a chip or library preset. Use --from to copy an existing preset.
    #[command(subcommand)]
    Add(Add),
    /// Validate and install a named TOML file. Built-ins are read-only.
    Import {
        file: PathBuf,
        /// Replace a user preset of the same name and type.
        #[arg(long)]
        force: bool,
    },
    /// Edit a user preset and validate before saving. Uses VISUAL, EDITOR, nano or vi in order.
    Edit { name: String },
    /// Export a TOML file or all presets. Missing directories are created.
    Export {
        /// Replace existing exported files only after preparing the whole set.
        #[arg(long)]
        force: bool,
        #[arg(required_unless_present = "all", conflicts_with = "all")]
        name: Option<String>,
        #[arg(long)]
        all: bool,
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Remove a user preset. Built-ins are read-only.
    Remove { name: String },
}

#[derive(Subcommand)]
pub enum Add {
    /// Define chip type and geometry.
    Chip(ChipArgs),
    /// Define barcode extraction, UMI, sequence and correction rules.
    Library(LibraryArgs),
}

#[derive(Args)]
pub struct Identity {
    /// New unique name (letters, digits, dash or underscore).
    pub name: String,
    /// Copy a name or TOML path of the same type before applying overrides.
    #[arg(long)]
    pub from: Option<String>,
    /// Description shown by preset list.
    #[arg(long)]
    pub description: Option<String>,
}

#[derive(Args)]
#[command(after_long_help = r#"Examples
  opentools preset add chip calibrated --from illumina-s4 --scale-factor 26.5
  opentools preset add chip slide --type custom --lane-pattern 'Lane[0-9]+' \
    --tile-pattern 'R(?P<row>[0-9]+)C(?P<col>[0-9]+)' --width-um 7500 --height-um 5500

The patterns match Lane01:R12C34. For tile-local coordinates, supply
--offsets with a CSV header puck_id,x_offset,y_offset and rows such as
tile_R12C34,100.5,-20."#)]
pub struct ChipArgs {
    #[command(flatten)]
    pub id: Identity,
    /// Hardware type. Required unless copying an existing chip preset.
    #[arg(long="type",value_parser=["illumina-s4","genemind","custom"],required_unless_present="from")]
    pub platform: Option<String>,
    /// Custom lane regex, e.g. Lane[0-9]+.
    #[arg(long)]
    pub lane_pattern: Option<String>,
    /// Custom tile regex with named row and col captures. See the R12C34 example below.
    #[arg(long)]
    pub tile_pattern: Option<String>,
    /// S4 or Custom CSV with puck_id,x_offset,y_offset.
    #[arg(long)]
    pub offsets: Option<String>,
    /// Raw units per micrometer (S4 26.5, GeneMind 3.7).
    #[arg(long)]
    pub scale_factor: Option<f64>,
    /// Custom width in micrometers, paired with height.
    #[arg(long)]
    pub width_um: Option<f64>,
    /// Custom height in micrometers, paired with width.
    #[arg(long)]
    pub height_um: Option<f64>,
}

#[derive(Args)]
#[command(after_long_help = r#"Examples
  opentools preset add library rna --from openst32bc -u read2:+:0-9 --seq1 read2:+:9-end
  opentools preset add library split --from openst32bc \
    -b read2:-:0-16 -b read1:+:8-24

Positions are zero-based and exclude the end. The split example joins
16 reverse-complemented bases from R2 to 16 forward bases from R1.
Supply both -1 and -2 to tilesmatch for that layout."#)]
pub struct LibraryArgs {
    #[command(flatten)]
    pub id: Identity,
    /// Chip position, repeat in concatenation order, e.g. read1:-:0-32 (zero-based, end exclusive).
    #[arg(long)]
    pub chip_barcode: Vec<String>,
    /// Sample position, e.g. read1:+:0-32. Repeat in concatenation order to replace all inherited segments.
    #[arg(short = 'b', long)]
    pub barcode: Vec<String>,
    /// UMI position. Repeat in concatenation order to replace all inherited segments.
    #[arg(short = 'u', long)]
    pub umi: Vec<String>,
    /// First output sequence, e.g. read1:+:10-end.
    #[arg(long)]
    pub seq1: Option<String>,
    /// Second output sequence, e.g. read2:+:0-end.
    #[arg(long)]
    pub seq2: Option<String>,
    /// Default substitution allows one mismatch. Edit also allows one fixed-width shift on a concrete index.
    #[arg(long,value_parser=["exact","substitution","edit"])]
    pub algorithm: Option<String>,
    /// At build time, auto detects N, allow forces an N-aware index and reject fails on N.
    #[arg(long,value_parser=["auto","allow","reject"])]
    pub whitelist_n: Option<String>,
    /// When omitted, use mismatch on concrete indexes and wildcard on N-aware indexes.
    #[arg(long,value_parser=["mismatch","wildcard","reject"])]
    pub query_n: Option<String>,
    /// Resolve ties by preference (default) or require a unique best match.
    #[arg(long,value_parser=["prefer-concrete","unique"])]
    pub ambiguous: Option<String>,
}

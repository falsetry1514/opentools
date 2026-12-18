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
    /// Validate and install a named TOML file without overwriting.
    Import { file: PathBuf },
    /// Edit a user preset using VISUAL or EDITOR and validate before saving.
    Edit { name: String },
    /// Export a single TOML or all presets into a new directory.
    Export {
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
    #[arg(long)]
    pub description: Option<String>,
}

#[derive(Args)]
pub struct ChipArgs {
    #[command(flatten)]
    pub id: Identity,
    #[arg(long="type",value_parser=["illumina-s4","genemind","custom"],required_unless_present="from")]
    pub platform: Option<String>,
    /// Custom lane regex, e.g. Lane[0-9]+.
    #[arg(long)]
    pub lane_pattern: Option<String>,
    /// Custom tile regex, e.g. R(?P<row>[0-9]+)C(?P<col>[0-9]+).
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
    #[arg(long,value_parser=["exact","substitution","edit"])]
    pub algorithm: Option<String>,
    #[arg(long,value_parser=["auto","allow","reject"])]
    pub whitelist_n: Option<String>,
    #[arg(long,value_parser=["mismatch","wildcard","reject"])]
    pub query_n: Option<String>,
    #[arg(long,value_parser=["prefer-concrete","unique"])]
    pub ambiguous: Option<String>,
}

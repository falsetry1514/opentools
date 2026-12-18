// ------------------
// 1. std
// ------------------
use std::{
    collections::HashSet,
    fs::{self, File},
    path::{Path, PathBuf},
    process::Command,
};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::ResultBox;
use crate::utils::progress;
const R1: &str = "Undetermined_S0_R1_001.fastq.gz";
pub(super) fn convert(
    input: &Path,
    selected: Option<&HashSet<String>>,
    dest: &Path,
) -> ResultBox<PathBuf> {
    let run = input.canonicalize()?;
    let folder = dest.canonicalize()?.join("fastq");
    fs::create_dir(&folder)?;

    let native = std::env::var_os("PATH").is_some_and(|paths| {
        std::env::split_paths(&paths).any(|dir| dir.join("bcl-convert").is_file())
    });

    let mut cmd = if native {
        let mut cmd = Command::new("bcl-convert");
        cmd.arg("--bcl-input-directory")
            .arg(&run)
            .arg("--output-directory")
            .arg(&folder);
        cmd
    } else {
        let mut cmd = Command::new("docker");
        cmd.args(["run", "--rm", "-v"])
            .arg(format!("{}:/mnt/run:ro", run.display()))
            .arg("-v")
            .arg(format!("{}:/mnt/output", folder.display()))
            .args([
                "zymoresearch/bcl-convert",
                "--bcl-input-directory",
                "/mnt/run",
                "--output-directory",
                "/mnt/output",
            ]);
        cmd
    };

    cmd.args([
        "--no-sample-sheet",
        "true",
        "--no-lane-splitting",
        "true",
        "--force",
    ]);

    if let Some(selected) = selected {
        let mut tiles = selected.iter().collect::<Vec<_>>();
        tiles.sort();
        cmd.arg("--tiles");

        for key in tiles {
            cmd.arg(format!("s_{}_{}", &key[..1], &key[1..]));
        }
    }

    let log = File::create(dest.join("bcl-convert.log"))?;

    let bar = progress::stage("Convert BCL to FASTQ");
    let status = cmd
        .stdout(log.try_clone()?)
        .stderr(log)
        .status()
        .map_err(|e| format!("BCL input requires bcl-convert or Docker: {e}"))?;

    let file = folder.join(R1);

    if !status.success() || !file.is_file() {
        let text = fs::read(dest.join("bcl-convert.log"))?;
        return Err(format!(
            "BCL conversion failed or missing {R1}: {}",
            String::from_utf8_lossy(&text[text.len().saturating_sub(1500)..])
        )
        .into());
    }

    bar.finish();
    Ok(file)
}

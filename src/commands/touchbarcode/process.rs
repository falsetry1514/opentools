//! Subprocess handling for BCL conversion and FASTQC.

// ------------------
// 1. std
// ------------------
use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::InitTouchBarcodeArgs;
use crate::utils::error::AppError;

impl InitTouchBarcodeArgs {
    fn command_nonexists(&self, command: &str, hint: &str) -> Result<(), AppError> {
        Command::new(command)
            .arg("--version")
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .status()
            .map(|_| ())
            .map_err(|_| AppError::CommandNotFound {
                command: command.to_string(),
                hint: hint.to_string(),
            })
    }

    #[cfg(target_os = "macos")]
    fn docker_image_nonexists(&self, image: &str) -> Result<(), AppError> {
        Command::new("docker")
            .args(&["images", "-q", image])
            .output()
            .map(|output| {
                if !output.stdout.is_empty() {
                    Ok(())
                } else {
                    Err(AppError::CommandNotFound {
                        command: image.to_string(),
                        hint: "pull the image or run on Linux with bcl-convert installed"
                            .to_string(),
                    })
                }
            })?
    }

    /// Validate external commands.  BCL->FASTQ conversion tools are only required
    /// when at least one requested tile does not already have a cached FASTQ.
    pub(super) fn validate_command(&self, need_conversion: bool) -> Result<(), AppError> {
        if self.fastqc {
            self.command_nonexists("fastqc", "install FastQC or omit --fastqc (it is optional)")?;
        }
        if need_conversion {
            #[cfg(target_os = "linux")]
            self.command_nonexists(
                "bcl-convert",
                "install bcl-convert, or pass a run-level/per-tile FASTQ path as INPUT",
            )?;
            #[cfg(target_os = "macos")]
            {
                self.command_nonexists(
                    "docker",
                    "install Docker, or pass a run-level/per-tile FASTQ path as INPUT",
                )?;
                self.docker_image_nonexists("zymoresearch/bcl-convert")?;
            }
        }
        // `bgzip` and `tabix` are not needed: BGZF output and the .tbi index are
        // produced in-process by rust-htslib / htslib.
        Ok(())
    }

    fn run_command(
        &self,
        command: &str,
        args: &[&str],
        output_dir: &Path,
        tile_id: &str,
        error_msg: &str,
    ) -> Result<(), AppError> {
        fs::create_dir_all(output_dir)?;

        // open log file
        let log_path = output_dir.join("command_output.log");
        let mut log_file = fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .open(log_path)?;

        // run command
        let output = Command::new(command)
            .args(args)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .output()
            .map_err(|e| AppError::CommandError(format!("failed to start '{command}': {e}")))?;

        // record log
        for (stream_name, buf) in &[("stdout", &output.stdout), ("stderr", &output.stderr)] {
            writeln!(
                log_file,
                "{} {} in tile_id {}:\n{}",
                command,
                stream_name,
                tile_id,
                String::from_utf8_lossy(buf)
            )?;
        }

        // check status
        output
            .status
            .success()
            .then(|| ())
            .ok_or_else(|| AppError::CommandError(format!("{} in tile_id {}", error_msg, tile_id)))
    }

    /// Run one bcl-convert (or docker) for the whole run / selected tiles.
    /// The output is a single `Undetermined_S0_R1_001.fastq.gz`
    pub(super) fn convert_bcl_run(&self) -> Result<(), AppError> {
        let bcl_dir = self.bcl_dir().ok_or_else(|| {
            AppError::CommandError(
                "BCL conversion requested but input is not a BCL directory".to_string(),
            )
        })?;
        let fastq_path = self.single_fastq_path();

        // BCL input always starts from the BCL data and overwrites an existing
        // run-level FASTQ / per-tile cache.  This is intentional: passing a BCL
        // directory means the user wants a fresh conversion.
        fs::create_dir_all(&self.fastq_root)?;
        let logs_dir = self.output.join("logs/bcl_convert");
        let out_dir = self.fastq_root.display().to_string();
        let bcl_dir_s = bcl_dir.display().to_string();

        let mut args: Vec<String> = vec![
            "--bcl-input-directory".into(),
            bcl_dir_s.clone(),
            "--output-directory".into(),
            out_dir.clone(),
            "--no-sample-sheet".into(),
            "true".into(),
            "--no-lane-splitting".into(),
            "true".into(),
            "--force".into(),
        ];
        if let Some(tiles) = &self.tiles {
            args.push("--tiles".into());
            for tile in tiles {
                args.push(format!("s_{tile}"));
            }
        }

        #[cfg(target_os = "linux")]
        {
            let arg_refs: Vec<&str> = args.iter().map(|s| s.as_str()).collect();
            self.run_command(
                "bcl-convert",
                &arg_refs,
                &logs_dir,
                "run",
                "bcl-convert run failed",
            )?;
        }
        #[cfg(target_os = "macos")]
        {
            let mut docker_args: Vec<String> = vec![
                "run".into(),
                "--rm".into(),
                "-v".into(),
                format!("{}:/mnt/run", bcl_dir_s),
                "-v".into(),
                format!("{}:/mnt/output", out_dir),
                "zymoresearch/bcl-convert".into(),
                "--bcl-input-directory".into(),
                "/mnt/run".into(),
                "--output-directory".into(),
                "/mnt/output".into(),
            ];
            // Append bcl-convert options except the input/output paths already
            // rewritten for the container.
            let mut i = 0;
            while i < args.len() {
                if args[i] == "--bcl-input-directory" || args[i] == "--output-directory" {
                    i += 2;
                } else {
                    docker_args.push(args[i].clone());
                    i += 1;
                }
            }
            let arg_refs: Vec<&str> = docker_args.iter().map(|s| s.as_str()).collect();
            self.run_command("docker", &arg_refs, &logs_dir, "run", "Docker run failed")?;
        }
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        {
            return Err(AppError::UnsupportedOS);
        }

        if !fastq_path.is_file() {
            let mut found = Vec::new();
            if let Ok(entries) = fs::read_dir(&self.fastq_root) {
                for entry in entries.flatten() {
                    let name = entry.file_name().to_string_lossy().to_string();
                    if name.contains("Undetermined") && name.ends_with(".fastq.gz") {
                        found.push(name);
                    }
                }
            }
            return Err(AppError::CommandError(format!(
                "bcl-convert finished but {} was not created (found: {:?}); check the bcl-convert log under {}",
                fastq_path.display(),
                found,
                logs_dir.display()
            )));
        }

        Ok(())
    }

    /// Start FastQC in the background and return immediately.  The main
    /// touchbarcode extraction does not wait for it; stdout/stderr go to
    /// `<output>/logs/fastqc/fastqc.log`.
    pub(super) fn run_fastqc(&self, fastq: &Path) -> Result<(), AppError> {
        let out_dir = self.output.join("fastqc");
        let logs_dir = self.output.join("logs/fastqc");
        fs::create_dir_all(&out_dir)?;
        fs::create_dir_all(&logs_dir)?;
        let log_path = logs_dir.join("fastqc.log");
        let log = File::create(&log_path)?;
        let log_err = log.try_clone()?;
        let threads = self.cores.to_string();
        let out_s = out_dir.display().to_string();

        let child = Command::new("fastqc")
            .args(["-o", &out_s, "-t", &threads])
            .arg(fastq)
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(log_err))
            .spawn()
            .map_err(|e| AppError::CommandError(format!("failed to start fastqc: {e}")))?;

        println!(
            "FastQC started in background (pid {}); log: {}",
            child.id(),
            log_path.display()
        );
        Ok(())
    }
}

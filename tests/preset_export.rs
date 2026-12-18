// 1. std
use std::{fs, process::Command};
// 2. external crates
// (none)
// 3. inner crate
// (none)

#[test]
fn export_presets_creates_missing_parents() {
    let d = tempfile::tempdir().unwrap();
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_opentools"))
            .current_dir(d.path())
            .env("HOME", d.path())
            .env_remove("XDG_CONFIG_HOME")
            .args(["preset", "export", "--all", "-o", "./.opentools/preset"])
            .output()
            .unwrap()
    };
    assert!(run().status.success());
    let file = d.path().join(".opentools/preset/chip/genemind.toml");
    assert!(file.is_file());
    assert!(
        d.path()
            .join(".opentools/preset/library/openst32bc.toml")
            .is_file()
    );
    fs::write(&file, "keep").unwrap();
    assert!(!run().status.success());
    assert_eq!(fs::read_to_string(file).unwrap(), "keep");
}

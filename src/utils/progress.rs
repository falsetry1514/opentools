//! Build stages share one terminal display. Never scan an input to estimate its size.

// ------------------
// 1. std
// ------------------
use std::time::Duration;

// ------------------
// 2. external crates
// ------------------
use indicatif::{ProgressBar, ProgressDrawTarget, ProgressStyle};

// ------------------
// 3. inner crate
// ------------------
// (none)

fn start(label: &'static str, total: Option<u64>, template: &str) -> ProgressBar {
    // Python forwards stdout to the terminal and captures stderr for exceptions.
    let target = if std::env::var_os("OPENTOOLS_PROGRESS_STDOUT").is_some() {
        ProgressDrawTarget::stdout_with_hz(5)
    } else {
        ProgressDrawTarget::stderr_with_hz(5)
    };
    let bar = ProgressBar::with_draw_target(total, target);
    bar.set_style(
        ProgressStyle::with_template(template)
            .unwrap()
            .progress_chars("=> "),
    );
    bar.set_prefix(label);
    if !bar.is_hidden() {
        bar.enable_steady_tick(Duration::from_millis(250));
    }
    bar
}

pub(crate) fn stage(name: &'static str) -> ProgressBar {
    start(name, None, "{spinner:.green} {prefix} [{elapsed_precise}]")
}

pub(crate) fn bytes(name: &'static str, size: u64) -> ProgressBar {
    start(
        name,
        Some(size),
        "{prefix} [{elapsed_precise}] [{wide_bar:.cyan}] {percent}% {bytes}/{total_bytes} ETA {eta} {msg}",
    )
}

pub(crate) fn sorting(count: u64) -> ProgressBar {
    start(
        "Sort / BGZF + TBI",
        Some(count),
        "{prefix} [{elapsed_precise}] [{wide_bar:.cyan}] {percent}% {human_pos}/{human_len} spots ETA {eta}",
    )
}

pub(crate) fn search(name: &'static str, count: usize, quiet: bool) -> ProgressBar {
    if quiet || count == 0 {
        return ProgressBar::hidden();
    }
    start(
        name,
        Some(count as u64),
        "{prefix} [{elapsed_precise}] [{wide_bar:.cyan}] {percent}% {human_pos}/{human_len} ETA {eta}",
    )
}

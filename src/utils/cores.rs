// ------------------
// 1. std
// ------------------
// (none)

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
// (none)

/// Resolve the worker count used by all subcommands.
///
/// Default: available parallelism minus 2, at least 1.
/// An explicit request is capped at that upper bound and at least 1.
pub fn resolve_cores(requested: Option<usize>) -> usize {
    let upper = std::thread::available_parallelism()
        .map(|n| n.get())
        .unwrap_or(1)
        .saturating_sub(2)
        .max(1);

    requested.unwrap_or(upper).min(upper).max(1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn explicit_one_core_is_one() {
        assert_eq!(resolve_cores(Some(1)), 1);
    }

    #[test]
    fn resolved_cores_is_at_least_one() {
        assert!(resolve_cores(None) >= 1);
    }
}

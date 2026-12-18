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
use super::*;

const A32: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
const C32: &str = "CAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
const T32: &str = "TAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
const N32: &str = "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN";
const N_AT_15: &str = "AAAAAAAAAAAAAAANAAAAAAAAAAAAAAAA";
const A28: &str = "AAAAAAAAAAAAAAAAAAAAAAAAAAAA";

fn whitelist(seqs: &[&str]) -> Whitelist {
    Whitelist::from_ascii(seqs).unwrap()
}

fn index(seqs: &[&str]) -> BarcodeIndex {
    BarcodeIndex::build(whitelist(seqs), DEFAULT_PREFIX_LEN).unwrap()
}

fn matched(correction: Correction) -> Option<Vec<u8>> {
    correction
        .matched
        .map(|barcode| barcode[..correction.len].to_vec())
}

#[test]
fn exact_and_substitution_outcomes() {
    let idx = index(&[A32]);
    let exact = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert_eq!(matched(exact), Some(A32.as_bytes().to_vec()));
    assert_eq!(exact.edit, EditKind::Exact);

    let substitution = idx.correct(C32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert_eq!(matched(substitution), Some(A32.as_bytes().to_vec()));
    assert_eq!(
        substitution.edit,
        EditKind::Substitution { pos: 0, base: b'A' }
    );

    let no_substitution = idx.correct(C32.as_bytes(), 0, AmbiguousPolicy::PreferConcrete);
    assert!(no_substitution.matched.is_none());
    assert_eq!(no_substitution.edit, EditKind::NoMatch);
}

#[test]
fn query_n_depends_on_whitelist() {
    let concrete = index(&[A32]);
    let query_n = concrete.correct(N_AT_15.as_bytes(), 1, AmbiguousPolicy::Unique);
    assert_eq!(matched(query_n), Some(A32.as_bytes().to_vec()));
    assert_eq!(
        query_n.edit,
        EditKind::Substitution {
            pos: 15,
            base: b'A'
        }
    );

    let whitelist_n = index(&[N_AT_15]);
    let concrete_query = whitelist_n.correct(A32.as_bytes(), 1, AmbiguousPolicy::Unique);
    assert_eq!(matched(concrete_query), Some(N_AT_15.as_bytes().to_vec()));
    assert_eq!(concrete_query.edit, EditKind::Exact);

    let both_n = whitelist_n.correct(N_AT_15.as_bytes(), 1, AmbiguousPolicy::Unique);
    assert_eq!(matched(both_n), Some(N_AT_15.as_bytes().to_vec()));
    assert_eq!(both_n.edit, EditKind::Exact);
}

#[test]
fn all_n_query_is_no_match() {
    let idx = index(&[A32]);
    let correction = idx.correct(N32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert!(correction.matched.is_none());
    assert_eq!(correction.edit, EditKind::NoMatch);
}

#[test]
fn all_n_whitelist_matches_concrete_query() {
    let idx = index(&[N32]);
    let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert_eq!(matched(correction), Some(N32.as_bytes().to_vec()));
    assert_eq!(correction.edit, EditKind::Exact);
}

#[test]
fn unique_policy_reports_true_ties() {
    let idx = index(&[C32, T32]);
    let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::Unique);
    assert!(correction.matched.is_none());
    assert_eq!(correction.edit, EditKind::Ambiguous);
}

#[test]
fn prefer_concrete_breaks_ties_lexicographically() {
    let idx = index(&[T32, C32]);
    let correction = idx.correct(A32.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert_eq!(matched(correction), Some(C32.as_bytes().to_vec()));
}

#[test]
fn supports_28bp_with_a_custom_prefix() {
    let idx = BarcodeIndex::build(whitelist(&[A28]), 8).unwrap();
    assert_eq!(idx.l(), 28);
    assert_eq!(idx.prefix_len(), 8);
    let correction = idx.correct(A28.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
    assert_eq!(matched(correction), Some(A28.as_bytes().to_vec()));
}

#[test]
fn rejects_invalid_length_or_prefix() {
    let short = Whitelist::from_ascii(&["A"]).unwrap();
    assert!(BarcodeIndex::build(short, 1).is_err());

    let short_half = "AAAAAAAAAAAAAAAAAAAA";
    let whitelist = Whitelist::from_ascii(&[short_half]).unwrap();
    let error = match BarcodeIndex::build(whitelist, 12) {
        Ok(_) => panic!("prefix longer than half must fail"),
        Err(error) => error.to_string(),
    };
    assert!(error.contains("half"));
}

#[test]
fn adaptive_roundtrip_matches_forced_dense() {
    use crate::barcode::correct::{Algorithm, QueryN};
    let dir = tempfile::tempdir().unwrap();
    for (len, n, expected) in [
        (8, 0, "direct"),
        (8, 64, "direct+hash"),
        (17, 0, "hash"),
        (17, 63, "hash+linear"),
        (17, 64, "hash+hash"),
        (32, 64, "hash+hash"),
    ] {
        let seqs: Vec<String> = (0usize..128)
            .map(|i| {
                (0..len)
                    .map(|j| {
                        if i < n && j == 4 {
                            'N'
                        } else {
                            b"ACGT"[(i >> (2 * (j % 4))) & 3] as char
                        }
                    })
                    .collect()
            })
            .collect();
        let refs: Vec<_> = seqs.iter().map(String::as_str).collect();
        let dense = BarcodeIndex::build(whitelist(&refs), 2).unwrap();
        let auto =
            BarcodeIndex::build_with_prefix(whitelist(&refs), WhitelistN::Auto, None).unwrap();
        let path = dir.path().join(format!("{len}-{n}"));
        auto.save(&path).unwrap();
        let loaded = BarcodeIndex::load(&path).unwrap();
        assert_eq!(loaded.layout(), expected);
        for alg in [Algorithm::Exact, Algorithm::Substitution, Algorithm::Edit] {
            for policy in [AmbiguousPolicy::PreferConcrete, AmbiguousPolicy::Unique] {
                let rules = loaded.rules(alg, Some(QueryN::Wildcard), policy);
                if alg == Algorithm::Edit && n != 0 {
                    assert!(rules.is_err());
                    continue;
                }
                let rules = rules.unwrap();
                for s in seqs.iter().step_by(7) {
                    let mut wildcard = s.as_bytes().to_vec();
                    wildcard[1..5].fill(b'N');
                    let mut gap = s.as_bytes().to_vec();
                    gap.remove(2);
                    gap.push(b'C');
                    for query in [s.as_bytes(), &wildcard, &gap] {
                        let a = dense.apply(query, rules);
                        let b = loaded.apply(query, rules);
                        assert_eq!(
                            (matched(a), a.edit),
                            (matched(b), b.edit),
                            "{expected} {query:?}"
                        );
                    }
                }
            }
        }
    }
}

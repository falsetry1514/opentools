// ------------------
// 1. std
// ------------------
use std::cmp::Reverse;

// ------------------
// 2. external crates
// ------------------
// (none)

// ------------------
// 3. inner crate
// ------------------
use super::*;

const BASES: [u8; 5] = *b"ATCGN";

fn barcode(positions: &[(usize, u8)]) -> String {
    let mut bytes = vec![b'A'; 32];
    for &(pos, digit) in positions {
        bytes[pos] = BASES[digit as usize];
    }
    String::from_utf8(bytes).unwrap()
}

fn score(a: &[u8], b: &[u8]) -> (u8, u8) {
    let mut mismatches = 0;
    let mut support = 0;
    for (&a, &b) in a.iter().zip(b) {
        if a != b'N' && b != b'N' {
            if a == b {
                support += 1;
            } else {
                mismatches += 1;
            }
        }
    }
    (mismatches, support)
}

fn exhaustive(entries: &[String], query: &[u8]) -> Option<[u8; 32]> {
    let mut candidates: Vec<_> = entries
        .iter()
        .filter_map(|barcode| {
            let (mismatches, support) = score(barcode.as_bytes(), query);
            (mismatches <= 1).then_some((mismatches, support, barcode))
        })
        .collect();

    candidates.sort_unstable_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| Reverse(a.1).cmp(&Reverse(b.1)))
            .then_with(|| {
                let a_n = a.2.bytes().filter(|&base| base == b'N').count();
                let b_n = b.2.bytes().filter(|&base| base == b'N').count();
                a_n.cmp(&b_n)
            })
            .then_with(|| a.2.cmp(b.2))
    });

    candidates.first().map(|candidate| {
        let mut matched = [0u8; 32];
        matched.copy_from_slice(candidate.2.as_bytes());
        matched
    })
}

#[test]
fn bucket_lookup_matches_exhaustive_scoring() {
    let mut entries = Vec::new();
    for left in 0..5 {
        for boundary in 0..5 {
            for right in 0..5 {
                entries.push(barcode(&[(0, left), (15, boundary), (16, right)]));
            }
        }
    }
    let refs: Vec<&str> = entries.iter().map(String::as_str).collect();
    let index =
        BarcodeIndex::build(Whitelist::from_ascii(&refs).unwrap(), DEFAULT_PREFIX_LEN).unwrap();

    for left in 0..5 {
        for boundary in 0..5 {
            for right in 0..5 {
                for last in 0..5 {
                    let query = barcode(&[(0, left), (15, boundary), (16, right), (31, last)]);
                    let expected = exhaustive(&entries, query.as_bytes());
                    let correction =
                        index.correct(query.as_bytes(), 1, AmbiguousPolicy::PreferConcrete);
                    let actual = correction
                        .matched
                        .map(|matched| matched[..correction.len].to_vec());
                    assert_eq!(
                        actual,
                        expected.map(|barcode| barcode.to_vec()),
                        "query={query}"
                    );
                }
            }
        }
    }
}

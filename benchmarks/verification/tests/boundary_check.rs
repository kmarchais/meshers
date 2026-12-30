// The driver prepends the production Tet alias and all boundary helpers.
use std::collections::{BTreeMap, BTreeSet};

type Face = [usize; 3];

fn key([a, b, c]: Face) -> Face {
    let lo = a.min(b).min(c);
    let hi = a.max(b).max(c);
    // Cancel one copy of each extreme, including when ids repeat.
    [lo, a ^ b ^ c ^ lo ^ hi, hi]
}

fn same_winding([a, b, c]: Face, other: Face) -> bool {
    [[a, b, c], [b, c, a], [c, a, b]].contains(&other)
}

fn check(tets: &[Tet]) -> usize {
    // Alternating simplicial boundary, indexed by key instead of a sorted scan.
    let mut groups = BTreeMap::<Face, Vec<Face>>::new();
    for tet in tets {
        for omitted in 0..4 {
            let mut f = std::array::from_fn(|i| tet[i + usize::from(i >= omitted)]);
            if omitted % 2 == 1 {
                f.swap(1, 2);
            }
            groups.entry(key(f)).or_default().push(f);
        }
    }
    let got = boundary(tets);
    let mut skin = BTreeSet::new();
    for faces in groups.values() {
        match faces.as_slice() {
            [f] => assert!(skin.insert(*f)),
            [a, b] if !same_winding(*a, *b) => {}
            [_, _] => {
                assert_eq!(
                    got.unwrap_err(),
                    "inconsistent orientation across a shared face",
                    "{tets:?}"
                );
                return 1;
            }
            _ => {
                assert_eq!(got.unwrap_err(), "nonmanifold tetrahedral face", "{tets:?}");
                return 2;
            }
        }
    }
    assert_eq!(got.unwrap(), Vec::from_iter(skin), "{tets:?}");
    0
}

fn main() {
    // All weak orderings, including duplicates and ids at the word boundary.
    let ids = [0, 1, 2, usize::MAX - 1, usize::MAX];
    let mut cells = Vec::new();
    for a in ids {
        for b in ids {
            for c in ids {
                assert_eq!(face_key([a, b, c]), key([a, b, c]));
                if a == b || b == c || a == c {
                    continue;
                }
                for d in ids {
                    if ![a, b, c].contains(&d) {
                        cells.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    assert_eq!(cells.len(), 120);
    let mut counts = [0usize; 3];
    counts[check(&[])] += 1;
    for &a in &cells {
        counts[check(&[a])] += 1;
        for &b in &cells {
            counts[check(&[a, b])] += 1;
            for &c in &cells {
                counts[check(&[a, b, c])] += 1;
            }
        }
    }
    assert!(counts.iter().all(|n| *n > 0));
    println!("Exhaustive boundary cases (ok, winding, nonmanifold): {counts:?}");

    // Exercise both sorts beyond the small-array path with disjoint two-cell patches.
    let mut patches = Vec::new();
    for i in (0..32_769).rev().map(|n| n * 5) {
        patches.push([i, i + 1, i + 2, i + 3]);
        patches.push([i, i + 1, i + 4, i + 2]);
    }
    assert_eq!(check(&patches), 0);
    // Two input chunks and the root partition precede the first child.
    let polls = std::cell::Cell::new(0);
    let stopped = boundary_checked(&patches, &|| {
        polls.set(polls.get() + 1);
        if polls.get() == 4 {
            return Err("interrupted".into());
        }
        Ok(())
    });
    assert_eq!(stopped.unwrap_err(), "interrupted");
}

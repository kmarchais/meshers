use std::io::{Cursor, Read};

const MASK: u32 = 0x0fff_ffff;
const EMPTY: u32 = u32::MAX;

pub struct Wave {
    pub index: u32,
    pub plans: Vec<[u32; 97]>,
    pub mesh: Vec<[u32; 8]>,
    pub retries: usize,
}

impl Wave {
    // The CUDA snapshot contains only referenced cells. Keep the original
    // slot numbers and strides so indirection costs survive the replay.
    pub fn decode(bytes: &[u8]) -> Self {
        let mut input = Cursor::new(bytes);
        let mut word = || {
            let mut b = [0; 4];
            input.read_exact(&mut b).expect("truncated capture");
            u32::from_le_bytes(b)
        };
        assert_eq!(word(), 1, "unknown capture version");
        let index = word();
        let n = word() as usize;
        let slots = word() as usize;
        let retries = word() as usize;
        assert!((1..=65536).contains(&n) && (1..=1 << 25).contains(&slots));
        let mut plans = vec![[0; 97]; n];
        let mut mesh = vec![[0; 8]; slots];
        for plan in &mut plans {
            plan[0] = word();
            let count = plan[0] as usize;
            assert!(count <= 96);
            for rec in &mut plan[1..1 + count] {
                *rec = word();
                let id = (*rec & MASK) as usize;
                for link in &mut mesh[id][4..] {
                    *link = word();
                    assert!((*link as usize) < slots, "invalid neighbour");
                }
            }
        }
        assert_eq!(input.position() as usize, bytes.len(), "trailing data");
        Self {
            index,
            plans,
            mesh,
            retries,
        }
    }

    pub fn reference(&self) -> Oracle {
        // Visit in priority order, so only earlier plans can already be
        // present. Even a losing plan claims its entire cavity this wave.
        let mut first = vec![EMPTY; self.mesh.len()];
        let mut decisions = Vec::new();
        let mut adjacent_only = 0;
        for (i, plan) in self.plans.iter().enumerate() {
            if plan[0] == 0 {
                decisions.push(0);
                continue;
            }
            let records = &plan[1..=plan[0] as usize];
            let direct = records.iter().any(|r| first[(r & MASK) as usize] != EMPTY);
            let adjacent = !direct
                && records.iter().any(|r| {
                    let neighbours = &self.mesh[(r & MASK) as usize][4..];
                    neighbours.iter().enumerate().any(|(face, &other)| {
                        (r >> (28 + face)) & 1 == 1 && first[other as usize] != EMPTY
                    })
                });
            adjacent_only += usize::from(adjacent);
            decisions.push(if direct || adjacent { 1 } else { 2 });
            for &r in records {
                let slot = &mut first[(r & MASK) as usize];
                *slot = (*slot).min(i as u32);
            }
        }
        assert_eq!(
            decisions.iter().filter(|&&d| d == 1).count(),
            self.retries,
            "disagreement with the resident CUDA conflict counter"
        );
        Oracle {
            first,
            decisions,
            adjacent_only,
        }
    }

    // One partial block, a deferred site, every face bit, an unmarked
    // neighbour, overlapping claims (including a losing owner's claims),
    // and a full 96-cell plan.
    pub fn fixture() -> Self {
        let mut plans = vec![[0; 97]; 35];
        let mut mesh = vec![[0; 8]; 110];
        plans[0][..2].copy_from_slice(&[1, 1]);
        for f in 0..4 {
            plans[1 + f][..2].copy_from_slice(&[1, (f + 2) as u32 | 1 << (28 + f)]);
            mesh[2 + f][4 + f] = 1;
        }
        mesh[6][4] = 1;
        plans[5][..2].copy_from_slice(&[1, 6]);
        plans[6][..3].copy_from_slice(&[2, 1, 7]);
        plans[7][..2].copy_from_slice(&[1, 7]);
        plans[33][0] = 96;
        for (i, slot) in plans[33][1..].iter_mut().enumerate() {
            *slot = i as u32 + 9;
        }
        plans[34][..2].copy_from_slice(&[1, 104]);
        Self {
            index: 0,
            plans,
            mesh,
            retries: 7,
        }
    }
}

pub struct Oracle {
    first: Vec<u32>,
    pub decisions: Vec<u32>,
    pub adjacent_only: usize,
}

impl Oracle {
    pub fn check(&self, stamp: u32, owners: &[u32], result: &[u32]) {
        assert_eq!(owners.len(), self.first.len());
        assert_eq!(result.len(), self.decisions.len());
        for (i, (&first, &got)) in self.first.iter().zip(owners).enumerate() {
            let expected = if first == EMPTY { 0 } else { stamp - first };
            assert_eq!(got, expected, "owner at slot {i}");
        }
        for (i, (&want, &got)) in self.decisions.iter().zip(result).enumerate() {
            assert_eq!(got, want, "decision at candidate {i}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn priority_includes_earlier_losers() {
        let oracle = Wave::fixture().reference();
        assert_eq!(&oracle.decisions[..9], &[2, 1, 1, 1, 1, 2, 1, 1, 0]);
        assert_eq!(&oracle.decisions[33..], &[2, 1]);
        assert_eq!(oracle.first[7], 6);
        assert_eq!(oracle.adjacent_only, 4);
    }

    #[test]
    fn replay_keeps_face_order_and_slot_ids() {
        let bytes = [
            1u32, 7, 3, 5, 1, // wave 7, three candidates, five slots, one retry
            1, 4, 0, 0, 0, 0, // priority owner of slot 4
            1, 0x80000002, 0, 0, 0, 4, // face 3 touches slot 4
            0, // deferred
        ]
        .map(u32::to_le_bytes)
        .concat();
        let wave = Wave::decode(&bytes);
        assert_eq!(wave.index, 7);
        let oracle = wave.reference();
        assert_eq!(oracle.adjacent_only, 1);
        oracle.check(9, &[0, 0, 8, 0, 9], &[2, 1, 0]);
    }

    #[test]
    #[should_panic(expected = "invalid neighbour")]
    fn invalid_neighbour_cannot_reach_unchecked_launch() {
        Wave::decode(
            &[1u32, 0, 1, 1, 0, 1, 0, 0, 0, 0, 1]
                .map(u32::to_le_bytes)
                .concat(),
        );
    }
}

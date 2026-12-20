//! Integer-only cavity arbitration. The first launch publishes ownership,
//! the second reads the complete table on the same stream.
use cubecl::prelude::*;

#[cube(launch_unchecked)]
pub fn claim(plans: &Array<u32>, owner: &mut Array<Atomic<u32>>, count: u32, stamp: u32) {
    let i = ABSOLUTE_POS;
    if i < count as usize {
        let start = i * 97;
        for j in 0..plans[start] as usize {
            let slot = plans[start + 1 + j] & 0x0fff_ffffu32;
            owner[slot as usize].fetch_max(stamp - i as u32);
        }
    }
}

#[cube(launch_unchecked)]
pub fn resolve(
    plans: &Array<u32>,
    mesh: &Array<u32>,
    owner: &Array<u32>,
    result: &mut Array<u32>,
    count: u32,
    stamp: u32,
) {
    let i = ABSOLUTE_POS;
    if i >= count as usize {
        terminate!();
    }
    let start = i * 97;
    let size = plans[start];
    if size == 0 {
        result[i] = 0;
        terminate!();
    }
    let mine = stamp - i as u32;
    for j in 0..size as usize {
        let rec = plans[start + 1 + j];
        let id = (rec & 0x0fff_ffffu32) as usize;
        if owner[id] > mine {
            result[i] = 1;
            terminate!();
        }
        #[unroll]
        for face in 0..4usize {
            if rec & (1u32 << (28 + face)) != 0 {
                let neighbour = mesh[id * 8 + 4 + face];
                if owner[neighbour as usize] > mine {
                    result[i] = 1;
                    terminate!();
                }
            }
        }
    }
    result[i] = 2;
}

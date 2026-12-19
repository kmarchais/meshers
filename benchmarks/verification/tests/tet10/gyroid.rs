// Match the periodic quadratic fixture in meshers-core, using one worker.
use meshers_core::implicit::{Options, Region, generate};
use std::io::{self, Write};

fn main() {
    let out = generate(
        &meshers_core::field,
        Options {
            bounds: [[-0.5; 3], [0.5; 3]],
            cells: [10; 3],
            region: Region::Band {
                lower: -0.55,
                upper: 0.55,
            },
            periodic: [true; 3],
            geometry_tolerance: 0.1,
            optimize_passes: 1,
            order: 2,
            threads: 1,
            ..Default::default()
        },
    )
    .unwrap();
    let q = out.quadratic.unwrap().elements;
    assert!(q.curved_edges > 0);
    eprintln!(
        "Gyroid {} cells, {} curved edges",
        q.tets.len(),
        q.curved_edges
    );
    let mut buffer = io::BufWriter::new(io::stdout().lock());
    for cell in q.tets {
        for node in cell {
            for x in q.points[node] {
                buffer.write_all(&x.to_le_bytes()).unwrap();
            }
        }
    }
    buffer.flush().unwrap();
}

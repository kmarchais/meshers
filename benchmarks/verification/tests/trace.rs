// Included only in a temporary copy of the one-worker insertion loop.
use robust::Coord3D;
use std::io::Write;

fn record(points: [Site; 5], sphere: bool) {
    // Capture full queries, including the point used to translate them.
    let mut bytes = [0_u8; 121];
    bytes[0] = u8::from(sphere);
    for (out, x) in bytes[1..]
        .chunks_exact_mut(8)
        .zip(points.into_iter().flat_map(|p| [p.x, p.y, p.z]))
    {
        out.copy_from_slice(&x.to_le_bytes());
    }
    std::io::stdout().write_all(&bytes).unwrap();
}

fn orient3d(a: Site, b: Site, c: Site, x: Site) -> f64 {
    record([a, b, c, x, x], false);
    robust::orient3d(a, b, c, x)
}

fn insphere(a: Site, b: Site, c: Site, d: Site, x: Site) -> f64 {
    // Rust swaps the first two arguments relative to the GPU conflict test.
    record([b, a, c, d, x], true);
    robust::insphere(a, b, c, d, x)
}

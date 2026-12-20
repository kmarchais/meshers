use std::io::{self, BufRead};

fn read(line: io::Result<String>) -> [Point; 10] {
    let line = line.unwrap();
    let mut values = line.split_whitespace().map(|x| x.parse().unwrap());
    std::array::from_fn(|_| std::array::from_fn(|_| values.next().unwrap()))
}

fn main() {
    let mut lines = io::stdin().lock().lines();
    let probes = samples();
    while let Some(line) = lines.next() {
        let original = read(line);
        let normalized = read(lines.next().unwrap());
        let element = Local::new(&original);
        let accepted = element.as_ref().is_some_and(|local| {
            if !local.positive() {
                return false;
            }
            assert!(local.sampled_ratio(&probes) > 0.);
            // The physical volume can round to zero for a subnormal-sized cell.
            assert!(signed_volume(&original) >= 0.);
            true
        });
        print!("{} {}", accepted, local::reference(normalized));
        if let Some(local) = element {
            // The local axes are already scaled, so a second normalization is identity.
            print!(
                " {} {}",
                signed_volume(&local.nodes),
                signed_volume(&original)
            );
            for x in local.nodes.iter().flatten() {
                print!(" {x}");
            }
        }
        println!();
    }
}

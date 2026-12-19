use std::io::{self, BufRead};

fn read(line: io::Result<String>) -> [Point; 10] {
    let line = line.unwrap();
    let mut values = line.split_whitespace().map(|x| x.parse().unwrap());
    std::array::from_fn(|_| std::array::from_fn(|_| values.next().unwrap()))
}

fn main() {
    let mut lines = io::stdin().lock().lines();
    while let Some(line) = lines.next() {
        let original = read(line);
        let normalized = read(lines.next().unwrap());
        println!(
            "{} {}",
            raw::positive(&original),
            shadow::positive(&normalized)
        );
    }
}

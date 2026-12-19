# Can Rattle check the boundary of a Tet4 mesh?

This experiment compares the oriented faces implied by a volume mesh with the triangles Meshers reports on its boundary. It uses [Rattle at revision 3237c149](https://github.com/anthropics/rattle/tree/3237c1496bb7566637d2bacf51c67d8c984d4e56). Keep this experiment outside the Meshers build and CI. The upstream project is an unmaintained research preview with [known gaps in the trust model](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/docs/THREAT_MODEL.md).

## What the checker sees

The [driver](tests/audit.py) expands each Tet4 into four oriented faces by omitting one vertex at a time and alternating the sign. It adds the reported skin and sorts all records by unordered triangle. Each record contains three little-endian 32-bit node indices **in the original winding** and one byte identifying cell (0) or skin (1).

The [Rattle program](src/main.rt) reads the stream once, sorts each triple while counting swap parity and checks that keys never decrease. It keeps only the current group. Each key must appear exactly twice.

| First and second records | Required winding |
|---|---|
| Two cell faces | Opposite |
| One cell face and one skin face, either order | Same |
| Two skin faces | Always reject |

The process exits with 0 for success, 1 for a malformed record or read failure, 2 for empty input or a missing partner, 3 for a repeated node, 4 for a third incidence, 5 for incompatible records and 6 for unsorted keys. A stream that loses an entire group can still pass. The driver must supply all faces. Local incidence alone cannot rule out overlapping cells or detect an inverted component whose skin was reversed with it.

The Python driver checks the geometry separately. It lifts the binary64 coordinates to a common integer grid, checks every determinant is positive and compares signed volume from the cells with the boundary integral exactly. For a periodic unit cube it checks the pair tables, translations to 10⁻¹², cap tags and triangle winding on all three axes. These tests cover straight Tet4 cells only.

## Linux results on 19 December 2026

The checker accepted both meshes. On each mesh it rejected a missing skin triangle, a reversed skin triangle, a duplicated tetrahedron and an inverted tetrahedron. It also returned the expected exit code for all 144 ordered pairs of oriented records and seven malformed streams. AnTT checked nine declarations without holes and rejected the weakened rule.

| Binary64 fixture | Tet4 cells | Skin triangles | Signed volume |
|---|---:|---:|---:|
| Sphere of radius 0.4, 6³ grid, no optimization | 936 | 360 | 0.264165722357543 |
| Periodic gyroid, band [−0.55, 0.55], 9³ grid, one optimization pass | 6,008 | 3,524 | 0.3564078478374857 |

Both fixtures used the cube [−0.5, 0.5]³, one thread and a geometry tolerance of 1.0. Python found exact agreement between the cell and skin volumes and rejected a duplicate pair and swapped targets on each periodic axis. The sphere volume was 1.46% below the analytic value. Agreement between the two mesh integrals checks internal consistency and says little about how closely a coarse mesh fits the intended solid.

The [release configuration](../2026-12-19-linux.json) used Meshers revision `64662369` on Ubuntu 26.04.1 x86-64, Ryzen 7 7730U, 16 logical CPUs and 32,476,962,816 bytes of RAM. The audit used Python 3.12.16 and NumPy 2.2.6. AnTT built with six Cargo workers on Rust nightly 2026-08-15. The stage-zero build skipped 101 core items and reported no uncompiled functions. The validator SHA-256 was `76200190bac0cedcb0989031664495f2802edc49d1644c97e00d9525eff0d98c`.

## Proof boundary

[AnTT](model/src/Lib.antt) checks that the Boolean decision agrees with the table for every list of incidences of one triangle, assuming correct skin flags and parity. It rejects a mutation that allows two skin records to cancel. The model and the Rattle function are separate implementations. The proof does not cover I/O, sorting, the streaming loop or the executable.

The [reference compiler](https://github.com/anthropics/rattle/blob/3237c1496bb7566637d2bacf51c67d8c984d4e56/rattle/reference/stage0/README.md) only accepts `--unproved`. It checks the bootstrap backend theorem but leaves the program's contracts and memory safety unchecked. A verified executable would require a separate proof relating the program's intermediate representation to the model. The [Verus scan proof](../README.md#topology) already checks the control flow extracted from the Meshers implementation.

## Replay

Use a disposable x86-64 Linux workspace with AVX2, Rustup, Bash, GNU utilities, Bubblewrap, uv and a release wheel of Meshers. Use only trusted generated fixtures. The commands below assume a fresh checkout of Rattle at the pinned revision in `$RATTLE`, an absolute path, and the wheel in `$WHEEL`. Build AnTT once using the upstream stage-zero build function. Keep the upstream checkout dedicated to this run since the bootstrap generates files in it.

```bash
set -eo pipefail
export RUSTUP_TOOLCHAIN=nightly-2026-08-15
rustup toolchain install "$RUSTUP_TOOLCHAIN" --profile minimal --target x86_64-unknown-linux-musl
(
    cd "$RATTLE/rattle"
    source bootstrap/steps.sh
    build_antt --config profile.release.lto=false --config profile.release.codegen-units=16
)
study=benchmarks/verification/rattle
bash "$study/check-model.sh" "$RATTLE"
mkdir -p target
bash "$study/build.sh" "$RATTLE" target/rattle-faces
uv run --no-project --python 3.12 --with "$WHEEL" --with numpy==2.2.6 \
    python "$study/tests/audit.py" target/rattle-faces/validator
```

The reference front end rejected a system call declaration in the application. The build now takes the upstream declaration of Linux `read` from the standard library and puts it in a minimal `os` crate. The driver runs the resulting binary in a fresh Bubblewrap namespace for each test. No compiler, proof assistant or CUDA runtime is needed by the Meshers wheel for this experiment.

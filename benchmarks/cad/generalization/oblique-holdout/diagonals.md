# Shorter diagonals on oblique prism walls

At 3.2 mm, the graded sweep on the skew plate gave 28.80% relative energy error on the parent build. Ordering the split by distance along the physical sweep reduced the error to 9.50% with the same 1,247 tetrahedra. Both STEP and IGES met the 10% limit. The fifth-percentile CAD-edge triangle score on STEP rose from 0.425 to 0.825.

A straight prism has two possible diagonals on each wall panel. On a slanted panel, the shorter one joins the lower-cap point farther along the sweep axis to the upper-cap point of the other column. The uniform sweep now uses that order for both the tetrahedra and the skin. With unequal column intervals, the graded and lattice sweeps advance the interval whose midpoint projects lowest on the sweep axis. The cap projection supplies the starting position of each column. Each pair of adjacent prisms agrees on its shared triangles.

## Skew plate

The workers used the cubic displacement load, material, prescribed boundary values, CG tolerance and two-sided CAD checks from the [coverage study](../study.md#measurement-and-replay). The reference is the exact displacement on the meshed polyhedron. Raw Gmsh 4.15.2 used HXT with one thread and seed 1 on the same saved solid. Times below are medians of three fresh workers on the Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB OS-visible RAM, running x86-64 Linux. Other configurations remain pending.

| STEP setting | Tet4s | Nodes | Free DOFs | Energy error | Tet4 p05 | CAD-edge Tri3 p05 | Generate / assemble / solve (ms) | Audited (s) | Peak (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Graded sweep, 3.2 mm | 1,247 | 364 | 267 | 9.50% | 0.495 | 0.825 | 11.7 / 13.5 / 1.8 | 0.230 | 451 |
| HXT, 1.4 mm | 2,982 | 1,063 | 3 | 5.20% | 0.422 | 0.916 | 56.5 / 30.4 / 1.3 | 0.708 | 482 |
| Convex cutter, 2.8 mm | 2,351 | 886 | 240 | 8.46% | 0.202 | 0.352 | 74.5 / 24.5 / 1.7 | 0.567 | 464 |
| Lattice sweep, 1.6 mm | 7,383 | 1,703 | 2,493 | 4.91% | 0.438 | 0.842 | 25.0 / 66.6 / 7.0 | 0.674 | 496 |
| HXT, 1.0 mm | 7,705 | 2,307 | 1,026 | 4.24% | 0.468 | 0.924 | 98.9 / 65.2 / 3.8 | 1.288 | 516 |

The first two settings used the fewest tested cells that passed on both formats. On IGES the graded sweep took 0.224 s and HXT took 0.686 s with 2,986 cells. The load prescribes every CAD face. HXT at 1.4 mm had one free displacement node. All six additional STEP controls at sizes from 1.42 to 2.0 mm failed the solver check with zero free nodes. A wider screen also found that the parent convex cutter already met the target at 2.8 mm. This corrects the earlier ranking based on settings through 2.0 mm.

The final two rows match STEP counts within 5%. At those same 7,383 lattice cells, the parent had 13.01% energy error and scored 0.510 on CAD-edge triangles. HXT still had lower error and better edge triangles. The uniform prism near the 10% threshold at 2.8 mm passed in one STEP repeat and missed in others. The raw archive includes every repeat.

## Transfer to other prisms

The rotated concave STEP prism at 1.15 mm passed the 10% limit with the new lattice split. Error fell from 13.99% to 9.65% with the same 1,114 cells. The CAD-edge triangle p05 rose from 0.715 to 0.911.

On the prism with a triangular through-hole, the same change improved the CAD-edge score from 0.729 to 0.866 and raised energy error from 12.17% to 14.44% at 777 cells. Both runs missed the target. For this load, better-shaped cells at a fixed count did not guarantee better displacement accuracy.

On both formats the parent lattice passed at 0.8 mm with 1,854 cells. The revised lattice missed at that size and passed at 0.7 mm with 2,729 cells (9.27% STEP, 9.32% IGES). HXT first passed at 0.42 mm in the tested range, with 4,848 STEP and 4,818 IGES cells. HXT sewed the saved face-set IGES for its volume mesh. Reducing the uniform prism to two or three axial layers missed on all 20 settings. The parent still used 875 fewer cells than the revised lattice at the target on this part.

Across the 50 right-prism controls, both builds returned identical point coordinates, tetrahedra, skin triangles and face tags. The Rust suite passed 76 tests with one ignored. The Python suite passed 586 tests with 17 skipped. All eleven release fixtures reproduced their archived numerical metrics.

## Replay

Install the [solver and CAD dependencies](../../partition/notch-rim-growth.md#replay) and build the release extension for the revision being measured. From the repository root, run the archived workers with the same script and thread settings as the original study. For the parent measurements, build the extension at `7456d3b8` and use the `base` and `hole_control` phases. The `candidate`, `confirmation`, `hole` and `hole_layers` phases use the revised sweep.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/generalization/oblique-holdout/2026-12-04-strip-diagonals.json
qrun -l 'Repeat oblique prism comparisons' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" repeats.json --phase confirmation
```

[Worker records and release fixtures](2026-12-04-strip-diagonals.json) · [Exchange geometry checksums](SHA256SUMS)

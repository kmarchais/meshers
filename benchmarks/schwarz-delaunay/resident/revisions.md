# Replaying the Delaunay studies

The measurements predate extraction of the Delaunay changes from a larger
working branch. The records keep the revision IDs used for the runs.
Use the second column to find the corresponding Delaunay code in the
review branches. The extracted commits omit unrelated CAD work, so a
rebuild can have a different binary digest.

| Recorded revision | Extracted commit | Change |
| --- | --- | --- |
| `cee37331` | `7d0b0648` | Schwarz P and point-location hints |
| `5cc2b22e` | `3f047ee1` | Cavity discovery and conflict detection |
| `08bfc763` | `420ca812` | Resident replacement and commit |
| `a1f70a61` | `7fe8efd2` | Warp allocation and parallel CPU sorting |
| `8be2ce33` | `dbf419a3` | GPU region selection |
| `6d5623b3` | `938eb59d` | Hull assembly |
| `2df6a9a1` | `a5fb663e` | Coordinate validation |
| `3bcda5c3` | `55005c78` | Hull profile and scheduling control |
| `1a8028ef` | `a3da2d61` | Bootstrap and retry feedback |
| `d22efb39` | `d6382dab` | Wave study and point-location control |
| `50ebfe74` | `04cdfa33` | Second hint for a pending neighbour |
| `4cddca1a` | `a2c0c6dd` | CPU repair replay |
| `7e3786dd` | `f45a1909` | Live repair runs and conflict capture baseline |
| `bff814d4` | `9d05d852` | CubeCL replay and host-scheduled graph control |

The initial cell-visit counts in the [single-cell study](../README.md)
used separate instrumentation on `91526657`. Those counts are historical.
The executable replay starts with the hint comparison at `7d0b0648`.

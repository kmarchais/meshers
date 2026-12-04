# Oblique concave prism

The base at `d6703d46` rejected an oblique prism during CAD import. Given the cap directly, the Rust sweep also rejected its translation. The importer now tries the existing right-prism path first. For a solid with planar faces, it can recover the translation from a straight rail and check the matching caps, walls, and remaining rails against it.

The tests extrude an L-shaped cap along `(2.4, -1.7, 3.8)` mm. The cap starts in the xy plane with vertices `(0, 0), (7, 0), (7, 2.4), (3.1, 2.4), (3.1, 5.8), (0, 5.8)` in millimetres. Its analytic area is 27.34 mm² and the solid volume is 103.892 mm³. The tests export STEP and face-set IGES in the original frame and after a 0.71 radian rotation about `(1, -2, 3)` through the origin, followed by a translation of `(14, -18, 123)` mm. Each Tet4 route checks positive signed volume, conforming faces with outward winding, all eight imported face tags, and the exact cell budget. A budget one cell lower must fail. Separate cases check affine Tet10 on the rotated IGES and rejection of an oblique circular extrusion and a split planar wall. [Round-trip tests](../../../crates/meshers-python/tests/test_cad_profile.py)

A second fixture extruded a 6 × 5 mm rectangle with a 3 mm² triangular through-hole along `(-1.4, 1.1, 2.6)` mm and rotated the solid by 1.17 radians about `(2, 3, 1)`. The STEP and IGES meshes from all three Tet4 routes had positive cells, a conforming boundary with all nine face tags, and signed volume within 2.5 × 10⁻⁷ mm³ of 70.2 mm³.

The five right-prism controls were the box, plate, tube, rotated notch, and tilted offset tube. Both STEP and IGES ran with `size=1.3` mm. Across 50 cases covering Tet4 and Tet10 where supported, the separately built base and branch wheels returned byte-identical points, volume cells, boundary triangles, and tags.

## Matched Tet4 counts

Measured on 2026-12-04 local time (2026-12-03 UTC) on an AMD Ryzen 7 7730U with 16 logical CPUs and 32,476,962,816 bytes of OS-visible RAM. The system ran x86-64 Linux 7.0.0-44-generic with glibc 2.43. The Meshers 0.3.0 release wheel used OCCT 7.9.3.1.1. Gmsh 4.15.2 used Delaunay in 3D, Frontal-Delaunay on the surface, one thread, random seed 1, and its built-in tetrahedron optimizer.

The runs mesh the same serialized CAD. Native size is 1.15 mm. Gmsh uses the uniform size with the closest Tet4 count on a 0.025 mm grid spanning 0.6 to 1.65 mm. Gmsh's unrepaired face-set IGES imports yielded no volume. For the IGES rows, Gmsh sewed the existing faces and made a solid at a tolerance of 10⁻⁵ mm. Face tags were matched by face center of mass. The timing is the median of nine warm measurements of import, any sewing and relabeling, meshing, and array extraction.

Each cell in the comparison columns shows Meshers followed by Gmsh. Edge triangles touch a mesh edge shared by two different CAD face tags. Their quality uses the normalized triangle area measure. The table shows the fifth percentile for tetrahedra and for edge triangles.

| Rotated file | Meshers method | Gmsh size (mm) | Tet4 | Nodes | Tet4 MMG p05 | Edge triangle MMG p05 | Time (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | `prism` | 0.850 | 1200 / 1153 | 324 / 367 | 0.333 / 0.433 | 0.600 / 0.941 | 8.85 / 28.35 |
| STEP | `graded-prism` | 0.800 | 1286 / 1274 | 340 / 404 | 0.408 / 0.451 | 0.702 / 0.940 | 10.67 / 31.00 |
| STEP | `lattice-prism` | 0.850 | 1114 / 1153 | 318 / 367 | 0.427 / 0.433 | 0.693 / 0.941 | 12.30 / 31.69 |
| IGES | `prism` | 0.825 | 1200 / 1249 | 324 / 400 | 0.333 / 0.441 | 0.600 / 0.940 | 7.10 / 25.33 |
| IGES | `graded-prism` | 0.800 | 1286 / 1263 | 340 / 402 | 0.408 / 0.432 | 0.702 / 0.940 | 9.75 / 24.93 |
| IGES | `lattice-prism` | 0.850 | 1114 / 1119 | 318 / 363 | 0.427 / 0.442 | 0.693 / 0.943 | 10.65 / 23.09 |

Across both orientations the matched count differs by at most 4.5%. Meshers used fewer nodes in each pair. Gmsh's median time was 2.1 to 3.6 times the native time. Gmsh had higher fifth-percentile tetrahedron and edge triangle quality in each pair.

[STEP and IGES checksums](../generalization/oblique-holdout/SHA256SUMS) · [Worker records](../generalization/oblique-holdout/2026-12-04-oblique-prism.json) · [FEA on the larger skew plate](../generalization/study.md#fea-at-comparable-tet4-counts)

The geometry check used independent planar polygons in world coordinates. It sampled all boundary triangle vertices, edge midpoints, and centroids against their tagged analytic faces. It also checked a 17 × 17 grid on each analytical face patch against the corresponding tagged mesh triangles. The largest sampled distance in either direction was 6.1 × 10⁻⁸ mm. Seventeen samples along each of the 18 CAD edges were within 3.9 × 10⁻⁸ mm of a mesh edge shared by two CAD face tags. Every mesh had one conforming component with positive tetrahedra and outward boundary winding. The largest absolute signed volume error was 2.2 × 10⁻⁷ mm³.

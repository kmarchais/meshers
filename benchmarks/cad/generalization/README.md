# CAD generalization fixtures

Each case has one STEP AP214 and one IGES solid B-rep file in millimetres. The
[manifest](manifest.json) records the construction parameters, expected
features, reference volumes, and Open CASCADE measurements from each saved
file. Feature names describe geometric features. Face entity numbers can differ
between formats.

The two-bore prism has a 0.6066 mm ligament between the bores and one shell of
genus two. The sealed housing has two closed shells. The outer and chamber
shells enclose 8,820 mm³ and −1,632 mm³ respectively with their imported
orientations. Their sum gives the material volume.

[Tet4 coverage and FEA study](study.md) · [Lower-error linear and quadratic solves](low-error.md) · [Rotated stair construction](orthogonal-holdout/manifest.json) · [Oblique prism holdouts](../partition/2026-12-04-oblique-prism.md)

## Replay

From the repository root, use a Python environment with
`cadquery-ocp-novtk==7.9.3.1.1`.

```sh
python benchmarks/cad/generalization/generate.py
(cd benchmarks/cad/generalization && sha256sum -c SHA256SUMS)
```

The generator checks the source solid and reopens every export without sewing.
It checks B-rep validity, closed shells, shell orientation and Euler
characteristics, face counts, and volume. The elliptic loft reference uses
adaptive integration on the source solid. The other five references use
analytic volumes. Relative import volume differences must stay within `1e-8`.
All 12 exports passed the pinned Open CASCADE replay.

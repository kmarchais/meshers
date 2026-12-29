# Fields, thickness and grading

For a solid, Meshers keeps `f ≤ 0`. For a band, it keeps `lower ≤ f ≤ upper`. A fixed band gets thinner where the field changes faster.

![Section through the band −0.3 ≤ (1+x)y ≤ 0.3. Its vertical width shrinks from 0.6 at x=0 to 0.2 at x=2.](assets/field-band.svg)

For `f = (1 + x)y`, the band ±0.3 narrows from 0.6 to 0.2 in the vertical direction.

To grade a sheet, divide the field by a positive half-width and use `band=(-1, 1)`. Match widths across periodic ends. [Graded sheet example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-python/examples/graded.py)

| Field implementation | Evaluation and derivatives |
| --- | --- |
| Arithmetic, supported NumPy functions, comparisons, `np.where` | Meshers traces and compiles the expression and its gradient, including derivatives of grading terms. |
| Unsupported operation or `compile_expression=False` | Batched NumPy callback returning float64 `(N,)`. Supply gradients of shape `(N, 3)` or use finite differences. |
| `compile_field(f)` | Reusable, immutable snapshot. Automatic preparation retraces captured values and caches up to 32 compiled expressions. |

**Nonsmooth fields.** `abs` has zero derivative at zero. Min/max ties average both gradients. `where` uses the selected branch.

For angular fields, keep the inside/outside classification consistent at the axis and across the seam. [Evaluator examples](https://github.com/kmarchais/meshers/blob/main/crates/meshers-python/examples/evaluators.py)

The original `compile=` keyword is accepted as a deprecated alias for `compile_expression=`.

## Periodic cubic splines

`PeriodicSplineField` copies an `(N, N, N)` array of B-spline coefficients.
Each axis spans one period of length 1. Omit the repeated endpoints.
If you have samples on a grid, apply a periodic cubic spline prefilter first.

```python
import meshers
import numpy as np

x, y, z = np.indices((8, 8, 8)) * (np.pi / 4)
field = meshers.PeriodicSplineField(np.cos(x) + np.cos(y) + np.cos(z) - 0.3)
mesh = meshers.generate(
    field, cells=10, periodic=(True, True, True), geometry_tolerance=0.04
)
```

Meshers evaluates the field and its analytical gradient in Rust using float64.
The `periodic` option pairs the opposite faces of the mesh.

## Round struts

Each pair of endpoints defines a segment with round caps. This one extends
past both ends of the unit box so that its cross-sections match along x.

```python
import meshers

field = meshers.StrutField([[[-1, 0.5, 0.5], [2, 0.5, 0.5]]], radius=0.18)
mesh = meshers.generate(
    field, cells=16, periodic=(True, False, False), adapt=True, minimum_quality=0.1
)
```

For a network, pass an array of shape `(N, 2, 3)`. The field uses the
distance to the closest segment minus the radius. Set `blend=b` to round
junctions. Where at least one signed distance `d` falls below `b > 0`,
the value is `b - sqrt(sum(max(b - d, 0)**2))`. Isolated struts keep
their radius. Repeated segments contribute twice, so remove duplicates.

The field caps exterior values at `max(radius, blend)`. Supply translated
copies of segments within `radius + max(radius, blend)` of the box for
periodic sampling. The `periodic` option pairs boundary nodes. It does
not add segment copies. Choose enough initial cells to resolve the
thinnest struts even when using adaptive sizing.

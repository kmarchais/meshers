# Copyright (c) 2026 Kevin Marchais

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import NotRequired, TypedDict

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .volume import Field

class _GeometryArrays(TypedDict):
    points: NDArray[np.float64]
    tetrahedra: NDArray[np.int64]
    surface: NDArray[np.int64]

class _Partition(_GeometryArrays):
    periodic_pairs: list[NDArray[np.int64]]
    surface_parents: NDArray[np.uintp]
    regions: NDArray[np.uint32]
    interfaces: NDArray[np.int64]
    interface_regions: NDArray[np.uint32]

def partition_laguerre(
    points: NDArray[np.float64],
    cells: NDArray[np.int64],
    faces: NDArray[np.int64],
    sites: NDArray[np.float64],
    weights: NDArray[np.float64],
    images: tuple[tuple[bool, bool, bool], int, float | None],
    improvement: tuple[NDArray[np.uint32], float] | None,
) -> _Partition: ...

class _PeriodicArrays(_GeometryArrays):
    periodic_pairs: list[NDArray[np.int64]]

class _QuadraticResult(_PeriodicArrays):
    linear_volume: float
    curved_edges: int
    straightened_edges: int
    partially_curved_edges: int
    minimum_jacobian_ratio: float
    fit: NotRequired[dict[str, int | float]]

class _VolumeResult(_PeriodicArrays):
    boundary_tags: NDArray[np.uint8]
    diagnostics: dict[str, object]

class _GeneratedVolume(_VolumeResult):
    quadratic: NotRequired[_QuadraticResult]

class _AdaptedIntersection(_VolumeResult):
    constraint_masks: NDArray[np.uint8] | NDArray[np.uint32]

class _IntersectionResult(_GeometryArrays):
    parameters: NDArray[np.float64]
    constraint_masks: NDArray[np.uint8] | NDArray[np.uint32]
    diagnostics: dict[str, object]

class CancellationToken:
    """Thread-safe cooperative cancellation. Tokens remain cancelled after use."""
    def __init__(self) -> None: ...
    @property
    def cancelled(self) -> bool:
        """Whether cancellation has been requested."""
    def cancel(self) -> None:
        """Request interruption at the next mesher cancellation checkpoint."""

class MeshingError(RuntimeError):
    """Meshing failed a topology, budget, field or geometry check."""

class CancelledError(RuntimeError):
    """The operation was interrupted by its cancellation token."""

def generate(
    field: str | Field | CompiledField | ParticleField | PeriodicSplineField | StrutField,
    gradient: Field | None,
    bounds: Sequence[Sequence[float]],
    cells: Sequence[int],
    periodic: Sequence[bool],
    band: Sequence[float] | None,
    tolerance: float,
    minimum_quality: float,
    budget: int,
    passes: int,
    interior_refine_nodes: int,
    snap: float,
    threads: int,
    batch_size: int,
    cancel: CancellationToken | None,
    adapt: tuple[float, float, float, float, int, float, float] | None = None,
    order: int = 1,
    size_field: str | Field | CompiledField | None = None,
    halfspaces: Sequence[Sequence[float]] | None = None,
    regions: Sequence[int] | None = None,
    constraints: Sequence[str | Field | CompiledField] | None = None,
    curved_fit: bool = False,
) -> _GeneratedVolume: ...

class PeriodicSplineField:
    """Periodic cubic B-spline on the unit cube.

    Pass an (N, N, N) array of coefficients, without duplicate endpoints.
    Samples at grid points need a spline prefilter before use as coefficients.

    The optional wall_search factory supports a negative region with all
    three unit axes periodic and at least two CPU workers. Meshers checks
    wall proposals on the host. A trusted factory with prepare_vertices
    takes over the local quality and surface checks for its own moves.
    """
    def __init__(
        self,
        coefficients: ArrayLike,
        *,
        wall_search: Callable[..., Callable[..., NDArray[np.float64]]] | None = None,
    ) -> None: ...
    def values(self, points: ArrayLike) -> NDArray[np.float64]:
        """Evaluate the spline at an (N, 3) array of positions."""
    def gradient(self, x: float, y: float, z: float) -> list[float]:
        """Return the three partial derivatives in unit-cell coordinates."""

class StrutField:
    """A network of round segments evaluated in native float64.

    Pass an (N, 2, 3) array of endpoint coordinates, a positive scalar radius or
    (N, 2) endpoint radii for linearly swept balls, and an optional nonnegative blend width.
    Supply periodic
    copies that intersect the sampling band when meshing a repeating box.
    """
    def __init__(self, segments: ArrayLike, radius: ArrayLike, *, blend: float = 0.0) -> None: ...
    def values(self, points: ArrayLike) -> NDArray[np.float64]:
        """Evaluate the field for an (N, 3) array of positions."""
    def gradient(self, x: float, y: float, z: float) -> list[float]:
        """Return the analytic gradient, with zero radial derivative on a strut axis."""

class CompiledField:
    """Immutable float64 evaluator and optional gradient, owning compiled code.

    Create with meshers.compile_field, or let meshers.generate prepare it automatically.
    """
    @property
    def has_gradient(self) -> bool:
        """Whether this evaluator contains a compiled gradient."""
    def __call__(self, x: float, y: float, z: float) -> float:
        """Evaluate one physical point."""
    @property
    def node_count(self) -> int:
        """Number of interned nodes in the compiled expression graph."""
    def gradient(self, x: float, y: float, z: float) -> list[float]:
        """Return the three first derivatives, or raise ValueError if unavailable."""
    def values(self, points: NDArray[np.float64]) -> NDArray[np.float64]:
        """Evaluate an (n, 3) float64 point array without a Python call per point."""
    @property
    def halfspaces(self) -> list[list[float]] | None:
        """Affine planes whose nonpositive sides define this convex field, if recognized."""
    @property
    def polyhedral_regions(self) -> tuple[list[list[float]], list[int]] | None:
        """Planes and region masks of a recognized Boolean polyhedral field."""
    @property
    def sdf_intersection(self) -> bool:
        """Whether the retained branches require a signed-distance consistency check."""
    def intersection_fields(self) -> list[CompiledField] | None:
        """Return cached fields for an intersection, or None for an unsupported expression."""

def compile_graph(
    nodes: Sequence[tuple[str, Sequence[int], float]],
    outputs: Sequence[int],
    constraint_outputs: Sequence[Sequence[int]] | None = None,
    *,
    retain_sdf: bool = False,
) -> CompiledField: ...

MAX_CONSTRAINTS: int
ADAPTIVE_POLYHEDRAL: bool
PERIODIC_POLYHEDRAL: bool
POLYHEDRAL_REGIONS: bool
RETAINED_INTERSECTIONS: bool
SDF_INTERSECTIONS: bool
ADAPTIVE_RETAINED_INTERSECTIONS: bool

def available_threads() -> int: ...
def automatic_threads(cells: Sequence[int]) -> int: ...
def face_components(
    tetrahedra: NDArray[np.int64],
    spline: PeriodicSplineField | None = None,
) -> int: ...
def edge_nodes(
    nodes: int,
    cells: NDArray[np.int64],
    faces: NDArray[np.int64],
) -> dict[str, NDArray[np.int64]]: ...
def quadratic_volumes(
    points: NDArray[np.float64],
    tetrahedra: NDArray[np.int64],
) -> NDArray[np.float64]: ...
def generate_intersection(
    fields: Sequence[str | Field | CompiledField],
    mapping: Sequence[str | Field | CompiledField] | None,
    bounds: Sequence[Sequence[float]],
    cells: Sequence[int],
    periodic: Sequence[bool],
    closed: Sequence[bool],
    minimum_quality: float,
    budget: int,
    passes: int,
    snap: float,
    batch_size: int,
    cancel: CancellationToken | None,
) -> _IntersectionResult: ...
def _periodic_affine_traces(
    planes: Sequence[Sequence[float]],
    bounds: Sequence[Sequence[float]],
    periodic: Sequence[bool],
    regions: Sequence[int] | None = None,
) -> bool: ...
def adapt_intersection(
    fields: Sequence[str | Field | CompiledField],
    points: NDArray[np.float64],
    tetrahedra: NDArray[np.int64],
    masks: NDArray[np.uint32],
    bounds: Sequence[Sequence[float]],
    tolerance: float,
    minimum_quality: float,
    budget: int,
    passes: int,
    adapt: tuple[float, float, float, float, int, float, float],
    seed_tolerance: float,
    batch_size: int,
    cancel: CancellationToken | None,
) -> _AdaptedIntersection: ...

class _CadResult(_GeometryArrays):
    boundary_tags: NDArray[np.uint32]
    diagnostics: dict[str, object]

def mesh_cad_prism(
    origin: Sequence[float],
    u: Sequence[float],
    v: Sequence[float],
    sweep: Sequence[float],
    xy: Sequence[Sequence[float]],
    segments: Sequence[Sequence[int]],
    side_tags: Sequence[int],
    cap_tags: Sequence[int],
    size: float,
    max_tetrahedra: int,
    cylinders: Sequence[tuple[int, Sequence[float], float]] | None = None,
    axial_layers: int | None = None,
    graded_planar_tags: Sequence[int] | None = None,
    lattice: bool = False,
    rim_growth: float | None = None,
    corner_sizing: tuple[Sequence[int], float, float] | None = None,
) -> _CadResult: ...
def mesh_cad_revolution(
    origin: Sequence[float],
    axis: Sequence[float],
    radial: Sequence[float],
    rz: Sequence[Sequence[float]],
    segments: Sequence[Sequence[int]],
    side_tags: Sequence[int],
    seam_angles: Sequence[float],
    size: float,
    max_tetrahedra: int,
    minimum_sectors: int,
    torus: tuple[float, float, float] | None = None,
    quadratic_sleeve: bool = False,
    phases: Sequence[float] | None = None,
) -> _CadResult: ...

class _NativeCadResult(TypedDict):
    points: NDArray[np.float64]
    cells: NDArray[np.int64]
    surface: NDArray[np.int64]
    boundary_tags: NDArray[np.uint32]
    constraint_masks: NDArray[np.uint32] | None
    constraint_names: list[str]
    diagnostics: str

def generate_assembly(path: Path, size: float, max_tetrahedra: int, bridge_path: Path) -> dict: ...
def generate_cad(
    path: Path,
    method: str,
    size: float,
    max_tetrahedra: int,
    order: int,
    chord_tolerance: float | None,
    axial_layers: int | None,
    rim_growth: float | None,
    reentrant_sizing: tuple[float, float] | None,
    bridge_path: Path,
) -> _NativeCadResult: ...

class _NativeCadSurface(TypedDict):
    points: NDArray[np.float64]
    triangles: NDArray[np.int64]
    face_tags: NDArray[np.uint32]
    diagnostics: str

def generate_cad_surface(
    path: Path,
    size: float,
    tolerance: float | None,
    min_size: float | None,
    gradation: float,
    iterations: int,
    feature_angle: float,
    max_triangles: int,
    bridge_path: Path,
) -> _NativeCadSurface: ...

NO_PARTICLE: int

class ParticleBuilder:
    """Collect spheres and sampled shapes with optional repeated clump IDs."""
    def add_spheres(
        self,
        centers: ArrayLike,
        radii: ArrayLike,
        ids: ArrayLike | None = None,
    ) -> None: ...
    def add_shape(
        self,
        samples: NDArray[np.float64],
        origin: ArrayLike,
        spacing: ArrayLike,
    ) -> int: ...
    def add_instances(
        self,
        shape: int,
        rotations: ArrayLike,
        translations: ArrayLike,
        ids: ArrayLike | None = None,
    ) -> None: ...
    def set_periodic(self, bounds: ArrayLike, periodic: Sequence[bool]) -> None: ...
    def build(self) -> ParticleField: ...

class ParticleField:
    """Immutable native field. Samples beyond reach return NO_PARTICLE."""
    @property
    def reach(self) -> float: ...
    def __len__(self) -> int: ...
    def nearest(self, points: ArrayLike) -> tuple[list[float], list[int]]: ...
    def gradient(self, point: ArrayLike) -> list[float]: ...

class _PatchResult(TypedDict):
    points: NDArray[np.float64]
    triangles: NDArray[np.int64]
    patches: NDArray[np.uint32]
    diagnostics: dict[str, float | int | None]

def remesh_patches(
    points: ArrayLike,
    triangles: ArrayLike,
    patches: ArrayLike,
    length: float,
    *,
    iterations: int = 10,
    feature_angle: float = 0.0,
) -> _PatchResult: ...

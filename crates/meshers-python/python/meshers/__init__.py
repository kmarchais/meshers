# Copyright (c) 2026 Kevin Marchais

"""Direct meshing of bounded implicit solids. CPU float64; Python 3.11+."""

from ._meshers import (
    MAX_CONSTRAINTS,
    NO_PARTICLE,
    CancellationToken,
    CancelledError,
    CompiledField,
    MeshingError,
    ParticleBuilder,
    ParticleField,
    StrutField,
    remesh_patches,
)
from .cad import generate_assembly, generate_cad, generate_cad_surface
from .expression import TraceError as TraceError
from .expression import compile_field
from .intersection import ADAPTIVE_MAPPED_INTERSECTIONS as ADAPTIVE_MAPPED_INTERSECTIONS
from .intersection import CLOSED_MAPPED_SEAMS as CLOSED_MAPPED_SEAMS
from .intersection import adapt_intersection, generate_intersection
from .laguerre import Partition, partition_laguerre
from .mesh import HexMesh, Mesh
from .surface import SURFACE_MESHING_AVAILABLE, SurfaceMesh, generate_surface
from .transfer import CellOverlaps, UnmappedPointsError, transfer
from .volume import Field, generate

__all__ = [
    "MAX_CONSTRAINTS",
    "NO_PARTICLE",
    "SURFACE_MESHING_AVAILABLE",
    "CancellationToken",
    "CancelledError",
    "CellOverlaps",
    "CompiledField",
    "Field",
    "HexMesh",
    "Mesh",
    "MeshingError",
    "ParticleBuilder",
    "ParticleField",
    "Partition",
    "StrutField",
    "SurfaceMesh",
    "UnmappedPointsError",
    "adapt_intersection",
    "compile_field",
    "generate",
    "generate_assembly",
    "generate_cad",
    "generate_cad_surface",
    "generate_intersection",
    "generate_surface",
    "partition_laguerre",
    "remesh_patches",
    "transfer",
]

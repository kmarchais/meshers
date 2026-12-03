# Copyright (c) 2026 Kevin Marchais
"""Check Tet4 rim sizing under tube pressure against the analytic Lamé stress tensor."""

# ruff: file-ignore[private-member-access] - reuse the pressure solver and benchmark audits.
import tempfile
from pathlib import Path
from time import perf_counter

import cad_notch_fedoo as study
import gmsh
import meshers
import numpy as np
from scipy.stats import qmc
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOHDF import vtkHDFReader

from benchmarks.cad import metrics
from demos.solver import cad_tube as tube
from tools import cad_benchmark as cad

PROBE_POWER = 12
DISTANCE_TOL_MM = 0.01
VOLUME_RTOL = 0.001
RESPONSE_RTOL = 0.01


def _lame_tensor(xyz: np.ndarray) -> np.ndarray:
    """Return the plane-strain stress in Cartesian coordinates at each point."""
    radial = xyz.copy()
    radial[:, 2] = 0
    r = np.linalg.norm(radial, axis=1)
    n = radial / r[:, None]
    a = tube.PRESSURE * tube.INNER**2 / (tube.OUTER**2 - tube.INNER**2)
    b = a * tube.OUTER**2 / r**2
    sigma = (a + b)[:, None, None] * np.diag([1, 1, 0])
    sigma -= 2 * b[:, None, None] * n[:, :, None] * n[:, None, :]
    sigma[:, 2, 2] = 2 * tube.POISSON * a
    return sigma


def _stress_at_probes(
    points: np.ndarray,
    cells: np.ndarray,
    u: np.ndarray,
) -> tuple[dict[str, float | None], dict[str, int]]:
    s, t, v = qmc.Sobol(3, scramble=True, seed=9137).random_base2(PROBE_POWER).T
    angle = 2 * np.pi * t
    # Sample both inset regions uniformly by volume. Keep any missing probes explicit.
    results, missing = {}, {}
    for region, lower, upper in (("solid", 3.01, 4.98), ("bore rim", 3.01, 3.40)):
        r = np.sqrt(lower**2 + s * (upper**2 - lower**2))
        z = tube.HEIGHT * v
        if region == "bore rim":
            # Half the probes lie within 0.4 mm of each cap.
            z = np.where(2 * v < 1, 0.8 * v, tube.HEIGHT - 0.8 * (v - 0.5))
        xyz = np.column_stack((r * np.cos(angle), r * np.sin(angle), z))
        try:
            _, grad, _ = study._tet_solution_at(points, cells, u, xyz)
        except ValueError as exc:
            if not str(exc).endswith(" common probes outside the Tet4s"):
                raise
            missing[region] = int(str(exc).split()[0])
            results[region] = None
            continue
        missing[region] = 0
        mu = tube.YOUNG / (2 * (1 + tube.POISSON))
        lam = 2 * mu * tube.POISSON / (1 - 2 * tube.POISSON)
        dilation = grad.trace(axis1=1, axis2=2)[:, None, None]
        stress = mu * (grad + grad.transpose(0, 2, 1)) + lam * dilation * np.eye(3)
        results[region] = study.fields.relative_rms(stress, _lame_tensor(xyz))
    return results, missing


def worker(case: dict) -> dict:  # ruff: ignore[too-many-locals] - one isolated timing.
    """Return one frozen mesh's costs, pressure response, local stresses and geometry.

    Raises:
        ValueError: The fixture changed or the requested mesher is unknown.
        TypeError: The mesher returned an incompatible cell type.
    """
    path = cad.FIXTURES / f"tube.{case['format']}"
    size, sag = case["size"], case["wall"]
    digest = cad._digest(path)
    if digest != cad._hashes()[path.name]:
        msg = f"Fixture SHA-256 mismatch for {path.name}"
        raise ValueError(msg)
    start = perf_counter()
    if case["route"] == "lattice-prism":
        m = meshers.generate_cad(
            path,
            method="lattice-prism",
            size=size,
            chord_tolerance=sag,
            rim_growth=case.get("growth"),
        )
        if not isinstance(m, meshers.Mesh):
            msg = "The tube study requires a tetrahedral mesh"
            raise TypeError(msg)
        points, cells, faces, tags = m.points, m.tetrahedra, m.surface, m.boundary_tags
    elif case["route"] == "gmsh-hxt":
        points, cells, faces, tags = cad._gmsh_arrays(
            gmsh,
            path,
            size,
            "gmsh-hxt",
            sag,
            import_options=study.transfer.plate.IMPORT_OPTIONS,
        )
        m = meshers.Mesh(points, cells, faces, tags, (), {})
    else:
        msg = f"Unknown tube mesher {case['route']}"
        raise ValueError(msg)
    generation = perf_counter() - start
    with tempfile.TemporaryDirectory() as temp:
        file = Path(temp) / "skin.vtkhdf"
        m.write_vtkhdf(file, surface=True)
        reader = vtkHDFReader()
        reader.SetFileName(str(file))
        reader.Update()
        skin = reader.GetOutput()
        read_faces = vtk_to_numpy(skin.GetCells().GetConnectivityArray()).reshape(-1, 3)
        read_tags = vtk_to_numpy(skin.GetCellData().GetArray("BoundaryTag"))
        np.testing.assert_array_equal(vtk_to_numpy(skin.GetPoints().GetData()), points)
        np.testing.assert_array_equal(read_faces, faces)
        np.testing.assert_array_equal(read_tags, tags)
        bore, caps, ids = tube._patches(points, *tube._exterior(cells, read_faces, read_tags))
        u, expansion, stats = tube._pressure_solution(points, cells, bore, caps)
    mesh_and_fea = perf_counter() - start
    stress, missing = _stress_at_probes(points, cells, u)
    geometry = metrics.measure("tube", points, cells, faces, tags)
    reference = tube._lame_bore_expansion()
    error = abs(expansion / reference - 1)
    reference_energy = tube.PRESSURE * reference / 2
    energy_error = abs(stats["energy_Nmm"] / reference_energy - 1)
    work_defect = abs(2 * stats["energy_Nmm"] - tube.PRESSURE * expansion)
    passed = (
        geometry["valid"]
        and geometry["two_sided_max_mm"] <= DISTANCE_TOL_MM
        and geometry["relative_volume_error"] <= VOLUME_RTOL
        and stats["cg_status"] == 0
        and stats["absolute_residual_n"] <= tube.RESIDUAL_ATOL
        and error <= RESPONSE_RTOL
        and energy_error <= RESPONSE_RTOL
    )
    return dict(
        cells=len(cells),
        nodes=len(points),
        faces=len(faces),
        sha256=digest,
        tags=ids,
        generation_s=generation,
        mesh_and_fea_s=mesh_and_fea,
        pipeline_s=perf_counter() - start,
        **stats,
        bore_expansion_mm3=expansion,
        reference_bore_expansion_mm3=reference,
        expansion_error=error,
        reference_energy_Nmm=reference_energy,
        energy_error=energy_error,
        pressure_work_defect_Nmm=work_defect,
        stress_rms=stress,
        stress_probes_per_region=2**PROBE_POWER,
        unlocated_stress_probes=missing,
        geometry=geometry,
        peak_bytes=tube._peak_rss_bytes(),
        passed=["pressure"] if passed else [],
    )

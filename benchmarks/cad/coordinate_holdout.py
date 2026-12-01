"""Measure one uninstrumented extension in a fresh Linux process."""

import hashlib
import json
import resource
import sys
from pathlib import Path
from time import perf_counter

import meshers
import numpy as np


def measure(path):
    tube = "tube" in path.stem
    options = dict(method="annular" if tube else "prism", size=0.25, order=2)
    times = []
    for repeat in range(4):
        start = perf_counter()
        mesh = meshers.generate_cad(path, **options)
        times.append(perf_counter() - start)
        if repeat == 0:
            peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if repeat < 3:
            del mesh

    import gmsh
    from benchmarks.cad.profile_tet10 import _metrics
    from demos.solver.cad_tube_quadratic import quadratic_exterior

    quadratic_exterior(mesh.points, mesh.tetrahedra, mesh.surface, mesh.boundary_tags)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    entity = gmsh.model.addDiscreteEntity(3)
    gmsh.model.mesh.addNodes(3, entity, np.arange(1, len(mesh.points) + 1), mesh.points.ravel())
    order = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
    gmsh.model.mesh.addElementsByType(entity, 11, [], (mesh.tetrahedra[:, order] + 1).ravel())
    geometry = _metrics("tube" if tube else "notch")
    gmsh.finalize()
    assert geometry["minimum_det"] > 0 and geometry["relative_volume_error"] < 1e-6
    cells = len(mesh.tetrahedra)
    assert len(meshers.generate_cad(path, **options, max_tetrahedra=cells).tetrahedra) == cells
    try:
        meshers.generate_cad(path, **options, max_tetrahedra=cells - 1)
    except Exception as exc:
        assert "budget" in str(exc) or "max_tetrahedra" in str(exc)
    else:
        raise AssertionError("under-budget mesh accepted")
    hashes = {
        k: hashlib.sha256(v).hexdigest() for k, v in vars(mesh).items() if isinstance(v, np.ndarray)
    }
    hashes["pairs"] = [hashlib.sha256(v).hexdigest() for v in mesh.periodic_pairs]
    return dict(times=times, peak_kib=peak, hashes=hashes, geometry=geometry)


if __name__ == "__main__":
    print(json.dumps(measure(Path(sys.argv[1]))))

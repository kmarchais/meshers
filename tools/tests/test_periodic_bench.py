# Copyright (c) 2026 Kevin Marchais

"""Known-answer controls for the independent measurements of the periodic bench."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "demos" / "solver"))
pytest.importorskip("pyvista")
pytest.importorskip("meshers")
import meshers
import periodic_bench as bench


def test_regular_tetrahedron_shape():
    points = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], dtype=float)
    volume, quality, dihedral = bench.tet_shapes(points, np.array([[0, 2, 1, 3]]))
    assert volume[0] == pytest.approx(8 / 3)
    assert quality[0] == pytest.approx(1)
    assert dihedral == pytest.approx(np.degrees(np.arccos(1 / 3)))
    assert bench.tet_shapes(points, np.array([[0, 1, 2, 3]]))[0][0] < 0


def test_sliver_has_poor_quality_and_extreme_dihedrals():
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.01]], dtype=float)
    _, quality, dihedral = bench.tet_shapes(points, np.array([[0, 1, 2, 3]]))
    assert quality[0] < 0.02
    assert dihedral.min() < 2
    assert dihedral.max() > 178


@pytest.mark.parametrize("scale", [1.0, 7.0])
def test_mesh_to_wall_measures_a_chord_whatever_the_field_scaling(scale):
    radius = 0.3

    def sphere(p):
        return scale * ((p**2).sum(axis=1) - radius**2)

    points = radius * np.eye(3)
    distance = bench.mesh_to_wall(sphere, points, np.array([[0, 1, 2]]))
    assert distance[0] == pytest.approx(radius * (1 - 1 / np.sqrt(3)), rel=1e-6)


def test_wall_reference_lies_on_the_wall_inside_the_cell():
    field = bench.CASES["sphere"]
    reference = bench.wall_reference(field, grid=24)
    assert len(reference) > 1000
    assert abs(reference).max() <= 0.5
    assert abs(field(reference)).max() < 1e-8


def test_wall_to_mesh_sees_a_missing_feature():
    field = bench.spheres(np.array([[-0.2, 0, 0], [0.2, 0, 0]]), 0.1)
    reference = bench.wall_reference(field, grid=24)
    points = np.array([[-0.3, 0, 0], [-0.2, 0.1, 0], [-0.2, 0, 0.1]])
    distance = bench.wall_to_mesh(reference, points, np.array([[0, 1, 2]]))
    assert distance.max() > 0.3


@pytest.mark.parametrize(
    ("cells", "adapt", "baseline_distance"),
    [(12, False, 0.011871958), (24, True, 0.011054222)],
    ids=["uniform-12", "adaptive-24"],
)
def test_spinodoid_wall_coverage_near_periodic_cap(cells, adapt, baseline_distance):
    field = bench.CASES["spinodoid-50"]
    tolerance = 0.02
    # Worst clipped-cell roots from independent 64- and 96-point-per-axis grids.
    roots = np.array(
        [
            [-0.4296875, -0.4696216981319594, -0.4921875],
            [-83 / 192, -0.47814016599537956, -95 / 192],
        ],
    )
    assert np.abs(field(roots)).max() < 1e-8
    mesh = meshers.generate(
        bench.Counter(field),
        bounds=(-0.5, 0.5) * 3,
        periodic=(True,) * 3,
        cells=cells,
        adapt=adapt,
        minimum_quality=0.1,
        geometry_tolerance=tolerance,
        threads=1,
        compile_expression=False,
    )
    wall = bench.wall_facets(mesh.points, mesh.surface)
    on_64, on_96 = bench.wall_to_mesh(roots, mesh.points, wall)
    # Apply the suite's drift allowance to the pre-stack mesh on this recipe.
    assert on_64 <= baseline_distance + bench.DISTANCE_DRIFT * tolerance
    assert on_96 <= tolerance


def test_spinodoid_adaptation_preserves_shape_and_cost():
    tolerance = 0.02
    record = bench.measure("spinodoid-30", 24, adapt=True, tolerance=tolerance, quality=0.1)
    assert "rejected" not in record, record.get("rejected")
    assert record["missed_limits"] == []
    if sys.platform == "win32" and record["mesher"]["adaptation_abandoned"]:
        # The Windows baseline needed a lattice fallback for five low-angle
        # tets on a clipped edge. Keep the fallback's physical quality and distances.
        assert record["tetrahedra"] <= 62_998 * (1 + bench.SIZE_DRIFT)
        assert record["quality"]["minimum"] >= 0.19512939275172939 - bench.QUALITY_DRIFT
        assert record["mesh_to_wall"] <= 0.005578951045875315 + bench.DISTANCE_DRIFT * tolerance
        assert record["wall_to_mesh"] <= 0.0035183675814056837 + bench.DISTANCE_DRIFT * tolerance
    else:
        # Adapted route (Linux, macOS, and Windows when adaptation qualifies):
        # match the checked-in adapted baseline in demos/solver/periodic-bench/baseline.json.
        assert not record["mesher"]["adaptation_abandoned"]
        assert record["tetrahedra"] <= 5932 * (1 + bench.SIZE_DRIFT)
        assert record["quality"]["minimum"] >= 0.2162777902763006 - bench.QUALITY_DRIFT
        assert record["mesh_to_wall"] <= 0.009058624642758216 + bench.DISTANCE_DRIFT * tolerance
        assert record["wall_to_mesh"] <= 0.007905702911337872 + bench.DISTANCE_DRIFT * tolerance


def test_reference_volume_of_a_sphere():
    volume = bench.reference_volume(bench.CASES["sphere"], grid=64)
    assert volume == pytest.approx(4 / 3 * np.pi * 0.35**3, rel=2e-3)


def test_cap_mismatch_separates_inexact_and_missing_images():
    low = np.array([[-0.5, 0.1, 0.2], [-0.5, 0.3, 0.2], [-0.5, 0.1, 0.4]])
    points = np.concatenate([low, low + np.array([1.0, 0, 0])])
    surface = np.array([[0, 1, 2], [3, 5, 4]])
    assert bench.cap_mismatch(points, surface) == (0, 0, 0.0)
    points[4, 2] = np.nextafter(0.2, 1)
    unmatched, inexact, offset = bench.cap_mismatch(points, surface)
    assert (unmatched, inexact) == (0, 2)
    assert 0 < offset < 1e-15
    points[4, 2] = 0.25
    assert bench.cap_mismatch(points, surface)[:2] == (2, 0)
    # A wall facet that only touches the face is not a cap.
    assert bench.cap_mismatch(points, np.array([[0, 1, 5]])) == (0, 0, 0.0)


def test_every_case_is_periodic_and_has_solid_and_void():
    probes = np.random.default_rng(5).uniform(-0.5, 0.5, (4000, 3))
    for name, field in bench.CASES.items():
        values = field(probes)
        assert (values < 0).any(), name
        assert (values > 0).any(), name
        shifted = field(probes + np.array([1.0, -1.0, 1.0]))
        assert np.allclose(values, shifted, atol=1e-9), name


def test_measure_records_a_good_mesh_and_a_rejection():
    good = bench.measure("sphere", 12, adapt=False, tolerance=0.02, quality=0.1)
    assert good["missed_limits"] == []
    assert good["unmatched_cap_nodes"] == 0
    assert good["wall_to_mesh"] < 0.02
    assert good["field_points"] > 0
    rejected = bench.measure("sphere", 12, adapt=False, tolerance=1e-5, quality=0.1)
    assert "sampled geometry error" in rejected["rejected"]


def test_suite_configurations_are_distinct_and_known():
    suite = bench.suite()
    assert len(set(suite)) == len(suite)
    assert {name for name, _, _ in suite} == set(bench.CASES)
    assert {cells for _, cells, _ in suite} == {12, 16, 24}


def test_regressions_compare_a_record_with_its_baseline():
    reference = bench.measure("sphere", 12, adapt=False, tolerance=0.02, quality=0.1)
    assert bench.regressions(reference, reference) == []
    worse = {**reference, "quality": {**reference["quality"], "minimum": 0.2}}
    worse["wall_to_mesh"] = reference["wall_to_mesh"] + 0.01
    worse["missed_limits"] = ["dihedral"]
    assert bench.regressions(worse, reference) == [
        "now misses dihedral",
        "minimum quality",
        "wall_to_mesh",
    ]
    rejected = {"case": "sphere", "rejected": "sampled geometry error"}
    assert bench.regressions(rejected, reference) == ["now rejected: sampled geometry error"]
    assert bench.regressions(reference, rejected) == []


def test_a_configuration_missing_from_the_baseline_fails_the_run(tmp_path, monkeypatch):
    baseline = tmp_path / "baseline.json"
    arguments = ["periodic_bench", "--case", "sphere", "--cells", "12", "--tolerance", "0.02"]
    monkeypatch.setattr(sys, "argv", [*arguments, "--output", str(baseline)])
    assert bench.main() == 0
    monkeypatch.setattr(sys, "argv", [*arguments, "--baseline", str(baseline)])
    assert bench.main() == 0
    baseline.write_text("[]\n", encoding="utf8")
    assert bench.main() == 1

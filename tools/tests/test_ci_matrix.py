# Copyright (c) 2026 Kevin Marchais

"""Check which platforms and release artifacts a change exercises."""

import json
from itertools import product

import pytest

from tools.ci_matrix import matrices, pr_scope, select_scope


@pytest.mark.parametrize(
    "path",
    [
        ".github/workflows/release.yml",
        ".github/actions/occt-sdk/action.yml",
        "Cargo.lock",
        "crates/meshers-python/pyproject.toml",
        "crates/meshers-python/README.md",
        "crates/meshers-python/python/meshers/cad.py",
        "crates/meshers-cad/occt/CMakeLists.txt",
        "crates/meshers-cad/native/cad.cpp",
        "crates/meshers-cad/build.rs",
        "crates/meshers-capi/include/meshers.h",
        "tools/install_capi.py",
    ],
)
def test_sensitive_path_wins_in_a_mixed_pr(path):
    assert pr_scope(["README.md", "crates/meshers-core/src/lib.rs", path]) == "full"


def test_only_documentation_skips_the_matrix():
    docs = ["docs/site/assets/mesh.svg", "CONTRIBUTING.md", "zensical.toml"]
    assert pr_scope(docs) == "docs"
    assert pr_scope([*docs, "crates/meshers-core/src/lib.rs"]) == "pr"
    assert pr_scope(["benchmarks/schwarz-delaunay/resident/Cargo.toml"]) == "pr"
    assert pr_scope([]) == "pr"


@pytest.mark.parametrize("event", ["push", "workflow_dispatch"])
def test_standalone_runs_keep_every_platform(monkeypatch, event):
    monkeypatch.setenv("GITHUB_EVENT_NAME", event)
    assert select_scope() == "full"


def test_full_ci_label_overrides_the_diff(monkeypatch, tmp_path):
    event = tmp_path / "event.json"
    labels = [{"name": "documentation"}, {"name": "full-ci"}]
    event.write_text(json.dumps({"pull_request": {"labels": labels}}), encoding="utf-8")
    monkeypatch.setenv("GITHUB_EVENT_NAME", "pull_request")
    monkeypatch.setenv("GITHUB_EVENT_PATH", str(event))
    assert select_scope() == "full"


@pytest.mark.parametrize("scope", ["pr", "full"])
def test_platforms_and_interpreters(scope):
    systems, bindings = matrices(scope)
    platforms = ("ubuntu-latest", "windows-latest", "macos-latest")
    assert systems == (platforms if scope == "full" else ("ubuntu-latest",))
    expected = set(product(platforms, ("3.11", "3.15")))
    if scope == "pr":
        expected -= {("windows-latest", "3.15"), ("macos-latest", "3.15")}
    pairs = [(job["os"], job["python"]) for job in bindings]
    assert len(pairs) == len(expected)
    assert set(pairs) == expected

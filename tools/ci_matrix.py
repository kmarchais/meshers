# Copyright (c) 2026 Kevin Marchais

"""Select the GitHub Actions matrix from the PR's changes since its merge base."""

import json
import os
from fnmatch import fnmatchcase
from pathlib import Path
from typing import Literal

from tools.commands import run_command

Scope = Literal["docs", "pr", "full"]
LINUX = "ubuntu-latest"
PLATFORMS = (LINUX, "windows-latest", "macos-latest")

# fnmatchcase matches across slashes. Keep manifests in standalone benchmarks out.
FULL_CI = (
    ".github/*",
    ".cargo/*",
    "Cargo.*",
    "rust-toolchain*",
    "pyproject.toml",
    "uv.lock",
    "crates/*/Cargo.*",
    "crates/*/build.rs",
    "crates/meshers-cad/native/*",
    "crates/meshers-cad/occt/*",
    "crates/meshers-cad/src/native.rs",
    "crates/meshers-capi/*",
    "crates/meshers-python/pyproject.toml",
    "crates/meshers-python/LICENSE",
    "crates/meshers-python/README.md",
    "crates/meshers-python/THIRDPARTY.json",
    "crates/meshers-python/licenses/*",
    "crates/meshers-python/python/meshers/cad.py",
    "crates/meshers-python/src/cad.rs",
    "tools/ci_matrix.py",
    "tools/install_capi.py",
)


def pr_scope(paths: list[str]) -> Scope:
    """Choose tests for both sides of any renames.

    Returns:
        The broadest scope required by any changed file.
    """
    if any(fnmatchcase(path, pattern) for path in paths for pattern in FULL_CI):
        return "full"
    if paths and all(
        path.startswith("docs/") or path.endswith(".md") or path == "zensical.toml"
        for path in paths
    ):
        return "docs"
    return "pr"


def select_scope() -> Scope:
    """Read the event that triggered this run.

    Returns:
        Full coverage on main, manual runs and labelled PRs, otherwise the scope of the diff.
    """
    if os.environ["GITHUB_EVENT_NAME"] != "pull_request":
        return "full"
    event = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text(encoding="utf-8"))
    pr = event["pull_request"]
    if any(label["name"].casefold() == "full-ci" for label in pr["labels"]):
        return "full"
    # Include both sides of renames, including moves out of a sensitive directory.
    diff = run_command(
        "git",
        "diff",
        "--name-only",
        "--no-renames",
        "-z",
        f"{pr['base']['sha']}...{pr['head']['sha']}",
        stdout_encoding="utf-8",
    )
    return pr_scope(diff.stdout.split("\0")[:-1])


def matrices(scope: Scope) -> tuple[tuple[str, ...], list[dict[str, str]]]:
    """Keep every Python 3.11 job, including the Windows-only regression checks.

    Returns:
        The Rust and C platforms and the Python binding combinations.
    """
    platforms = PLATFORMS if scope == "full" else (LINUX,)
    bindings = [
        {"os": platform, "python": version}
        for platform in PLATFORMS
        for version in ("3.11", "3.15")
        if scope == "full" or platform == LINUX or version == "3.11"
    ]
    return platforms, bindings


if __name__ == "__main__":
    scope = select_scope()
    platforms, bindings = matrices(scope)
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        output.write(f"scope={scope}\n")
        output.write(f"os={json.dumps(platforms)}\n")
        output.write(f"bindings={json.dumps(bindings)}\n")

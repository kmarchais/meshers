# Copyright (c) 2026 Kevin Marchais

"""Shared source paths and progress reporting for standalone and queued checks."""

import json
import os
import shutil
import subprocess  # ruff: ignore[suspicious-subprocess-import] - invoke local proof tools
from contextlib import nullcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CORE = ROOT / "crates/meshers-core/src"

if not __debug__:
    msg = "Run verification with Python assertions enabled."
    raise RuntimeError(msg)


def phases(**weights: int):
    if "PUEUE_GROUP" in os.environ:
        from pueue_progress import Job  # ruff: ignore[import-outside-top-level] - workstation queue only

        return Job(parts=weights)
    return nullcontext()


def part(job, name):
    return job.part(name) if job else nullcontext()


def execute(args, *, check, **options: object):
    # All arguments come from this suite. Never invoke a shell.
    exe = shutil.which(args[0])
    if not exe:
        raise FileNotFoundError(args[0])
    return subprocess.run([exe, *args[1:]], check=check, **options)  # ruff: ignore[subprocess-without-shell-equals-true] - fixed tools


def function(source, name):
    """Return one top-level Rust function, including its original body."""
    start = source.index(f"fn {name}(")
    return source[start : source.index("\n}", start) + 2]


def workspace(stage):
    # Copy only what Cargo needs to build a meshers-core example with the
    # original lockfile. No instrumentation enters the working checkout.
    for name in ("Cargo.toml", "Cargo.lock"):
        shutil.copy(ROOT / name, stage)
    for name in ("core", "io", "cad", "capi"):
        folder = Path("crates") / f"meshers-{name}"
        (stage / folder / "src").mkdir(parents=True)
        for item in ("Cargo.toml", "src/lib.rs"):
            shutil.copy(ROOT / folder / item, stage / folder / item)
        if (ROOT / folder / "build.rs").is_file():
            shutil.copy(ROOT / folder / "build.rs", stage / folder)
    core = Path("crates/meshers-core")
    for folder in ("src", "examples"):
        shutil.copytree(ROOT / core / folder, stage / core / folder, dirs_exist_ok=True)
    return stage / core


def example(stage, source):
    name = "verify_" + source.stem
    shutil.copy(source, stage / "crates/meshers-core/examples" / f"{name}.rs")
    build = execute(
        [
            "cargo",
            "build",
            "--locked",
            "-j2",
            "-p",
            "meshers-core",
            "--example",
            name,
            "--message-format=json-render-diagnostics",
        ],
        cwd=stage,
        check=True,
        text=True,
        stdout=subprocess.PIPE,
    )
    return next(
        entry["executable"]
        for entry in map(json.loads, build.stdout.splitlines())
        if entry["reason"] == "compiler-artifact" and entry["target"]["name"] == name
    )

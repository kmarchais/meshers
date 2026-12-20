# Copyright (c) 2026 Kevin Marchais

"""Build the Meshers C library in release mode and install it under a prefix.

The prefix receives ``include/meshers.h``, the static and shared libraries and the
CMake package files that ``find_package(meshers CONFIG)`` reads.
"""

import argparse
import json
import shutil
import sys
import tomllib
from pathlib import Path
from typing import Any

if __package__:
    from .commands import CalledProcessError, run_command
else:
    from commands import CalledProcessError, run_command

ROOT = Path(__file__).resolve().parents[1]
CRATE = ROOT / "crates/meshers-capi"
NATIVE_NOTE = "native-static-libs:"

# File names of each library by platform, with the directory they are installed in.
STATIC = {"meshers.lib": "lib", "libmeshers.a": "lib"}
MACOS_SHARED = "libmeshers.dylib"
SHARED = {"meshers.dll": "bin", "libmeshers.so": "lib", MACOS_SHARED: "lib"}
IMPORT = {"meshers.dll.lib": "lib", "libmeshers.dll.a": "lib"}

VERSION_FILE = """\
# Written by tools/install_capi.py. Before 1.0, releases with the same minor
# version are compatible.
set(PACKAGE_VERSION "{version}")
if(NOT PACKAGE_FIND_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
elseif(PACKAGE_FIND_VERSION VERSION_GREATER PACKAGE_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
elseif(NOT "${{PACKAGE_FIND_VERSION_MAJOR}}.${{PACKAGE_FIND_VERSION_MINOR}}" STREQUAL "{series}")
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
else()
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
  if(PACKAGE_FIND_VERSION VERSION_EQUAL PACKAGE_VERSION)
    set(PACKAGE_VERSION_EXACT TRUE)
  endif()
endif()
"""

INSTALL_FILE = """\
# Written by tools/install_capi.py: what this prefix holds.
set(_meshers_version "{version}")
set(_meshers_static "{static}")
set(_meshers_shared "{shared}")
set(_meshers_import "{import_library}")
set(_meshers_native_libraries "{native}")
"""


def cargo_messages(output: str) -> list[dict[str, Any]]:
    """Return the JSON messages cargo wrote, one per line."""
    return [json.loads(line) for line in output.splitlines() if line.startswith("{")]


def build(*, default_features: bool) -> list[dict[str, Any]]:
    """Build the library, asking rustc for the system libraries of the static library.

    Returns:
        The messages of cargo, which hold the produced files and the note of rustc.

    Raises:
        SystemExit: The build failed; the compiler messages are on standard error.
    """
    features = [] if default_features else ["--no-default-features"]
    # On macOS the shared library would keep the path it was linked at as its
    # install name, and programs linked to the installed copy would look for it
    # in the build tree. An @rpath name lets them find it through their run path.
    # The argument reaches only the linker of the cdylib.
    link = (
        ["-C", f"link-arg=-Wl,-install_name,@rpath/{MACOS_SHARED}"]
        if sys.platform == "darwin"
        else []
    )
    try:
        output = run_command(
            "cargo",
            "rustc",
            "--locked",
            "--release",
            "--package",
            "meshers-capi",
            "--lib",
            "--message-format=json",
            *features,
            "--",
            "--print=native-static-libs",
            *link,
            cwd=ROOT,
            stdout_encoding="utf-8",
        ).stdout
    except CalledProcessError as error:
        for message in cargo_messages(error.stdout or ""):
            if message.get("reason") == "compiler-message":
                sys.stderr.write(message["message"].get("rendered") or "")
        raise SystemExit(error.returncode) from error
    return cargo_messages(output)


def native_libraries(messages: list[dict[str, Any]]) -> list[str] | None:
    """Return the link items rustc reported for the static library, if it did.

    A default C runtime request is left out: the application chooses its runtime.
    """
    for message in messages:
        if message.get("reason") != "compiler-message":
            continue
        text = message["message"].get("message", "")
        if not text.startswith(NATIVE_NOTE):
            continue
        items: list[str] = []
        words = iter(text.removeprefix(NATIVE_NOTE).split())
        for word in words:
            if word == "-framework":
                items.append(f"-framework {next(words)}")
            elif not word.lower().startswith(("/defaultlib:", "-defaultlib:")):
                items.append(word)
        return items
    return None


def artifacts(messages: list[dict[str, Any]]) -> list[Path]:
    """Return the files cargo produced for the library target."""
    files: list[Path] = []
    for message in messages:
        target = message.get("target", {})
        if (
            message.get("reason") == "compiler-artifact"
            and target.get("name") == "meshers"
            and "staticlib" in target.get("crate_types", [])
        ):
            files += [Path(name) for name in message["filenames"]]
    return files


def locate(names: dict[str, str], files: list[Path]) -> tuple[Path, str] | None:
    """Find the library with one of these names among the artifacts or next to them.

    Returns:
        The file and the directory of the prefix it is installed in.
    """
    for file in files:
        if file.name in names:
            return file, names[file.name]
    for directory in dict.fromkeys(file.parent for file in files):
        for name, destination in names.items():
            if (directory / name).is_file():
                return directory / name, destination
    return None


def install(prefix: Path, files: list[Path], native: list[str]) -> list[Path]:
    """Copy the header, the libraries and the CMake package files into the prefix.

    Returns:
        The installed files.

    Raises:
        SystemExit: Cargo produced neither a static nor a shared library.
    """
    version = tomllib.loads((ROOT / "Cargo.toml").read_text(encoding="utf-8"))["workspace"][
        "package"
    ]["version"]
    installed = [prefix / "include/meshers.h"]
    installed[0].parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(CRATE / "include/meshers.h", installed[0])
    relative = {}
    for key, names in (("static", STATIC), ("shared", SHARED), ("import_library", IMPORT)):
        found = locate(names, files)
        relative[key] = ""
        if found is not None:
            source, destination = found
            relative[key] = f"{destination}/{source.name}"
            (prefix / destination).mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, prefix / relative[key])
            installed.append(prefix / relative[key])
    if not relative["static"] and not relative["shared"]:
        msg = "cargo reported no static or shared library for meshers-capi"
        raise SystemExit(msg)
    package = prefix / "lib/cmake/meshers"
    package.mkdir(parents=True, exist_ok=True)
    shutil.copy2(CRATE / "cmake/meshers-config.cmake", package / "meshers-config.cmake")
    (package / "meshers-config-version.cmake").write_text(
        VERSION_FILE.format(version=version, series=".".join(version.split(".")[:2])),
        encoding="utf-8",
    )
    (package / "meshers-install.cmake").write_text(
        INSTALL_FILE.format(version=version, native=";".join(native), **relative),
        encoding="utf-8",
    )
    return [
        *installed,
        *(package / name for name in ("meshers-config.cmake", "meshers-config-version.cmake")),
        package / "meshers-install.cmake",
    ]


def main() -> None:
    """Build and install the library.

    Raises:
        SystemExit: The system libraries of the static library are not known.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True, help="installation directory")
    parser.add_argument(
        "--no-default-features",
        action="store_true",
        help="build without the surface functions",
    )
    parser.add_argument(
        "--native-libraries",
        help="system libraries of the static library, separated by spaces, "
        "instead of the ones rustc reports",
    )
    args = parser.parse_args()
    messages = build(default_features=not args.no_default_features)
    native = (
        args.native_libraries.split()
        if args.native_libraries is not None
        else native_libraries(messages)
    )
    if native is None:
        msg = (
            "rustc did not report the system libraries of the static library; "
            "pass them with --native-libraries"
        )
        raise SystemExit(msg)
    for path in install(args.prefix.resolve(), artifacts(messages), native):
        sys.stdout.write(f"{path.as_posix()}\n")


if __name__ == "__main__":
    main()

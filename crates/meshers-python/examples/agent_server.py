# Copyright (c) 2026 Kevin Marchais

"""Start a local stdio server on one trusted host-supplied result bundle."""

import argparse
import json
from pathlib import Path

from mcp.server.fastmcp import FastMCP
from meshers.agent import Session, register, register_generation


def main() -> None:
    """Expose a snapshot and generate independent mesh previews."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument(
        "--generated-output",
        type=Path,
        help="Save the last generated preview separately",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help="Enable edits and save the final revision on shutdown",
    )
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.output, args.generated_output) if p is not None]
    if any(p.exists() for p in paths) or len(set(paths)) != len(paths):
        parser.error("Choose distinct unused output paths")
    session = Session(json.loads(args.bundle.read_text(encoding="utf-8")))
    server = FastMCP("Meshers")
    register(server, session, edits=args.output is not None)

    generated: Session | None = None

    def retain(candidate: Session) -> None:
        nonlocal generated
        if args.generated_output is not None:
            generated = candidate

    register_generation(server, retain)
    server.run()
    if args.output is not None:
        with args.output.open("x", encoding="utf-8") as file:
            json.dump(session.call("snapshot"), file, allow_nan=False)
    if generated is not None:
        with args.generated_output.open("x", encoding="utf-8") as file:
            json.dump(generated.call("snapshot"), file, allow_nan=False)


if __name__ == "__main__":
    main()

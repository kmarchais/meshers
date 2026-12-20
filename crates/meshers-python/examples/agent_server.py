# Copyright (c) 2026 Kevin Marchais

"""Start a local stdio server on one trusted host-supplied result bundle."""

import argparse
import json
from pathlib import Path

from mcp.server.fastmcp import FastMCP
from meshers.agent import Session, generate_session, register


def main() -> None:
    """Expose a snapshot and generate independent mesh previews."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    args = parser.parse_args()
    session = Session(json.loads(args.bundle.read_text(encoding="utf-8")))
    server = FastMCP("Meshers")
    register(server, session)

    @server.tool()
    def generate(recipe: str, cells: int, tolerance: float, limit: int) -> dict:
        """Preview a new gyroid or schwarz_p unit cell, keeping the open mesh intact.

        Returns:
            Reproducible recipe and quality report.
        """
        candidate = generate_session(recipe, cells, tolerance, limit)
        return {
            "recipe": {"recipe": recipe, "cells": cells, "tolerance": tolerance, "limit": limit},
            "report": candidate.call("inspect"),
        }

    server.run()


if __name__ == "__main__":
    main()

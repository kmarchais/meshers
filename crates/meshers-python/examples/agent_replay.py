# Copyright (c) 2026 Kevin Marchais

"""Replay the saved notched plate through both adapters without a solver."""

import asyncio
import json
import sys
from pathlib import Path

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from meshers.agent import Session


async def replay(path: Path) -> None:
    """Compare every response and print the investigation as JSON lines.

    Raises:
        ValueError: A tool failed or the native and stdio results differ.
    """
    native = Session(json.loads(await asyncio.to_thread(path.read_text, encoding="utf-8")))
    server = StdioServerParameters(
        command=sys.executable,
        args=[str(Path(__file__).with_name("agent_server.py")), str(path)],
    )
    picked = {"picked": True}
    requests = [
        ("inspect", {"region": picked}),
        ("evaluate", {"metric": "traction", "region": picked}),
        ("find", {"metric": "traction", "low": 0.1}),
    ]
    windows = (
        [[2, 0, 0], [6, 2, 0.45]],
        [[2, 0, 3.55], [6, 2, 4]],
        [[1, 7.6, 0], [11, 8, 4]],
    )
    requests.extend(
        ("evaluate", {"metric": "traction", "region": {"bounds": bounds}}) for bounds in windows
    )
    async with stdio_client(server) as streams, ClientSession(*streams) as client:
        await client.initialize()
        for op, args in requests:
            response = await client.call_tool(op, args)
            if response.isError:
                raise ValueError(str(response.content))
            actual = response.structuredContent or json.loads(response.content[0].text)
            params = (
                {"metric": args["metric"], "range": [args["low"], None]} if op == "find" else args
            )
            if native.call(op, **params) != actual:
                msg = f"Different results for {op} {args}"
                raise ValueError(msg)
            print(json.dumps({"op": op, "arguments": args, "result": actual}))


if __name__ == "__main__":
    asyncio.run(replay(Path(sys.argv[1])))

"""Start an installed server as an MCP client would, and check it answers. Needs no API key.

Run with: python scripts/smoke_test.py COMMAND [ARGUMENT ...]
"""

import asyncio
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


async def main(command: str, *args: str) -> None:
    async with stdio_client(StdioServerParameters(command=command, args=list(args))) as streams:
        async with ClientSession(*streams) as session:
            await session.initialize()
            tools = (await session.list_tools()).tools
            guide = await session.read_resource("materials://guide/accuracy")
            result = await session.call_tool("get_structure_by_id", {"material_id": "not-an-id"})
    assert len(tools) >= 30, f"only {len(tools)} tools"
    assert "DFT" in guide.contents[0].text
    assert result.isError and "not a Materials Project ID" in result.content[0].text
    print(f"ok: {len(tools)} tools")


if __name__ == "__main__":
    asyncio.run(asyncio.wait_for(main(*sys.argv[1:]), timeout=60))

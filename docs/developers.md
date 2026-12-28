# How the code works

The server speaks the Model Context Protocol (MCP) over standard input and output. The assistant decides which tool to
call; the tool asks the Materials Project and returns text and plots.

```
assistant  →  tool (tools/)  →  Materials Project API
                   ↓
        analysis/, formatting.py, plotting.py
                   ↓
assistant  ←  short markdown + PNG images
```

## Where things are

| Path in `src/materials_project_mcp/` | Contents |
|---|---|
| `server.py` | Entry point: registers everything and starts the server, or runs `doctor` |
| `app.py` | The server object, the `@tool` decorator and the answer cache |
| `client.py` | Connection, ID checks and error messages |
| `tools/` | One module per topic |
| `analysis/` | Science code that does not depend on MCP |
| `formatting.py`, `plotting.py` | Tables, units and notes; figures to images |
| `resources.py` | Guides, material resources and prompts |
| `notebook.py` | Exported notebooks, and the `run` function they use |
| `phase_worker.py` | The process that runs Dara for `tools/phases.py` |
| `doctor.py` | Setup check |

## What `@tool` does

- Runs the function in a thread, so a slow download does not block other requests.
- Caches answers for one hour, unless you write `@tool(cached=False)`. Errors are not cached.
- Turns exceptions into messages that say what to do next.
- Keeps the plain function in `app.functions`, which notebooks call.

## Things that will surprise you

- **Any text decodes to a material ID.** The client turns `foo` into the ID of a real, unrelated material. Always call
  `check_id` on input.
- **IDs have two spellings.** `mp-149` and `mp-aaaaaaft` are the same material. Show them with `show_id`.
- **Some stored values are failed calculations,** such as moduli of millions of GPa. See `analysis/plausibility.py`.
- **matplotlib is shared between threads.** Only draw inside `with plotting():`.
- **Standard output carries the protocol.** A stray `print` breaks the connection. Use `logging`.
- **Dara never meets Ray.** `analysis/local_ray.py` stands in for it. If a new Dara version uses more of Ray, the tests
  that run Dara fail, and the missing function has to be added there.
- **The lock file has an older NumPy** than users without the `xrd` extra get, because Dara needs it.
- **Heavy libraries load late.** Import `mp_api` and `pymatgen` inside functions, so the server starts in under 2 s.

## Tests

| Command | What it covers |
|---|---|
| `uv run pytest --block-network` | Logic, recorded API responses, and that these docs match the code |
| `uv run pytest tests/test_phases.py` | Phase identification with Dara itself. Needs `uv sync --extra xrd` |
| `uv run python scripts/live_check.py` | Every tool against the live API. Needs a key |
| `uv run python scripts/smoke_test.py COMMAND` | An installed server, over a real MCP connection |

CI runs all of them on every pull request, except the live check, which runs weekly. It runs phase identification on
Linux, Windows and macOS.

## Documentation

`docs/tools.md` and `docs/accuracy.md` are made from the code. After changing a tool or the accuracy guide, run:

```bash
uv run python scripts/build_docs.py
```

To add a tool, follow [CONTRIBUTING.md](../CONTRIBUTING.md).

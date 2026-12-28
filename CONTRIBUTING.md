# Contributing

New to the code? Start with [how it works](docs/developers.md).

Thank you for helping. You do not need to write code: reports of wrong or confusing answers are
among the most useful contributions. Please use the issue forms.

## Set up

You need [uv](https://docs.astral.sh/uv/) and a free [Materials Project API key](https://materialsproject.org/api).

```bash
git clone https://github.com/benedictdebrah/materials-project-mcp
cd materials-project-mcp
uv sync
```

## Check your change

```bash
uv run ruff check .                      # lint
uv run pytest --block-network            # offline tests, with recorded responses
uv sync --extra xrd                      # adds phase identification (about 1 GB)
uv run pytest tests/test_phases.py       # phase identification with Dara itself
uv run python scripts/live_check.py      # every tool, live (needs MP_API_KEY and the xrd extra)
```

To try tools by hand, run `uv run mcp dev server/server.py`, which opens the MCP Inspector.

## Add a tool

1. Write a function with the `@tool` decorator in `src/materials_project_mcp/tools/`.
2. Give every number a unit, and add notes on what the reader should not conclude from it.
3. Return text and plots, never raw arrays.
4. Add it to `CHECKS` in `scripts/live_check.py` with something the answer must contain, to the
   tool guide in `resources.py`, and to `GROUPS` in `scripts/build_docs.py`. Then run
   `uv run python scripts/build_docs.py`.
5. Record its responses: `uv run pytest tests/test_recorded.py -k your_tool --record-mode=rewrite`.
   Keys are removed from recordings, but look through the file before you commit it.

Never commit an API key.

## Release (maintainers)

One-time setup:

1. On PyPI, add a pending trusted publisher: project `materials-project-mcp`, this repository,
   workflow `release.yml`, environment `pypi`.
2. In the repository settings, create the environment `pypi`.
3. Add the secret `MP_API_KEY`, which the weekly live check uses.

For each release, set the version in `pyproject.toml` and `CITATION.cff`, run `uv lock`, date the entry
in `CHANGELOG.md`, merge, then push a tag such as `v0.3.0`.

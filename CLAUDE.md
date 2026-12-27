# Working on this project

An MCP server for materials scientists, built on the Materials Project (MP) API.
The plan and roadmap are kept outside this repository. Do not add them back.

- Commits and pull requests are authored by the repository owner, with no Claude author, co-author or footer.
- One topic per branch and pull request, always into `main`. Never merge.
- Tools are in `src/materials_project_mcp/tools/`, resources and prompts in `resources.py`.
- Every tool needs an entry in `scripts/live_check.py` and passes it live before a commit.
- `docs/tools.md` and `docs/accuracy.md` are generated: run `uv run python scripts/build_docs.py`.
- Every number shown to a user needs a unit. Never return raw arrays or whole structures.
- Never commit an API key, or ask for one in chat.

```bash
uv sync                                  # install
uv run pytest --block-network            # offline tests, recorded responses
uv run ruff check .                      # lint
uv run python scripts/live_check.py      # every tool, live (needs MP_API_KEY)
uv run pytest tests/test_recorded.py --record-mode=rewrite   # record again
```

In a cloud session, use the `materials-project-mcp` environment. Its proxy adds the real
key, so set `MP_API_KEY` to 32 zeros.

# Working on this project

An MCP server for materials scientists, built on the Materials Project (MP) API.
`ROADMAP.md` says what and why. `PLAN.md` is the checklist: find the first unticked item,
do it, and tick it in the same pull request. Items marked **[person]** need the team.

- One milestone per branch and pull request, named after what it does. If the previous one
  is not merged yet, branch from it. Never merge.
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

import re
from pathlib import Path

import pytest

from scripts.build_docs import DOCS, pages

ROOT = DOCS.parent
PAGES = [ROOT / "README.md", ROOT / "CONTRIBUTING.md", *sorted(DOCS.glob("*.md"))]
REPOSITORY = "https://github.com/benedictdebrah/materials-project-mcp/blob/main/"


@pytest.mark.parametrize("filename", ["tools.md", "accuracy.md"])
def test_generated_pages_match_the_code(filename):
    text = (DOCS / filename).read_text(encoding="utf-8")
    assert text == pages()[filename], "Run: uv run python scripts/build_docs.py"


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.name)
def test_links_to_this_repository_work(page):
    for link in re.findall(r"\]\(([^)\s]+)\)", page.read_text(encoding="utf-8")):
        target, _, anchor = link.partition("#")
        if target.startswith(REPOSITORY):
            path = ROOT / target.removeprefix(REPOSITORY)
        elif "://" in target:
            continue
        else:
            path = page.parent / target if target else page
        assert path.exists(), link
        if anchor:
            headings = re.findall(r"^#+ (.+)$", Path(path).read_text(encoding="utf-8"), re.M)
            assert anchor in {re.sub(r"[^\w\- ]", "", h.lower()).replace(" ", "-") for h in headings}, link

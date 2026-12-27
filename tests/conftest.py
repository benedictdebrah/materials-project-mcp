"""Replay recorded Materials Project responses, so tests need no key or network.

To record again after changing what a tool requests (needs MP_API_KEY):
    uv run pytest tests/test_recorded.py --record-mode=rewrite
"""

import os
import tempfile

# The client only checks the key's length; recorded requests never use it.
os.environ.setdefault("MP_API_KEY", "0" * 32)

import pytest  # noqa: E402

KEEP_RESPONSE_HEADERS = {"content-type", "content-encoding", "location"}


def _strip_response(response):
    response["headers"] = {
        k: v for k, v in response["headers"].items() if k.lower() in KEEP_RESPONSE_HEADERS
    }
    return response


def _strip_request(request):
    request.headers = {}  # never store the API key
    return request


@pytest.fixture(scope="module")
def vcr_config():
    return {
        "before_record_request": _strip_request,
        "before_record_response": _strip_response,
        "decode_compressed_response": False,
        "allow_playback_repeats": True,
    }


@pytest.fixture(autouse=True)
def fresh_client_caches(tmp_path, monkeypatch):
    """Clear our cache and the client's, so each test records and replays the same requests in any order."""
    from mp_api.client import MPRester
    from mp_api.client.contribs import client as contribs
    from mp_api.client.core.client import BaseRester

    from materials_project_mcp.app import cache

    # The client also keeps an API description in the temporary folder.
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    cache.clear()
    for owner in (MPRester, BaseRester, contribs):
        for cached in list(vars(owner).values()):
            cached = getattr(cached, "__func__", cached)
            if hasattr(cached, "cache_clear"):
                cached.cache_clear()

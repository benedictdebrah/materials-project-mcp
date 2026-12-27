import sys
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from mp_api.client.core import MPRestError

from materials_project_mcp import doctor, server


@pytest.fixture
def mpr(monkeypatch):
    fake = MagicMock()
    fake.__enter__.return_value = fake
    fake.materials.summary.search.return_value = [SimpleNamespace(formula_pretty="Si")]
    fake.db_version = "2026.01.01"
    monkeypatch.setattr(doctor, "connect", lambda: fake)
    monkeypatch.setenv("MP_API_KEY", "x" * 32)
    return fake


def test_all_well(mpr, capsys):
    assert doctor.run() == 0
    assert "database 2026.01.01" in capsys.readouterr().out


def test_missing_key(monkeypatch, capsys):
    monkeypatch.setenv("MP_API_KEY", "")
    assert doctor.run() == 1
    assert "No Materials Project API key" in capsys.readouterr().out


def test_rejected_and_short_key_is_never_printed(mpr, monkeypatch, capsys):
    monkeypatch.setenv("MP_API_KEY", "secret")
    mpr.materials.summary.search.side_effect = MPRestError("error status code 403")
    assert doctor.run() == 1
    out = capsys.readouterr().out
    assert "6 characters" in out
    assert "rejected the API key" in out
    assert "secret" not in out


def test_doctor_is_a_command(monkeypatch):
    monkeypatch.setattr(doctor, "run", lambda: 3)
    monkeypatch.setattr(sys, "argv", ["materials-project-mcp", "doctor"])
    with pytest.raises(SystemExit) as stopped:
        server.main()
    assert stopped.value.code == 3

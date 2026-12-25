"""Tests for the optional Aladin Lite coverage view."""

from __future__ import annotations

from pathlib import Path

import pytest

from lc_discovery import coverage_view
from lc_discovery.coverage import ALL_SKY_MOC

pytest.importorskip("mocpy")


def test_empty_spatial_is_an_error():
    """The helper does not invent a footprint."""
    with pytest.raises(ValueError, match="does not invent"):
        coverage_view.coverage_page_html("  ", title="x")


def test_unknown_mission_is_an_error():
    """An unknown mission id is refused before any file is written."""
    with pytest.raises(ValueError, match="Unknown mission"):
        coverage_view.write_mission_coverage_page("not_a_mission", Path("unused.html"))


def test_all_sky_moc_gives_an_aladin_page():
    """A valid MOC is embedded in an Aladin Lite page with the Aitoff projection."""
    text = coverage_view.coverage_page_html(ALL_SKY_MOC, title="All sky")
    assert coverage_view.ALADIN_LITE_URL in text
    assert "A.MOCFromJSON" in text
    assert 'projection: "AIT"' in text


def test_title_is_escaped():
    """A hostile title cannot inject markup or close the script element."""
    text = coverage_view.coverage_page_html(ALL_SKY_MOC, title="</script><b>x</b>")
    assert "</script><b>" not in text
    assert "&lt;/script&gt;" in text


def test_registered_mission_writes_a_page(tmp_path):
    """A registered mission with a declared MOC is written by id."""
    path = tmp_path / "kepler_k2.html"
    written = coverage_view.write_mission_coverage_page("kepler_k2", path)
    assert written == path
    assert "kepler_k2" in path.read_text(encoding="utf-8")


def test_forced_photometry_service_writes_a_page(tmp_path):
    """A forced photometry service is drawn by its service id."""
    path = coverage_view.write_mission_coverage_page("atlas", tmp_path / "atlas.html")
    assert "ATLAS forced photometry (atlas)" in path.read_text(encoding="utf-8")


def test_missing_mocpy_gives_an_install_hint(monkeypatch):
    """Without mocpy the error names the extra to install."""
    import builtins

    real_import = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name == "mocpy":
            raise ImportError("no mocpy")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", refuse)
    with pytest.raises(ImportError, match=r"lc_discovery\[coverage\]"):
        coverage_view.coverage_page_html(ALL_SKY_MOC, title="x")

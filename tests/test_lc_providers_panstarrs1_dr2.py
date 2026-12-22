"""Tests for the Pan-STARRS1 DR2 MAST TAP lightcurve provider."""

from __future__ import annotations

import io
import re

import numpy as np
import pytest
from astropy.table import Table

from issued import load_issued

from lc_discovery.lc_key import decode_lc_key
from lc_discovery.providers.panstarrs1_dr2 import config
from lc_discovery.providers.panstarrs1_dr2.fetch_metadata import votable_from_detections
from lc_discovery.providers.panstarrs1_dr2.mean_object_catalog import map_mean_object_table_to_catalog
from lc_discovery.providers.panstarrs1_dr2.provider import Panstarrs1Dr2Provider
from lc_discovery.providers.panstarrs1_dr2.ps1_names import format_ps1_object_name, parse_ps1_obj_id


def _detections(columns: dict) -> Table:
    """A TAP detection table: the given columns plus the ones they leave out.

    An aperture or Kron flux (and error) left out is empty, so only the PSF flux counts;
    a left-out ``psfQfPerfect`` is 1.0 (passes the PSF cut).
    """
    n = len(columns["obsTime"])
    full = dict(columns)
    full.setdefault("psfQfPerfect", [1.0] * n)
    for name in ("apFlux", "apFluxErr", "kronFlux", "kronFluxErr"):
        full.setdefault(name, [float("nan")] * n)
    return Table(full)


@pytest.fixture
def provider():
    """Returns a Pan-STARRS1 DR2 provider instance."""
    return Panstarrs1Dr2Provider()


def test_format_ps1_object_name():
    """Display label is PS1 prefix plus normalised objID."""
    assert format_ps1_object_name(123456) == "PS1 123456"
    assert format_ps1_object_name("165243463579570976") == "PS1 165243463579570976"


def test_parse_ps1_obj_id_digits():
    """Long digit strings and prefixed ids parse as objID values."""
    assert parse_ps1_obj_id("123456789012345678") == 123456789012345678
    assert parse_ps1_obj_id("PS1 123456789012345678") == 123456789012345678
    assert parse_ps1_obj_id("Pan-STARRS1 123456789012345678") == 123456789012345678
    assert parse_ps1_obj_id("PS J001") is None
    assert parse_ps1_obj_id("999") is None


def test_provider_max_cone_radius_below_mast_limit(provider):
    """Cone radius cap stays inside the MAST PS1 TAP 0.25 deg service limit."""
    assert provider.max_discovery_search_radius_deg() < 0.25
    assert provider.max_discovery_search_radius_deg() == config.MAX_DISCOVERY_SEARCH_RADIUS_DEG


def test_adql_cone_includes_geometry_and_random_id():
    """Cone ADQL uses MAST geometry and randomId ordering."""
    adql = config.adql_mean_objects_cone(ra_deg=10.0, dec_deg=20.0, radius_arcsec=30.0, row_limit=50)
    assert "TOP 50" in adql
    assert "MeanObjectView" in adql
    assert "randomId" in adql
    assert "nDetections > 1" in adql
    assert "objname" not in adql


def test_map_mean_object_expands_bands_with_detections():
    """One mean-object row with g and r detections yields two catalogue rows."""
    tap = Table(
        {
            "objID": [999],
            "raMean": [10.0],
            "decMean": [20.0],
            "ng": [5],
            "nr": [2],
            "ni": [0],
            "nz": [0],
            "ny": [0],
            "gMeanPSFMag": [18.1],
            "rMeanPSFMag": [17.9],
        }
    )
    catalog = map_mean_object_table_to_catalog(
        tap,
        provider_id=config.PROVIDER_ID,
        centre_ra_deg=10.0,
        centre_dec_deg=20.0,
    )
    assert len(catalog) == 2
    assert set(catalog["filter_name"]) == {"g", "r"}
    assert catalog["object_name"][0] == "PS1 999"
    assert catalog["provider_note"][0] == config.DISCOVERY_CATALOG_PROVIDER_NOTE


def test_map_mean_object_sorts_by_separation():
    """Catalogue rows are ordered by ascending distance from the cone centre."""
    tap = Table(
        {
            "objID": [1, 2],
            "raMean": [10.0, 10.0 + 0.01],
            "decMean": [20.0, 20.0],
            "ng": [1, 1],
            "nr": [0, 0],
            "ni": [0, 0],
            "nz": [0, 0],
            "ny": [0, 0],
        }
    )
    catalog = map_mean_object_table_to_catalog(
        tap,
        provider_id=config.PROVIDER_ID,
        centre_ra_deg=10.0,
        centre_dec_deg=20.0,
    )
    assert len(catalog) == 2
    assert catalog["object_name"][0] == "PS1 1"
    assert catalog["object_name"][1] == "PS1 2"
    assert catalog["distance_arcsec"][0] < catalog["distance_arcsec"][1]


def test_adql_detection_joins_mean_object_for_epoch():
    """Lightcurve ADQL joins MeanObjectView for per-object epochMean."""
    adql = config.adql_detection_lightcurve(obj_id=999, filter_name="g")
    assert "m.epochMean" in adql
    assert "MeanObjectView" in adql
    assert "m.objID" in adql or "d.objID = m.objID" in adql


def test_votable_from_detections_keeps_missing_flux_error():
    """A missing flux error stays; a missing time or flux removes the row."""
    from astropy.time import Time

    epoch_mean_mjd = 58000.0
    expected_coosys = round(Time(epoch_mean_mjd, format="mjd").decimalyear, 1)
    det = _detections(
        {
            "obsTime": [58000.1, 58001.2, float("nan")],
            "psfFlux": [1e-3, 1.1e-3, 1e-3],
            "psfFluxErr": [1e-4, float("nan"), 1e-4],
            "psfQfPerfect": [0.95, 0.99, 0.95],
            "epochMean": [epoch_mean_mjd, epoch_mean_mjd, epoch_mean_mjd],
        }
    )
    payload = votable_from_detections(
        det,
        obj_id=999,
        filter_name="r",
        ra_deg=10.0,
        dec_deg=20.0,
    )
    volc = load_issued(payload)
    assert len(volc) == 2
    assert "psf_flux" in volc.colnames
    assert volc.table.meta["name"] == "PS1 999 r"
    assert volc.table.meta["facility_name"] == config.FACILITY_NAME
    assert volc.coosys.epoch == pytest.approx(expected_coosys)
    assert "psf_flux" in volc.photdms and "psf_flux_error" not in volc.photdms  # values only


def test_resolve_target_name_long_obj_id(provider):
    """Long numeric targets resolve to objID archive lookup."""
    match = provider.resolve_target_name("608067000000000000")
    assert match is not None
    assert match.archive_id == "608067000000000000"
    assert match.match_kind == "ps1_obj_id"


def test_resolve_target_name_rejects_ps_iau_name(provider):
    """PS IAU strings are not resolved (objname TAP lookup disabled)."""
    assert provider.resolve_target_name("PS J123.4+56.7") is None


def test_search_catalog_by_obj_id_object_name(monkeypatch, provider):
    """Direct object_name entry with long objID queries by objID only."""
    mean = Table(
        {
            "objID": [608067000000000000],
            "raMean": [10.0],
            "decMean": [20.0],
            "ng": [1],
            "nr": [0],
            "ni": [0],
            "nz": [0],
            "ny": [0],
        }
    )
    captured = {}

    def _fake_tap(_url, adql, **_kwargs):
        captured["adql"] = adql
        return mean

    monkeypatch.setattr(
        "lc_discovery.providers.panstarrs1_dr2.provider.run_tap_sync_query",
        _fake_tap,
    )
    catalog = provider.search_catalog(object_name="608067000000000000")
    assert "objID = 608067000000000000" in captured["adql"]
    assert "objname" not in captured["adql"]
    assert catalog["object_name"][0] == "PS1 608067000000000000"


def test_search_catalog_cone_sorted_by_separation(monkeypatch, provider):
    """Cone discovery returns rows sorted by distance_arcsec."""
    mean = Table(
        {
            "objID": [200, 100],
            "raMean": [10.0 + 0.02, 10.0],
            "decMean": [20.0, 20.0],
            "ng": [1, 1],
            "nr": [0, 0],
            "ni": [0, 0],
            "nz": [0, 0],
            "ny": [0, 0],
        }
    )

    monkeypatch.setattr(
        "lc_discovery.providers.panstarrs1_dr2.provider.run_tap_sync_query",
        lambda *_args, **_kwargs: mean,
    )

    catalog = provider.search_catalog(ra_deg=10.0, dec_deg=20.0, radius_arcsec=15.0)
    assert list(catalog["object_name"]) == ["PS1 100", "PS1 200"]
    assert catalog["distance_arcsec"][0] <= catalog["distance_arcsec"][1]


def test_search_catalog_cone_mocked(monkeypatch, provider):
    """Cone search maps mocked MeanObjectView rows."""
    mean = Table(
        {
            "objID": [100],
            "raMean": [10.0],
            "decMean": [20.0],
            "ng": [3],
            "nr": [0],
            "ni": [0],
            "nz": [0],
            "ny": [0],
            "gMeanPSFMag": [19.0],
        }
    )

    monkeypatch.setattr(
        "lc_discovery.providers.panstarrs1_dr2.provider.run_tap_sync_query",
        lambda *_args, **_kwargs: mean,
    )

    catalog = provider.search_catalog(ra_deg=10.0, dec_deg=20.0, radius_arcsec=15.0)
    assert len(catalog) == 1
    payload = decode_lc_key(catalog["lc_key"][0])["payload"]
    assert payload["obj_id"] == "100"
    assert payload["filter"] == "g"


def test_fetch_lightcurve_mocked(monkeypatch, provider):
    """Fetch runs detection TAP and builds VOLightCurve."""
    det = _detections(
        {
            "obsTime": [58000.5],
            "psfFlux": [2e-3],
            "psfFluxErr": [2e-4],
            "psfQfPerfect": [1.0],
            "epochMean": [57123.45],
        }
    )
    key = map_mean_object_table_to_catalog(
        Table(
            {
                "objID": [100],
                "raMean": [10.0],
                "decMean": [20.0],
                "ng": [1],
                "nr": [0],
                "ni": [0],
                "nz": [0],
                "ny": [0],
            }
        ),
        provider_id=config.PROVIDER_ID,
    )["lc_key"][0]

    monkeypatch.setattr(
        "lc_discovery.providers.panstarrs1_dr2.provider.fetch_detection_table",
        lambda **_kwargs: det,
    )

    payload = provider.fetch_lightcurve(key)
    volc = load_issued(payload)
    assert len(volc) == 1
    assert volc.table.meta["name"] == "PS1 100 g"
    assert float(volc.photdms["psf_flux"].photcal.zp_flux.value) == pytest.approx(3631.0)


def test_detection_description_uses_psf_and_obj_id_only():
    """objID label matches format_ps1_object_name; PSF type comes from config."""
    text = config.detection_lightcurve_description(obj_id=165243463579570976, filter_name="z")
    assert "PSF, aperture and Kron photometry" in text
    assert "PS1 165243463579570976" in text
    assert "objID 165243463579570976" in text
    assert "filter=z" in text
    assert "(objID=" not in text


def test_issued_title_is_object_label_and_filter():
    """The table name is the object label and the filter."""
    det = _detections(
        {
            "obsTime": [58000.5],
            "psfFlux": [2e-3],
            "psfFluxErr": [2e-4],
            "psfQfPerfect": [1.0],
            "epochMean": [57123.45],
        }
    )
    payload = votable_from_detections(
        det,
        obj_id=165243463579570976,
        filter_name="i",
        ra_deg=10.0,
        dec_deg=20.0,
    )
    volc = load_issued(payload)
    assert volc.table.meta["name"] == "PS1 165243463579570976 i"
    assert "objID 165243463579570976" in volc.table.meta["description"]


def test_issued_through_the_core_declares_the_whole_calibration_in_vounits():
    """The core writes TIMESYS, one photcal group per flux with wavelength in metres, VOTable 1.4."""
    detections = _detections(
        {
            "obsTime": [55436.5, 55436.6],
            "psfFlux": [3.5e-4, 3.6e-4],
            "psfFluxErr": [3e-6, 3e-6],
            "epochMean": [56000.0, 56000.0],
        }
    )
    payload = votable_from_detections(
        detections, obj_id=165213463504091232, filter_name="i", ra_deg=346.35, dec_deg=47.67
    )
    xml = payload.decode("utf-8")
    assert 'version="1.4"' in xml
    assert xml.count("<GROUP ") == 6  # psf_flux, ap_flux, kron_flux: a photcal and a measure group each
    assert 'value="PAN-STARRS/PS1.i"' in xml
    # PhotDM name (short label) next to the identifier: "i", not "PAN-STARRS/PS1.i".
    assert re.search(r'<PARAM [^>]*name="filterName"[^>]*value="i"', xml)
    assert "Angstrom" not in xml
    assert 'name="effectiveWavelength"' in xml
    assert 'timeorigin="2400000.5"' in xml


def test_adql_returns_a_detection_when_any_flux_passes_its_cut():
    """PSF, aperture and Kron fluxes are selected; psfQfPerfect cuts the PSF flux only."""
    adql = config.adql_detection_lightcurve(obj_id=999, filter_name="g")
    for column in ("d.apFlux", "d.apFluxErr", "d.kronFlux", "d.kronFluxErr"):
        assert column in adql
    assert (
        "AND ((d.psfFlux <> -999.0 AND d.psfQfPerfect >= 0.9) "
        "OR d.apFlux <> -999.0 OR d.kronFlux <> -999.0)"
    ) in adql


def _cells(payload: bytes) -> list[dict]:
    """Rows of an issued VOTable as dicts; an empty cell is ``None``."""
    from astropy.io.votable import parse

    table = parse(io.BytesIO(payload)).get_first_table().to_table()
    rows = []
    for row in table:
        rows.append(
            {
                name: (None if np.ma.is_masked(row[name]) else float(row[name]))
                for name in table.colnames
            }
        )
    return rows


def test_each_flux_has_its_own_cut_and_a_row_needs_only_one():
    """An epoch without a usable PSF flux is kept for its aperture or Kron flux.

    Only -999 (the PS1 default) is missing; a negative flux is a measurement and stays.
    """
    nan = float("nan")
    det = _detections(
        {
            "obsTime": [58000.1, 58000.2, 58000.3, 58000.4, 58000.5],
            # row 1: PSF fails psfQfPerfect; row 2: PSF -999; row 3: all -999;
            # row 4: negative PSF and aperture fluxes
            "psfFlux": [1e-3, 1.1e-3, -999.0, -999.0, -2e-5],
            "psfFluxErr": [1e-4, 1e-4, -999.0, -999.0, 3e-5],
            "psfQfPerfect": [0.95, 0.5, 0.0, 0.0, 0.95],
            "apFlux": [1.2e-3, 1.0e-3, -999.0, -999.0, -1e-5],
            "apFluxErr": [2e-4, -999.0, -999.0, -999.0, 2e-5],
            "kronFlux": [1.3e-3, nan, 1.05e-3, -999.0, -999.0],
            "kronFluxErr": [3e-4, nan, 1.5e-4, -999.0, -999.0],
            "epochMean": [58000.0] * 5,
        }
    )
    rows = _cells(
        votable_from_detections(det, obj_id=999, filter_name="g", ra_deg=10.0, dec_deg=20.0)
    )
    assert [row["obs_time"] for row in rows] == [58000.1, 58000.2, 58000.3, 58000.5]
    assert (rows[0]["psf_flux"], rows[0]["ap_flux"], rows[0]["kron_flux"]) == (1e-3, 1.2e-3, 1.3e-3)
    # The PSF flux failed psfQfPerfect: flux and error are empty; the aperture flux is kept
    # with its -999 error left empty.
    assert (rows[1]["psf_flux"], rows[1]["psf_flux_error"]) == (None, None)
    assert (rows[1]["ap_flux"], rows[1]["ap_flux_error"]) == (1.0e-3, None)
    assert rows[1]["kron_flux"] is None
    assert (rows[2]["psf_flux"], rows[2]["ap_flux"]) == (None, None)
    assert (rows[2]["kron_flux"], rows[2]["kron_flux_error"]) == (1.05e-3, 1.5e-4)
    # Negative fluxes are measurements: kept with their errors; the -999 Kron flux is empty.
    assert (rows[3]["psf_flux"], rows[3]["psf_flux_error"]) == (-2e-5, 3e-5)
    assert (rows[3]["ap_flux"], rows[3]["ap_flux_error"]) == (-1e-5, 2e-5)
    assert (rows[3]["kron_flux"], rows[3]["kron_flux_error"]) == (None, None)


def test_each_flux_has_its_own_calibration_group():
    """Three photcal groups, one per flux, same AB calibration; each flux has its measure group."""
    det = _detections(
        {
            "obsTime": [58000.1],
            "psfFlux": [1e-3],
            "psfFluxErr": [1e-4],
            "apFlux": [1.1e-3],
            "apFluxErr": [1e-4],
            "kronFlux": [1.2e-3],
            "kronFluxErr": [1e-4],
            "epochMean": [58000.0],
        }
    )
    from volightcurve import VOLightCurve

    payload = votable_from_detections(det, obj_id=999, filter_name="g", ra_deg=10.0, dec_deg=20.0)
    curve = VOLightCurve(io.BytesIO(payload), strict=True)
    assert set(curve.calibrations) == {"psf_flux", "ap_flux", "kron_flux"}
    assert sorted(m.values()[0] for m in curve.measurements) == ["ap_flux", "kron_flux", "psf_flux"]
    groups = []
    for flux in ("psf_flux", "ap_flux", "kron_flux"):
        [photdm] = curve.calibrations[flux]
        assert curve.error_link(flux).column == f"{flux}_error"
        assert float(photdm.photcal.zp_flux.value) == pytest.approx(3631.0)
        groups.append(photdm.photcal)
    assert len({id(group) for group in groups}) == 3

"""Every plugin: the calibration of its issued light curves can be used (offline).

``calibration_problems()`` must find nothing (docs/adding_a_lightcurve_provider.md, 5.1).
Among other things it checks that a photcal group holds at most one flux and one
magnitude, each with at most one error, so the error of a column can be found.

The light curves are built by the plugin's present code, not read from recorded
products. A registered plugin without a case here fails ``test_every_plugin_has_a_case``.

To add a plugin: write ``_<mission_id>(request)``, which returns every kind of light curve
the plugin issues as ``{name: VOTable bytes}``, and add it to ``CASES``.
"""

from __future__ import annotations

import io
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import test_asas3_votable
import test_asassn_v3_lightcurve
import test_fram_votable
import test_hipparcos_votable
import test_lc_providers_bgds_dr2
import test_lc_providers_gaia_dr2_gavo
import test_lc_providers_aavso_aid
import test_lc_providers_gaia_dr4_esac
import test_lc_providers_kepler_k2
import test_lc_providers_ogle_ocvs
import test_lc_providers_panstarrs1_dr2
import test_lc_providers_tess
import test_mmt9_votable
import test_ngts
import test_superwasp_lightcurve
import test_superwasp_votable
from astropy.io.votable import parse
from astropy.table import Table
from test_asas3_lightcurve import asas_archive  # noqa: F401  (fixture)
from test_asassn_v3_lightcurve import v3  # noqa: F401  (fixture)
from test_fram_search import archive as fram_archive  # noqa: F401  (fixture)
from test_lc_providers_aavso_aid import offline  # noqa: F401  (fixture)
from test_mmt9_search import mmt_archive  # noqa: F401  (fixture)
from test_ngts import ngts_archive  # noqa: F401  (fixture)
from test_superwasp_lightcurve import archive  # noqa: F401  (fixture)

from lc_discovery.registry import PROVIDERS

DATA = Path(__file__).parent / "data"


def _aavso_aid(request) -> dict[str, bytes]:
    request.getfixturevalue("offline")
    return {band: test_lc_providers_aavso_aid._fetch_band(band) for band in ("V", "Vis.")}


def _asas3(request) -> dict[str, bytes]:
    request.getfixturevalue("asas_archive")
    return {"V": test_asas3_votable.fetch()}


def _asassn(request) -> dict[str, bytes]:
    request.getfixturevalue("v3")
    fetch = test_asassn_v3_lightcurve.fetch
    return {"transient": fetch(), "star": fetch(star_id="77"), "original images only": fetch(band="V")}


def _fram(request) -> dict[str, bytes]:
    state = request.getfixturevalue("fram_archive")
    return {band: test_fram_votable.issue(state, band) for band in ("B", "V", "R", "I", "z", "N", "U")}


def _gaia_dr3_aip(_request) -> dict[str, bytes]:
    from lc_discovery.providers.gaia_dr3_aip.epoch_photometry import cache_dict_from_tap_table
    from lc_discovery.providers.gaia_dr3_aip.fetch_metadata import votable_from_cached_epoch

    epoch = cache_dict_from_tap_table(Table.read(DATA / "gaia_aip.vot", format="votable"))[10655814178816]
    return {band: votable_from_cached_epoch(epoch, band_code=band) for band in ("G", "BP", "RP")}


def _gaia_dr3_ari(_request) -> dict[str, bytes]:
    from lc_discovery.providers.gaia_dr3_ari.fetch_metadata import enrich_votable

    raw = (DATA / "gaia_ari.vot").read_bytes()
    return {f"table {index}": enrich_votable(raw, table_id=index) for index in range(3)}


def _gaia_dr3_veb(_request) -> dict[str, bytes]:
    from lc_discovery.providers.gaia_dr3_veb.fetch_metadata import enrich_votable

    return {"recorded": enrich_votable((DATA / "gaia_dr3_veb_g_raw.xml").read_bytes())}


def _gaia_dr4_esac(request) -> dict[str, bytes]:
    return test_lc_providers_gaia_dr4_esac._issued_variants(request.getfixturevalue("monkeypatch"))


def _hipparcos(request) -> dict[str, bytes]:
    return {"Hp": test_hipparcos_votable.issue(request.getfixturevalue("monkeypatch"))}


def _registry_columns(specs, background, physical: str) -> tuple[dict, dict]:
    """Columns and units of a MAST product with every column the plugin registers.

    Args:
        specs: Flux column specs of one pipeline author.
        background: Background column spec, or ``None``.
        physical (str): Calibration name of fluxes in electron/s.

    Returns:
        tuple: ``(column name to values, column name to unit)``, without the time.
    """
    data, units = {}, {}
    for spec in specs:
        for name, values in ((spec.flux_col, [100.0, 101.0]), (spec.flux_err_col, [1.0, 1.0])):
            if name:
                data[name.lower()] = np.array(values)
                if spec.calibration == physical:
                    units[name.lower()] = "electron / s"
    if background is not None:
        for name in (background.bkg_col, background.bkg_err_col):
            if name:
                data[name.lower()] = np.array([5.0, 5.1])
                if background.unit_type == physical:
                    units[name.lower()] = "electron / s"
    return data, units


# A pipeline the plugins do not know: the flux role comes from FLUX_ORIGIN.
_UNKNOWN = {"flux": np.array([10.0, 11.0]), "flux_err": np.array([0.2, 0.2]), "psf_flux": np.array([10.0, 11.0])}
_UNKNOWN_UNITS = dict.fromkeys(_UNKNOWN, "electron / s")


def _tess(_request) -> dict[str, bytes]:
    from lc_discovery.providers.tess import columns
    from lc_discovery.providers.tess.fetch_metadata import votable_from_lightcurve

    def issue(author, sector, data, units, meta):
        data = {"time": np.array([1400.0, 1400.1]), **data}
        curve = test_lc_providers_tess._FakeLC(
            list(data), data, meta=meta, author=author, sector=sector, units=units
        )
        return votable_from_lightcurve(curve, tic=1, sector=sector, author=author, exptime=120.0)

    issued = {"unknown author": issue("NEWPIPE", 16, _UNKNOWN, _UNKNOWN_UNITS, {"FLUX_ORIGIN": "psf_flux"})}
    for author in columns.FLUX_COLUMN_REGISTRY:
        for sector in (10, 97):  # the columns of one author can depend on the sector
            specs = columns.list_photometry_specs(author, sector)
            data, units = _registry_columns(
                specs, columns.get_background_spec(author), columns.CALIBRATION_PHYSICAL
            )
            issued[f"{author} {sector}"] = issue(author, sector, data, units, {"TESSMAG": 12.5, "GAIAMAG": 12.6})
    return issued


def _kepler_k2(_request) -> dict[str, bytes]:
    from lc_discovery.providers.kepler_k2 import columns

    def issue(author, mission, data, units, meta):
        data = {"time": np.array([100.0, 100.1]), **data}
        curve = test_lc_providers_kepler_k2._FakeLC(
            list(data), data, meta={"KEPMAG": 12.0, **meta}, units=units
        )
        return test_lc_providers_kepler_k2._issue(curve, mission=mission, author=author)[0]

    issued = {"unknown author": issue("NEWPIPE", "K2", _UNKNOWN, _UNKNOWN_UNITS, {"FLUX_ORIGIN": "psf_flux"})}
    for author, specs in columns.FLUX_COLUMN_REGISTRY.items():
        data, units = _registry_columns(
            specs, columns.get_background_spec(author), columns.CALIBRATION_PHYSICAL
        )
        issued[author] = issue(author, "Kepler" if author == "Kepler" else "K2", data, units, {})
    return issued


def _ogle_ocvs(_request) -> dict[str, bytes]:
    from lc_discovery.providers.ogle_ocvs.fetch_metadata import enrich_votable

    raw = test_lc_providers_ogle_ocvs._ogle_votable
    return {name: enrich_votable(raw(filter_id=name)) for name in ("Generic/Bessell.V", "Generic/Bessell.I")}


def _bgds_dr2(_request) -> dict[str, bytes]:
    return {"i": test_lc_providers_bgds_dr2.enriched()}


def _gaia_dr2_gavo(_request) -> dict[str, bytes]:
    return {"G": test_lc_providers_gaia_dr2_gavo.enriched()}


def _personal_ts(_request) -> dict[str, bytes]:
    from lc_discovery.providers.personal_ts.fetch_metadata import enrich_votable

    return {"V": enrich_votable((DATA / "personal_ts_V_raw.xml").read_bytes())}


def _upjs_ts(_request) -> dict[str, bytes]:
    from lc_discovery.providers.upjs_ts.fetch_metadata import enrich_votable

    return {"V": enrich_votable((DATA / "upjs_ts_V_raw.xml").read_bytes())}


def _panstarrs1_dr2(_request) -> dict[str, bytes]:
    from lc_discovery.providers.panstarrs1_dr2.fetch_metadata import votable_from_detections

    detections = {
        "obsTime": [58000.1, 58001.2],
        "psfFlux": [1e-3, 1.1e-3],
        "psfFluxErr": [1e-4, 1e-4],
        "epochMean": [58000.0, 58000.0],
    }
    more = {name: detections["psfFlux" if "Err" not in name else "psfFluxErr"]
            for name in ("apFlux", "apFluxErr", "kronFlux", "kronFluxErr")}
    return {
        name: votable_from_detections(
            test_lc_providers_panstarrs1_dr2._detections(columns),
            obj_id=999, filter_name="r", ra_deg=10.0, dec_deg=20.0,
        )
        for name, columns in (("PSF only", detections), ("PSF, aperture, Kron", {**detections, **more}))
    }


def _mmt9(request) -> dict[str, bytes]:
    state = request.getfixturevalue("mmt_archive")
    return {str(catalogued): test_mmt9_votable.issue(state, catalogued) for catalogued in (True, False)}


def _ngts_dr2(request) -> dict[str, bytes]:
    request.getfixturevalue("ngts_archive")
    return {"NGTS": test_ngts.fetch()}


def _superwasp_dr1(request) -> dict[str, bytes]:
    request.getfixturevalue("archive")
    return {series: test_superwasp_votable.fetch(series) for series in ("filtered", "unfiltered")}


def _ztf_dr24(_request) -> dict[str, bytes]:
    from lc_discovery.providers.ztf.fetch_metadata import votable_from_epochs

    frame = pd.DataFrame({
        "oid": [1, 1], "hjd": [2458000.1, 2458001.2], "mag": [14.1, 14.2], "magerr": [0.05, 0.05],
        "catflags": [0, 0], "chi": [1.1, 1.2], "sharp": [0.01, 0.02], "field": [596, 596],
        "ccdid": [1, 1], "qid": [2, 2], "limitmag": [20.5, 20.4], "exptime": [30.0, 30.0],
        "airmass": [1.2, 1.3],
    })
    frame.attrs["irsa_fields"] = {
        "hjd": {"datatype": "double", "ucd": "time.epoch", "unit": "d"},
        "mag": {"datatype": "float", "ucd": "phot.mag;em.opt", "unit": "mag"},
        "magerr": {"datatype": "float", "ucd": "stat.error;phot.mag;em.opt", "unit": "mag"},
        "limitmag": {"datatype": "float", "ucd": "phot.mag;em.opt;stat.max", "unit": "mag"},
        **{name: {"datatype": "float", "ucd": "stat.parameter"} for name in ("chi", "sharp", "airmass")},
        **{name: {"datatype": "long", "ucd": "meta.id"} for name in ("oid", "catflags", "field", "ccdid", "qid")},
        "exptime": {"datatype": "float", "ucd": "time.duration;obs.exposure", "unit": "s"},
    }
    return {code: votable_from_epochs(frame, filtercode=code, ra_deg=10.0, dec_deg=20.0)
            for code in ("zg", "zr", "zi")}


CASES = {
    "aavso_aid": _aavso_aid,
    "asas3": _asas3,
    "asassn": _asassn,
    "bgds_dr2": _bgds_dr2,
    "fram": _fram,
    "gaia_dr2_gavo": _gaia_dr2_gavo,
    "gaia_dr3_aip": _gaia_dr3_aip,
    "gaia_dr3_ari": _gaia_dr3_ari,
    "gaia_dr3_veb": _gaia_dr3_veb,
    "gaia_dr4_esac": _gaia_dr4_esac,
    "kepler_k2": _kepler_k2,
    "hipparcos": _hipparcos,
    "mmt9": _mmt9,
    "ngts_dr2": _ngts_dr2,
    "ogle_ocvs": _ogle_ocvs,
    "panstarrs1_dr2": _panstarrs1_dr2,
    "personal_ts": _personal_ts,
    "superwasp_dr1": _superwasp_dr1,
    "tess": _tess,
    "upjs_ts": _upjs_ts,
    "ztf_dr24": _ztf_dr24,
}

# Light curves without zero points on purpose: the source gives none, and none is invented.
# (plugin, start of the light curve's name) -> where it is documented.
WITHOUT_ZERO_POINTS = {
    ("aavso_aid", ""): "docs/providers/aavso_aid.md, 3.3",
    ("fram", "z"): "docs/providers/fram.md",
    ("fram", "N"): "docs/providers/fram.md",
    ("fram", "U"): "docs/providers/fram.md",
    ("ngts_dr2", ""): "docs/providers/ngts_dr2.md, 5",
    ("tess", "TASOC"): "docs/providers/tess.md, 3.1",
    ("tess", "GSFC-ELEANOR-LITE"): "docs/providers/tess.md, 3.1",
}
# The same for single columns of a light curve whose other columns do have zero points.
COLUMNS_WITHOUT_ZERO_POINTS = {
    ("mmt9", "mag"): "docs/providers/mmt9.md, 5",
    ("mmt9", "mag_err"): "docs/providers/mmt9.md, 5",
}
# Plugins whose issued columns do not all have a description, or a UCD. For OGLE and ZTF only the
# inputs of this file lack descriptions: the plugins pass on those of the archive.
WITHOUT_DESCRIPTIONS = {"gaia_dr3_aip", "kepler_k2", "ogle_ocvs", "panstarrs1_dr2", "tess", "ztf_dr24"}
WITHOUT_UCDS = {"aavso_aid", "gaia_dr4_esac", "kepler_k2", "tess"}
_NO_ZERO_POINTS = {
    "Zero-point flux (zp_flux) is missing, so magnitude and flux cannot be converted.",
    "Zero-point magnitude (zp_mag) is missing, so magnitude and flux cannot be converted.",
}

# A fresh process: Astropy keeps the units it has read, which can hide or cause a problem.
_READ = """
import json, sys
from volightcurve import VOLightCurve
found = {}
for path in sys.argv[1:]:
    curve = VOLightCurve(path, strict=True)
    values = curve.get_flux_colnames() + curve.get_mag_colnames()
    found[path] = {
        "problems": curve.calibration_problems(),
        "links": {name: [curve.error_link(name).column, curve.error_link(name).how] for name in values},
    }
print(json.dumps(found))
"""


def _unexpected(problems: dict[str, list[str]]) -> dict[str, list[str]]:
    """Problems of a light curve without zero points, apart from their absence.

    Every column must lack the zero-point flux. A missing reference magnitude takes the
    PhotDM default (0) in the proposed annotation, so it may not be reported.
    """
    required = next(text for text in _NO_ZERO_POINTS if "zp_flux" in text)
    assert problems and all(required in texts for texts in problems.values()), problems
    rest = {column: [text for text in texts if text not in _NO_ZERO_POINTS] for column, texts in problems.items()}
    return {column: texts for column, texts in rest.items() if texts}


def test_every_plugin_has_a_case():
    """A new plugin cannot be registered without its light curves being checked here."""
    assert set(CASES) == set(PROVIDERS)


@pytest.mark.parametrize("mission_id", sorted(CASES))
def test_issued_calibration_has_no_problems(mission_id, request, tmp_path):
    issued = CASES[mission_id](request)
    paths = {}
    for index, (name, payload) in enumerate(issued.items()):
        path = tmp_path / f"{index}.vot"
        path.write_bytes(payload)
        paths[str(path)] = name
    run = subprocess.run([sys.executable, "-c", _READ, *paths], capture_output=True, text=True, check=False)
    assert run.returncode == 0, run.stderr
    found = {paths[path]: result for path, result in json.loads(run.stdout.strip().splitlines()[-1]).items()}
    assert all(result["links"] for result in found.values()), "a light curve without a flux or magnitude"
    problems = {}
    for name, result in found.items():
        expected = any(mission_id == plugin and name.startswith(start) for plugin, start in WITHOUT_ZERO_POINTS)
        known = {
            column: texts
            for column, texts in result["problems"].items()
            if expected or (mission_id, column) in COLUMNS_WITHOUT_ZERO_POINTS
        }
        others = {column: texts for column, texts in result["problems"].items() if column not in known}
        problems[name] = others | (_unexpected(known) if known or expected else {})
    assert {name: texts for name, texts in problems.items() if texts} == {}
    ambiguous = {
        (name, column): link
        for name, result in found.items()
        for column, link in result["links"].items()
        if link[1] == "ambiguous"
    }
    assert ambiguous == {}


@pytest.mark.parametrize("mission_id", sorted(CASES))
def test_issued_xml_ids_are_unique_and_every_reference_has_its_target(mission_id, request):
    for name, payload in CASES[mission_id](request).items():
        elements = list(ET.fromstring(payload).iter())
        ids = Counter(element.get("ID") for element in elements if element.get("ID"))
        assert {key: count for key, count in ids.items() if count > 1} == {}, name
        assert {element.get("ref") for element in elements if element.get("ref")} <= set(ids), name


@pytest.mark.parametrize("mission_id", sorted(set(CASES) - (WITHOUT_DESCRIPTIONS & WITHOUT_UCDS)))
def test_every_issued_column_has_a_description_and_a_ucd(mission_id, request):
    for name, payload in CASES[mission_id](request).items():
        fields = parse(io.BytesIO(payload)).get_first_table().fields
        if mission_id not in WITHOUT_DESCRIPTIONS:
            assert [field.name for field in fields if not field.description] == [], name
        if mission_id not in WITHOUT_UCDS:
            assert [field.name for field in fields if not field.ucd] == [], name

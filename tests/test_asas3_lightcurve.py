"""Tests for the ASAS-3 light curve download (offline).

The file is a shortened copy of what the archive sent for 013725-4540.7 on 2026-12-16.
"""

from __future__ import annotations

import pytest
import requests

from lc_discovery.errors import ProviderResponseFormatError, ProviderUnavailableError
from lc_discovery.providers.asas3 import client
from lc_discovery.providers.asas3.lightcurve import fetch_star

STAR = "013725-4540.7"
TITLES_3 = (
    "#     HJD      MAG_3  MAG_0  MAG_1  MAG_2  MAG_4    "
    "MER_3 MER_0 MER_1 MER_2 MER_4 GRADE FRAME\n"
)
TITLES_1 = (
    "#     HJD      MAG_1  MAG_0  MAG_2  MAG_3  MAG_4    "
    "MER_1 MER_0 MER_2 MER_3 MER_4 GRADE FRAME\n"
)
INTRO = (
    "# The All Sky Automated Survey Data\n# In each 'dataset' (starting with #dataset=0,1,2,...):\n"
    "# 'cra', 'cdec' are initial Catalog coordinates\n# -  HJD-2450000\n"
    "# ######### LIGHT CURVE BEGINS NEXT LINE ###########\n"
)
ROW_A = "   2521.77412  9.266  9.252  9.234  9.253  9.274    0.035 0.042 0.039 0.033 0.035  A 18454\n"
ROW_B = "   1868.58857  9.248  9.176  9.245  9.250  9.258    0.036 0.080 0.038 0.031 0.035  B 60\n"
ROW_C = "   5092.79675 29.999  9.216  9.231 99.999  9.250    0.034 0.045 0.042 0.033 0.037  C 327542\n"


def entry(dataset, desig, cra, cdec, titles, *rows):
    return (
        f"#dataset= {dataset}\n#desig= {desig}\n#cra=    {cra}  01:37:25.2\n"
        f"#cdec= {cdec} -45:40:41.7\n#class= 0\n#cmag_0=  9.251\n#ra=    1.623661  01:37:25.2\n"
        f"#dec= -45.678247 -45:40:41.7\n{titles}{''.join(rows)}"
    )


FILE = (
    INTRO
    + "#ndata= 1\n"
    + entry("1 ; 1 F0045-48_091", STAR, "1.623661", "-45.678247", TITLES_3, ROW_A)
    + "#ndata= 3\n"
    + entry("2 ; 1 F0130-48_092", STAR, "1.623620", "-45.677897", TITLES_3, ROW_B, ROW_C)
    + entry("2 ; 2 F0130-48_092", "013727-4541.0", "1.624211", "-45.683869", TITLES_1, ROW_A)
)


@pytest.fixture
def asas_archive(monkeypatch):
    """Answers the request with ``state['text']``; records the call."""
    state = {"text": FILE}

    def fake_request(method, url, data=None, timeout=None):
        state.update(method=method, url=url)
        if "error" in state:
            raise state["error"]
        response = requests.Response()
        response.status_code, response.url = 200, url
        response._content, response.encoding = state["text"].encode(), "utf-8"
        return response

    monkeypatch.setattr(client.requests, "request", fake_request)
    return state


def test_all_entries_are_in_one_table(asas_archive):
    table = fetch_star(STAR)
    # POST answers end incorrectly and cannot be read.
    assert asas_archive["method"] == "GET"
    assert asas_archive["url"].endswith("/cgi-asas/asas_cgi_get_data?013725-4540.7,asas3")
    assert list(table["designation"]) == [STAR, STAR, STAR, "013727-4541.0"]
    assert list(table["field"]) == ["F0045-48_091", *["F0130-48_092"] * 3]
    assert list(table["HJD"]) == [2521.77412, 1868.58857, 5092.79675, 2521.77412]
    assert list(table["FRAME"]) == [18454, 60, 327542, 18454]
    assert list(table["GRADE"]) == ["A", "B", "C", "A"]


def test_columns_are_read_by_the_titles_of_each_entry(asas_archive):
    table = fetch_star(STAR)
    assert list(table["aperture"]) == [3, 3, 3, 1]
    magnitudes = [[row[f"MAG_{i}"] for i in range(5)] for row in table]
    errors = [[row[f"MER_{i}"] for i in range(5)] for row in table]
    assert magnitudes[0] == [9.252, 9.234, 9.253, 9.266, 9.274]
    assert errors[0] == [0.042, 0.039, 0.033, 0.035, 0.035]
    # The same numbers under other titles.
    assert magnitudes[3] == [9.252, 9.266, 9.234, 9.253, 9.274]
    assert errors[3] == [0.042, 0.035, 0.039, 0.033, 0.035]


def test_missing_values_are_not_touched(asas_archive):
    row = fetch_star(STAR)[2]
    assert (row["MAG_3"], row["MAG_2"]) == (29.999, 99.999)


def test_extra_flag_column_is_kept(asas_archive):
    assert "FLAG" not in fetch_star(STAR).colnames
    flagged = FILE.replace("GRADE FRAME\n", "GRADE FRAME FLAG\n")
    for frame in ("A 18454", "B 60", "C 327542"):
        flagged = flagged.replace(f"{frame}\n", f"{frame} 0\n")
    asas_archive["text"] = flagged
    assert list(fetch_star(STAR)["FLAG"]) == [0, 0, 0, 0]


def test_position_is_from_the_largest_entry_of_the_star(asas_archive):
    meta = fetch_star(STAR).meta
    assert (meta["ra_deg"], meta["dec_deg"]) == pytest.approx((24.3543, -45.677897), abs=1e-9)


@pytest.mark.parametrize("text, reason", [
    (FILE.removesuffix(ROW_A), "3 rows, 4 declared"),
    (FILE.replace("#ndata= 1\n", ""), "4 rows, 3 declared"),
    (FILE.replace("A 18454", "A 18454 0"), "14 values for 13 columns"),
    (FILE.replace(TITLES_1 + ROW_A, TITLES_1.replace("FRAME", "FRAME FLAG") + ROW_A.replace("\n", " 0\n")),
     "only some entries"),
    (FILE.replace("  B 60", "  E 60"), "unknown grade 'E'"),
    (FILE.replace("9.176", "bright"), "could not convert"),
    (FILE.replace("MER_0 MER_1", "MER_1 MER_0"), "unknown columns"),
    (FILE.replace("MAG_2", "MAG_5"), "unknown columns"),
    (FILE.replace(TITLES_1, ""), "without column titles"),
    (FILE.replace("F0130-48_092", ""), "unknown dataset"),
    (FILE.replace("#cdec= -45.677897 -45:40:41.7\n", ""), "cdec"),
    (INTRO, "not in it"),
    (FILE.replace(STAR, "000000+0000.0"), "not in it"),
    ("<html>Maintenance</html>", "without column titles"),
])
def test_unknown_file_is_an_error(asas_archive, text, reason):
    asas_archive["text"] = text
    with pytest.raises(ProviderResponseFormatError, match=reason):
        fetch_star(STAR)


def test_broken_transfer_is_unavailable(asas_archive):
    asas_archive["error"] = requests.exceptions.ChunkedEncodingError("Response ended prematurely")
    with pytest.raises(ProviderUnavailableError, match="ended prematurely"):
        fetch_star(STAR)

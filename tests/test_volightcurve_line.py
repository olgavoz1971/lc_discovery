import pytest

from lc_discovery._volightcurve_line import check_volightcurve_version


def test_only_volightcurve_0_2_is_accepted():
    check_volightcurve_version("0.2.0")
    check_volightcurve_version("0.2.3")
    for found in ("0.1.1", "0.3.0", None):
        with pytest.raises(ImportError, match="needs volightcurve 0.2.x"):
            check_volightcurve_version(found)

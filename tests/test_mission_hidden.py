"""Tests for hidden missions: registered, but not listed and refused by search and fetch."""

from __future__ import annotations

import pytest

import lc_discovery
from lc_discovery import list_missions
from lc_discovery.base import MissionCapabilities, MissionLightcurveProvider
from lc_discovery.coverage import MissionCoverage
from lc_discovery.lc_key import encode_lc_key
from lc_discovery.registry import PROVIDERS, get_provider, get_visible_provider

HIDDEN_MISSIONS = ("gaia_dr3_ari", "gaia_dr3_aip")


class _Provider(MissionLightcurveProvider):
    """Minimal provider; tests set ``hidden`` and ``hidden_reason`` on subclasses."""

    mission_id = "dummy"
    display_name = "Dummy"
    export_profile = "test"
    capabilities = MissionCapabilities()
    description = "A dummy mission."
    data_group = "dummy"
    is_subset = False
    subset_description = ""
    group_rank = 1
    coverage = MissionCoverage(spatial=None, temporal=None, spectral=None, waveband=None)

    def search_catalog(self, **kwargs):
        raise NotImplementedError

    def fetch_lightcurve(self, lc_key, **kwargs):
        raise NotImplementedError


def _provider(**attributes):
    """Creates a dummy provider with the given class attributes.

    Args:
        **attributes: Class attributes to set.

    Returns:
        MissionLightcurveProvider: Provider instance.
    """
    return type("Dummy", (_Provider,), attributes)()


def test_gaia_dr3_ari_and_aip_are_hidden_with_a_reason():
    for mission_id in HIDDEN_MISSIONS:
        provider = PROVIDERS[mission_id]
        assert provider.hidden is True
        assert provider.hidden_reason.startswith("Hidden since 2026-12-10:")


def test_list_missions_leaves_hidden_missions_out():
    ids = {m.mission_id for m in list_missions()}
    assert not ids & set(HIDDEN_MISSIONS)
    assert "gaia_dr3_veb" in ids  # its group's full members are hidden, the subset is not


def test_list_missions_include_hidden_lists_them_with_the_reason():
    by_id = {m.mission_id: m for m in list_missions(include_hidden=True)}
    for mission_id in HIDDEN_MISSIONS:
        assert by_id[mission_id].hidden is True
        assert by_id[mission_id].hidden_reason == PROVIDERS[mission_id].hidden_reason
    assert all(not m.hidden and m.hidden_reason == "" for m in list_missions())
    assert len(by_id) == len(PROVIDERS)


@pytest.mark.parametrize("mission_id", HIDDEN_MISSIONS)
def test_public_calls_refuse_a_hidden_mission(mission_id):
    reason = PROVIDERS[mission_id].hidden_reason
    with pytest.raises(ValueError, match="is hidden") as info:
        lc_discovery.search(mission_id, ra_deg=346.34517, dec_deg=47.67631, radius_arcsec=5.0)
    assert reason in str(info.value)
    with pytest.raises(ValueError, match="is hidden"):
        lc_discovery.resolve_target(mission_id, "Gaia DR3 1936512041221649536")
    with pytest.raises(ValueError, match="is hidden"):
        lc_discovery.archive_id_from_identifiers(mission_id, ["Gaia DR3 1936512041221649536"])
    key = encode_lc_key(mission_id, {"source_id": 1936512041221649536, "band": "G"})
    with pytest.raises(ValueError, match="is hidden"):
        lc_discovery.fetch(key)


def test_get_provider_still_returns_a_hidden_mission():
    for mission_id in HIDDEN_MISSIONS:
        assert get_provider(mission_id) is PROVIDERS[mission_id]
        with pytest.raises(ValueError, match="is hidden"):
            get_visible_provider(mission_id)


def test_descriptor_hidden_needs_a_reason():
    with pytest.raises(ValueError, match="hidden_reason"):
        _provider(hidden=True, hidden_reason=" ").descriptor()


def test_descriptor_visible_must_not_give_a_reason():
    with pytest.raises(ValueError, match="must be empty"):
        _provider(hidden=False, hidden_reason="x").descriptor()


def test_descriptor_hidden_must_be_bool():
    with pytest.raises(ValueError, match="'hidden' must be a bool"):
        _provider(hidden=1, hidden_reason="x").descriptor()


def test_descriptor_carries_hidden_fields():
    item = _provider(hidden=True, hidden_reason="Server gone.").descriptor()
    assert (item.hidden, item.hidden_reason) == (True, "Server gone.")

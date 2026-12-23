"""Unit tests for temperature-dependent TE material presets."""

from __future__ import annotations

import pytest

from tewhr.materials import get_material_preset, list_material_presets


def test_presets_registered() -> None:
    keys = list_material_presets()
    assert set(keys) == {"bi2te3", "mg2si_hms", "half_heusler"}
    assert get_material_preset("Bi2Te3").key == "bi2te3"
    assert get_material_preset("Mg2Si/HMS").key == "mg2si_hms"
    assert get_material_preset("Half-Heusler").key == "half_heusler"


def test_unknown_preset_raises() -> None:
    with pytest.raises(KeyError):
        get_material_preset("unobtainium")


@pytest.mark.parametrize("key", ["bi2te3", "mg2si_hms", "half_heusler"])
def test_material_properties_positive_and_valid(key: str) -> None:
    mat = get_material_preset(key)
    for frac in (0.1, 0.5, 0.9):
        t = mat.T_min_K + frac * (mat.T_max_K - mat.T_min_K)
        assert mat.seebeck_pair(t) > 0.0
        assert mat.resistivity_p(t) > 0.0
        assert mat.resistivity_n(t) > 0.0
        assert mat.kappa_p(t) > 0.0
        assert mat.kappa_n(t) > 0.0

    p_mean = mat.effective_module_params(mat.T_max_K - 20.0, 300.0, integral_avg=False)
    p_int = mat.effective_module_params(mat.T_max_K - 20.0, 300.0, integral_avg=True)
    assert p_mean.S_m > 0.0 and p_mean.R_m > 0.0 and p_mean.K_m > 0.0
    assert 0.1 < p_mean.ZT < 2.0
    assert 0.1 < p_int.ZT < 2.0
    assert abs(p_mean.ZT - p_int.ZT) / p_mean.ZT < 0.25


def test_tmax_ordering() -> None:
    bt = get_material_preset("bi2te3")
    mg = get_material_preset("mg2si_hms")
    hh = get_material_preset("half_heusler")
    assert bt.T_max_K < mg.T_max_K < hh.T_max_K

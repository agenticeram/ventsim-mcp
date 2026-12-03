"""Analysis tools: shortest path, sensitivity, goal seek, radon. Use the synthetic model."""
import pytest

from ventsim_mcp import analysis, vsm


def test_shortest_path_connects_the_ends(model_path):
    m = vsm.parse(model_path)
    p = analysis.shortest_path(m, "1", "3")
    assert p["airways"][0] == "1" and p["airways"][-1] == "3"


def test_sensitivity_reports_each_target(model_path):
    m = vsm.parse(model_path)
    s = analysis.sensitivity(m, targets=["1", "2"], runs=5)
    assert set(s["airways"]) == {"1", "2"}
    assert s["airways"]["1"]["std_m3s"] >= 0


def test_goal_seek_rejects_unreachable_target(model_path):
    m = vsm.parse(model_path)
    with pytest.raises(ValueError):
        analysis.goal_seek(m, "1", "2", 1e6)


def test_radon_zero_without_sources(model_path):
    m = vsm.parse(model_path)
    r = analysis.radon_steady(m)
    assert r["max_bq_m3"] == 0.0


def test_radon_rises_with_surface_source(model_path):
    m = vsm.parse(model_path)
    r = analysis.radon_steady(m, surface_bq_s_m2={"1": 1.0})
    assert r["airways"]["1"]["bq_m3"] > 0


def test_progeny_ingrowth_limits():
    assert analysis.equilibrium_factor(0.0) == 0.0
    # Po-218 (3.1 min) is near equilibrium after 30 min; F rises with age towards 1
    a1, a2, a3 = analysis.progeny_ratios(30 * 60)
    assert 0.99 < a1 <= 1.0 and a3 < a2 < a1
    f10, f60 = analysis.equilibrium_factor(600), analysis.equilibrium_factor(3600)
    assert 0 < f10 < f60 < 1.0
    assert abs(analysis.equilibrium_factor(1e7) - 1.0) < 1e-6


def test_radon_dose_conversions():
    # 3700 Bq/m3 EEC is 1 WL; 170 h at 1 WL is 1 WLM; 1 WLM ~ 3.54 mJ h/m3 ~ 10.6 mSv (ICRP 137)
    d = analysis.radon_dose(3700.0, hours_per_year=170.0)
    assert abs(d["wl"] - 1.0) < 1e-9
    assert abs(d["wlm_year"] - 1.0) < 1e-9
    assert 10.0 < d["msv_year"] < 11.0


def test_radon_reports_progeny_and_dose(model_path):
    m = vsm.parse(model_path)
    r = analysis.radon_steady(m, surface_bq_s_m2={"1": 1.0}, hours_per_year=2000.0)
    a = r["airways"]["1"]
    assert a["air_age_min"] > 0 and 0 < a["equilibrium_factor"] < 1
    assert abs(a["eec_bq_m3"] - a["equilibrium_factor"] * a["bq_m3"]) < 1e-2
    assert abs(a["wl"] - a["eec_bq_m3"] / 3700.0) < 1e-4
    assert r["max_msv_year"] > 0
    # downstream air is older
    assert r["airways"]["2"]["air_age_min"] > a["air_age_min"]

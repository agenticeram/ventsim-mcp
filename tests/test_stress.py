"""Heat stress: TWL, WBGT, cooling."""
import pytest

from ventsim_mcp import server, stress, thermo, vsm


def test_twl_falls_with_heat_and_rises_with_velocity():
    assert stress.twl(28, 22, 1.0) > stress.twl(30, 25, 1.0) > stress.twl(33, 28, 1.0)
    assert stress.twl(30, 25, 2.0) > stress.twl(30, 25, 0.5)
    assert stress.zone(250) == "unrestricted" and stress.zone(100) == "withdrawal"


def test_wbgt():
    assert stress.wbgt(30, 25) == pytest.approx(26.5)


def test_heat_stress_tool_runs(model_path):
    r = server.heat_stress(model_path, wbgt_limit=20)
    assert r["airways"] == 3 and sum(r["by_zone"].values()) == 3


def test_cooling_brings_wet_bulb_down(model_path):
    m = vsm.parse(model_path)
    load = {"1": 500.0}
    target = thermo.temperatures(m, None, load)["2"]["wb_out"] - 2
    r = stress.cooling_required(m, "1", ["2"], target, extra_heat_kw=load)
    assert r["cooling_kw"] > 0
    assert r["targets"]["2"]["wet_bulb_after_C"] <= target + 0.05

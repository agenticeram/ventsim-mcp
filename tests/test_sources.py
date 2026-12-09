"""contaminant_source: readings made with contaminant_spread's mixing are traced back."""
import pytest

from ventsim_mcp import server, sources, thermo, vsm
from test_safety_planning import _build


@pytest.fixture()
def mine_path(tmp_path):
    return _build(tmp_path)


def _readings(m, src, at):
    c = thermo.concentrations(m, src)
    return {u: c[u]["c_out"] * 1e6 for u in at}


def test_sensitivity_matches_spread(mine_path):
    m = vsm.parse(mine_path)
    sens, _q = sources.sensitivities(m, ["5", "6"])
    for u in ("1", "3", "4", "5"):
        c = _readings(m, {u: 0.01}, ["5", "6"])
        for x in ("5", "6"):
            assert c[x] == pytest.approx(0.01 * sens[x].get(u, 0.0) * 1e6, rel=1e-6, abs=1e-9)


def test_single_reading_lists_upstream(mine_path):
    m = vsm.parse(mine_path)
    res = sources.find(m, _readings(m, {"3": 0.02}, ["6"]))
    ids = {i["Unique No"] for i in res["items"]}
    assert {"1", "2", "3", "4", "5", "6"} <= ids
    three = next(i for i in res["items"] if i["Unique No"] == "3")
    assert three["release_m3s"] == pytest.approx(0.02, rel=1e-4)
    assert three["predicted_ppm"]["6"] == pytest.approx(res["measurements_ppm"]["6"], rel=1e-4)


def test_clean_and_extra_readings_narrow_it(mine_path):
    m = vsm.parse(mine_path)
    meas = _readings(m, {"3": 0.02}, ["3", "6"])
    meas["4"] = 0.0
    res = sources.find(m, meas)
    ids = [i["Unique No"] for i in res["items"]]
    assert "4" not in ids and "2" not in ids  # would show in the clean drive 4
    assert "5" not in ids and "6" not in ids  # downstream of reading at 3
    best = res["items"][0]
    assert best["misfit_ratio"] == pytest.approx(1.0, abs=1e-3)
    assert next(i for i in res["items"] if i["Unique No"] == "3")["release_m3s"] == \
        pytest.approx(0.02, rel=1e-4)


def test_errors(mine_path):
    m = vsm.parse(mine_path)
    with pytest.raises(ValueError, match="at least one"):
        sources.find(m, {})
    with pytest.raises(ValueError, match="nothing to trace"):
        sources.find(m, {"5": 0.0})
    with pytest.raises(ValueError, match="Unique No"):
        sources.find(m, {"99": 5.0})


def test_tool(mine_path):
    m = vsm.parse(mine_path)
    res = server.contaminant_source(mine_path, _readings(m, {"5": 0.01}, ["6"]))
    assert res["airflow"] == "saved" and res["candidates"] >= 1
    res = server.contaminant_source(mine_path, {"6": 10.0}, fan_speed={"1": 80})
    assert res["airflow"] == "re-solved"

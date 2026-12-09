"""diesel_gases: release rates by hand and mixing on the synthetic mine."""
import pytest

from ventsim_mcp import emissions, server, vsm
from test_safety_planning import _build


@pytest.fixture()
def mine_path(tmp_path):
    return _build(tmp_path)


def test_gas_rates_by_hand():
    r = emissions.gas_rates(100.0, 1.0, emissions.DEFAULT_FACTORS)
    # CO: 100 kW x 3.5 g/kWh = 350 g/h -> /28.01 g/mol x 0.024465 m3/mol
    assert r["co"] == pytest.approx(350 / 3600 / 28.01 * 0.024465)
    # NOx 920 g/h as NO2 mass: 5 % NO2, the rest NO by moles
    assert r["no2"] == pytest.approx(920 * 0.05 / 3600 / 46.01 * 0.024465)
    assert r["no"] == pytest.approx(920 * 0.95 / 3600 / 46.01 * 0.024465)
    assert r["o2"] == pytest.approx(78000 / 3600 / 32.0 * 0.024465)


def test_downstream_concentration(mine_path):
    m = vsm.parse(mine_path)
    q5 = abs(next(m.num(r, "Quantity") for r in m.rows() if m.value(r, "Unique No") == "5"))
    res = emissions.assess(m)
    rate = emissions.gas_rates(300.0, 1.0, emissions.DEFAULT_FACTORS)
    by = {i["Unique No"]: i for i in res["items"]}
    assert set(by) == {"5", "6"}  # only the engine's airway and the raise after it
    for g in ("co", "co2", "no", "no2"):
        assert by["5"][f"{g}_ppm"] == pytest.approx(rate[g] / q5 * 1e6, rel=1e-3, abs=1e-4)
        assert by["6"][f"{g}_ppm"] == pytest.approx(by["5"][f"{g}_ppm"], rel=1e-3)
    assert by["5"]["o2_pct"] == pytest.approx(20.95 * (1 - rate["o2"] / q5), abs=1e-3)


def test_engine_factors_and_limits(mine_path):
    m = vsm.parse(mine_path)
    full = emissions.assess(m)
    half = emissions.assess(m, engine_factors={"5": {"load_factor": 0.5, "co": 7.0}},
                            limits={"co": 0.001})
    a, b = full["items"][0], half["items"][0]
    assert b["co_ppm"] == pytest.approx(a["co_ppm"], rel=1e-3)  # 0.5 x 2 = same CO
    assert b["co2_ppm"] == pytest.approx(a["co2_ppm"] / 2, rel=1e-3)
    assert "co" in b["over_limit"] and half["airways_over_limit"]["co"] == 2


def test_errors(mine_path):
    m = vsm.parse(mine_path)
    with pytest.raises(ValueError, match="unknown factor"):
        emissions.assess(m, factors={"pm": 1})
    with pytest.raises(ValueError, match="no diesel power"):
        emissions.assess(m, engine_factors={"3": {"co": 1}})
    with pytest.raises(ValueError, match="unknown airways"):
        emissions.assess(m, engine_factors={"99": {"co": 1}})


def test_tool(mine_path):
    res = server.diesel_gases(mine_path, load_factor=0.6)
    assert res["airflow"] == "saved" and res["engines"][0]["load_factor"] == 0.6
    res = server.diesel_gases(mine_path, fan_speed={"1": 80})
    assert res["airflow"] == "re-solved"

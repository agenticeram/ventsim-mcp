"""Heat and natural ventilation solved together."""
import gzip

import pytest

from ventsim_mcp import natural, server, vsm

from test_vsm import COLS, _row


def _with(row: str, **vals) -> str:
    f = row.split("	")
    for k, v in vals.items():
        f[COLS.index(k.replace("_", " "))] = v
    return "	".join(f)


@pytest.fixture()
def shaft_path(tmp_path):
    # 0.1 Ns2/m8 per airway: 250 Pa each at 50 m3/s (the fan curve is calibrated to it)
    rows = [_with(_row(1, "Intake", ("0", "0", "0"), ("0", "0", "-300"), "50", fan="1"),
                  Resistance_Total="0.1", Length="300"),
            _with(_row(2, "Drive", ("0", "0", "-300"), ("500", "0", "-300"), "50"),
                  Resistance_Total="0.1", Length="500"),
            _with(_row(3, "Exhaust", ("500", "0", "-300"), ("500", "0", "0"), "50"),
                  Resistance_Total="0.1", Length="300")]
    lines = ["4.0\tTest\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t 6.0.0.0", "PRESETS", "END\tPRESETS",
             "\t".join(COLS), *rows, "FANS", "1\tTest Fan\t2.8", "0\t2100\t0", "END\tFANS",
             "ROLLBACK\tx", "ENDFILE"]
    p = tmp_path / "shaft.vsm"
    p.write_bytes(gzip.compress("\r\n".join(lines).encode("latin-1")))
    return str(p)


def test_unchanged_model_is_unchanged(shaft_path):
    r = natural.heat_coupled(vsm.parse(shaft_path))
    assert r["converged"]
    assert all(abs(r["flow"][u] - r["flow_frozen_nvp"][u]) < 1e-6 for u in r["flow"])


def test_heat_in_upcast_shaft_helps_airflow(shaft_path):
    m = vsm.parse(shaft_path)
    r = natural.heat_coupled(m, extra_heat_kw={"2": 3000.0})
    assert r["nvp_delta"]["3"] > 0  # warmer, lighter air rising: aids flow 1 -> 2
    assert abs(r["flow"]["3"]) > abs(r["flow_frozen_nvp"]["3"])


def test_fire_scenario_tool(shaft_path):
    out = server.fire_scenario(shaft_path, "2", heat_kw=3000.0, co_m3s=0.05,
                               duration_s=600, threshold_ppm=25)
    assert out["airflow"]["iterations"] >= 1
    assert out["smoke"]["airways_reached"] >= 1


def test_fire_growth(shaft_path):
    from ventsim_mcp import fire
    # oxygen: 50 m3/s of air burning down to 12 % O2
    assert fire.oxygen_limit_kw(50.0, 1.2, 12.0) == pytest.approx(
        50 * 1.2 * 0.232 * (8.9 / 20.9) * 13100, rel=1e-9)
    out = server.fire_growth(shaft_path, "2", peak_kw=5000.0, growth="fast",
                             duration_s=600, step_s=60)
    tl = out["timeline"]
    assert len(tl) == 10 and out["time_to_peak_s"] == pytest.approx(326, abs=1)
    heats = [x["heat_kw"] for x in tl]
    assert heats == sorted(heats) and heats[0] == pytest.approx(0.0469 * 3600, rel=1e-3)
    assert heats[-1] == pytest.approx(5000.0) and not tl[-1]["oxygen_limited"]
    assert tl[-1]["fire_temp_out_C"] > tl[0]["fire_temp_out_C"]
    assert tl[-1]["throttled_airways"] >= 1
    # without throttling the hot airways keep their resistance: more air through the fire
    free = server.fire_growth(shaft_path, "2", peak_kw=5000.0, growth="fast",
                              duration_s=600, step_s=60, throttle=False)
    assert abs(free["timeline"][-1]["fire_airflow_m3s"]) > abs(tl[-1]["fire_airflow_m3s"])
    # little oxygen to spare: the fire is held back
    lean = server.fire_growth(shaft_path, "2", peak_kw=50000.0, growth=0.5,
                              duration_s=600, step_s=120, o2_min_pct=20.0)
    assert lean["timeline"][-1]["oxygen_limited"]
    assert lean["timeline"][-1]["heat_kw"] < 50000.0
    with pytest.raises(ValueError):
        server.fire_growth(shaft_path, "2", 1000.0, growth="huge")
    with pytest.raises(ValueError):
        server.fire_growth(shaft_path, "2", 1000.0, duration_s=6000, step_s=10)


def test_still_air_gets_scaled_nvp_change():
    rho0 = {"a": 1.2, "b": 1.2, "c": 1.2}
    rho = {"a": 1.1, "b": 1.1, "c": 1.1}
    dz = {"a": 100.0, "b": 100.0, "c": 0.0}
    d = natural._nvp_change(rho, rho0, dz, {"a": 5.0, "b": 0.1, "c": 5.0}, 0.5)
    full = natural.G * 100.0 * (1.1 - 1.2)
    assert d["a"] == pytest.approx(full)
    assert d["b"] == pytest.approx(full * 0.2)  # 0.1 of 0.5 m3/s: a fifth of it
    assert "c" not in d  # level airway: no NVP
    assert natural._nvp_change(rho, rho0, dz, {"b": 0.1}, 0.0)["b"] == pytest.approx(full)

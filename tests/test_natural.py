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

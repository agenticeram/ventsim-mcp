"""stage_compare: every stage solved from its inputs and compared."""
import gzip

import pytest

from test_vsm import COLS
from ventsim_mcp import server

COLS2 = COLS + ["Fan Power"]


def _model(tmp_path):
    """Fan in airway 1 (both stages) feeding a Y: stage 0 has one outlet (airway 2),
    stage 1 adds a second outlet (airway 3), so it takes more air and power."""
    lines = ["4.0\tT\t1 6.0.0.0", "\t".join(COLS2)]
    spec = [("1", (0, 0), (1, 0), "40", "3", "1", "100"), ("2", (1, 0), (2, 0), "20", "3", "0", ""),
            ("3", (1, 0), (2, 1), "20", "2", "0", "")]
    for uid, p1, p2, q, stage, fan, kw in spec:
        d = dict.fromkeys(COLS2, "")
        d.update({"MAIN": uid, "Unique No": uid, "X1": str(p1[0]), "Y1": str(p1[1]), "Z1": "0",
                  "X2": str(p2[0]), "Y2": str(p2[1]), "Z2": "0", "Quantity": q, "Stage": stage,
                  "Fan Type": fan, "Fan Numbers": "1", "Resistance Total": "0.5",
                  "Fan Power": kw})
        lines.append("\t".join(d[c] for c in COLS2))
    lines += ["FANS", "1\tTest Fan\t2.8\t0\t0\t0\t0\t1.2", "0\t2000\t2100\t0\t60\t0",
              "0\t1800\t1900\t20\t75\t50", "0\t1200\t1300\t40\t70\t70",
              "0\t0\t100\t60\t40\t30", "END\tFANS", "ENDFILE"]
    p = tmp_path / "stages.vsm"
    p.write_bytes(gzip.compress("\r\n".join(lines).encode("latin-1")))
    return str(p)


def test_stage_compare(tmp_path):
    p = _model(tmp_path)
    r = server.stage_compare(p, required_airflow={"0": 38.0, "1": 38.0}, price_per_kwh=0.1)
    s0, s1 = r["stages"]
    assert (s0["stage"], s1["stage"]) == (0, 1) and s0["airways"] == 2 and s1["airways"] == 3
    assert s0["converged"] and s1["converged"]
    # intake = fan airflow; the second outlet lowers resistance and raises airflow
    assert abs(s0["intake_m3s"] - s0["fans"][0]["airflow_m3s"]) < 0.05
    assert s1["intake_m3s"] > s0["intake_m3s"]
    assert "short" in s0["flags"] and "short" not in s1["flags"]
    assert s0["margin_m3s"] < 0 < s1["margin_m3s"]
    assert s1["vs_previous"]["airways_added"] == 1 and s1["vs_previous"]["delta_intake_m3s"] > 0
    assert s1["energy_cost_per_year"] == pytest.approx(s1["fan_power_kw"] * 876, rel=1e-3)
    assert r["saved_results_stage"] == 1 and "vs_saved_error" in s1
    assert s1["saved_fan_power_kw"] == 100.0


def test_stage_compare_subset_and_errors(tmp_path):
    p = _model(tmp_path)
    r = server.stage_compare(p, stages=[1])
    assert [s["stage"] for s in r["stages"]] == [1] and "vs_previous" not in r["stages"][0]
    with pytest.raises(ValueError):
        server.stage_compare(p, stages=[4])

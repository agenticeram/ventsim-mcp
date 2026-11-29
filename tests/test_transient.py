"""Transient transport: steady limit, plug-flow arrival, blast clearance."""
import pytest

from ventsim_mcp import server, transient, vsm


def test_continuous_release_reaches_steady_g_over_q(model_path):
    m = vsm.parse(model_path)
    r = transient.simulate(m, releases=[{"airway": "1", "rate_m3s": 0.05}], duration_s=2000,
                           dt_s=1.0, monitor=["1", "2"])
    a = {x["Unique No"]: x for x in r["airways"]}
    assert a["1"]["peak_ppm"] == pytest.approx(1e6 * 0.05 / 50, rel=1e-3)  # 1000 ppm
    # junction: 50 m3/s at 1000 ppm into both branches
    assert a["2"]["peak_ppm"] == pytest.approx(1000, rel=1e-3)


def test_plug_flow_arrival_time(model_path):
    m = vsm.parse(model_path)
    # tau of airway 1 = 25 m2 * 100 m / 50 m3/s = 50 s; airway 2: 2500 / 30 = 83 s
    r = transient.simulate(m, initial_ppm={"1": 100.0}, duration_s=400, dt_s=0.5,
                           monitor=["2"], threshold_ppm=1.0)
    first = r["airways"][0]["first_above_s"]
    assert 0 < first < 100


def test_blast_clearance_finishes(model_path):
    r = server.blast_clearance(model_path, ["1"], fume_m3=2.5, threshold_ppm=25)
    assert r["initial_face_ppm"] == pytest.approx(1000)
    assert r["re_entry_after_s"] is not None and r["re_entry_after_s"] > 50


def test_needs_a_source(model_path):
    with pytest.raises(ValueError):
        transient.simulate(vsm.parse(model_path))

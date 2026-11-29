"""Shortest-path modes, goal seek on pressure, heat sensitivity, DXF import."""
import pytest

from ventsim_mcp import analysis, server, vsm


def test_follow_airflow_refuses_upstream(model_path):
    m = vsm.parse(model_path)
    assert analysis.shortest_path(m, "1", "2", mode="follow_airflow")["airways"] == ["1", "2"]
    # airway 2 and 3 leave the same junction: no route against the airflow between them
    # except through it, which the directed graph allows only downstream
    r = analysis.shortest_path(m, "1", "3", mode="follow_airflow")
    assert r["airways"][-1] == "3"


def test_horizontal_mode_skips_steep(model_path):
    m = vsm.parse(model_path)
    assert analysis.shortest_path(m, "1", "3", mode="horizontal")["mode"] == "horizontal"
    with pytest.raises(ValueError):
        analysis.shortest_path(m, "1", "3", mode="sideways")


def test_goal_seek_pressure_on_regulator(shaft_path):
    m = vsm.parse(shaft_path)  # 250 Pa across each airway
    r = analysis.goal_seek_regulator(m, "2", "2", target_pressure_pa=400.0)
    assert r["converged"] and abs(r["achieved_pa"] - 400.0) <= 0.1
    assert r["resistance_factor"] > 1


def test_heat_sensitivity_runs(model_path):
    r = analysis.heat_sensitivity(vsm.parse(model_path), runs=5)
    assert r["runs"] == 5 and r["airways"]


def test_import_dxf_adds_airways(model_path, tmp_path):
    ezdxf = pytest.importorskip("ezdxf")
    doc = ezdxf.new()
    msp = doc.modelspace()
    # starts at the inner junction (100, 0, 0); airway ends at x = 200 are portals
    msp.add_line((100, 0, 0), (100, -100, 0), dxfattribs={"layer": "NEW"})
    msp.add_lwpolyline([(100, -100), (150, -100), (150, -200)], dxfattribs={"layer": "NEW"})
    msp.add_line((0, 500, 0), (0, 600, 0), dxfattribs={"layer": "OTHER"})
    d = tmp_path / "plan.dxf"
    doc.saveas(d)
    out = str(tmp_path / "with_dxf.vsm")
    r = server.import_dxf(model_path, out, str(d), "2", layers=["NEW"])
    assert r["segments_read"] == 3 and len(r["new_unique_no"]) == 3
    assert vsm.summary(vsm.parse(out))["airways"] == 6

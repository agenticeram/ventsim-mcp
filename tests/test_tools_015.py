"""Survey comparison, regulator goal seek, airway size economics, duct leakage."""
import math

import pytest

from ventsim_mcp import analysis, duct, finance, server, survey, vsm


def test_survey_flags_off_reading(model_path, tmp_path):
    m = vsm.parse(model_path)
    r = survey.compare(m, {"1": 50.0, "2": 20.0, "99": 1.0})
    assert r["compared"] == 2 and r["not_in_model"] == ["99"]
    worst = r["airways"][0]
    assert worst["Unique No"] == "2" and worst["outside_tolerance"]
    assert not r["airways"][1]["outside_tolerance"]


def test_survey_csv_velocity_and_decimal_comma(model_path, tmp_path):
    f = tmp_path / "s.csv"
    f.write_text("Unique No;velocity\n1;2,0\n", encoding="utf-8")
    r = server.compare_survey(model_path, csv_path=str(f))
    assert r["airways"][0]["measured_m3s"] == 50.0  # 2 m/s * 25 m2
    assert r["flagged"] == 0


def test_survey_reversed_direction(model_path):
    r = survey.compare(vsm.parse(model_path), {"1": -50.0})
    assert r["airways"][0]["direction_reversed"] and r["flagged"] == 1


def test_goal_seek_regulator_needs_one_target(model_path):
    with pytest.raises(ValueError):
        analysis.goal_seek_regulator(vsm.parse(model_path), "2", "2")


def test_size_economics_trade_off():
    r = finance.airway_size_economics(100.0, 1000.0, [3, 4, 5, 6, 7, 8, 10],
                                      excavation_cost_per_m3=60, price_per_kwh=0.12)
    sizes = r["sizes"]
    assert sizes[0]["fan_power_kw"] > sizes[-1]["fan_power_kw"]
    assert sizes[0]["excavation_cost"] < sizes[-1]["excavation_cost"]
    assert r["economic"]["total_cost"] == min(s["total_cost"] for s in sizes)


def test_duct_without_leakage_is_plain_friction():
    r = duct.duct_leakage(500, 1.0, 0.0, face_airflow_m3s=10.0)
    a = math.pi / 4
    R = 0.0037 * math.pi * 500 / a ** 3
    assert r["leakage_m3s"] == 0.0
    assert abs(r["fan_total_pressure_pa"] - (R * 100 + 0.6 * (10 / a) ** 2)) < 1.0


def test_duct_modes_agree():
    a = duct.duct_leakage(1000, 1.0, 0.05, face_airflow_m3s=12.0)
    assert a["leakage_m3s"] > 0 and a["fan_airflow_m3s"] > 12.0
    b = duct.duct_leakage(1000, 1.0, 0.05, fan_airflow_m3s=a["fan_airflow_m3s"])
    assert abs(b["face_airflow_m3s"] - 12.0) < 1e-3


def test_goal_seek_regulator_hits_target(model_path):
    m = vsm.parse(model_path)
    r = analysis.goal_seek_regulator(m, "2", "3", target_m3s=35.0)
    assert r["converged"] and r["resistance_factor"] > 1
    r = analysis.goal_seek_regulator(m, "2", "2", target_velocity=0.4)  # 10 m3/s
    assert r["converged"] and abs(r["achieved_m3s"] - 10.0) <= 0.01

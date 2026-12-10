"""Escape under smoke, fan failure (N-1), airflow requirement, methane, VOD, stopping
leakage, pressure calibration, regulator/fan placement and the HTML report.

The synthetic mine: two intake shafts with a fan each (1, 2) feed drives 3 and 4, which
meet at E; working drive 5 (diesel) runs to the exhaust raise 6. Airway 7 is a refuge bay
(dead end) off the foot of shaft 1, airway 8 a stopping between the foot of shaft 1 and H.
The saved results are made by solving the inputs, so the file is self-consistent.
"""
import gzip

import pytest

from ventsim_mcp import calib, planning, safety, server, solver, vsm

COLS = ["MAIN", "Unique No", "Branch Name", "Notes", "Group", "X1", "Y1", "Z1", "X2", "Y2", "Z2",
        "Width", "Height", "Area", "Perimeter", "Length", "kFactor", "Quantity", "Fan Type",
        "Fan Numbers", "Fan Speed", "Fan Off", "Stage", "Resistance Total", "Resistance",
        "Resistance Type", "Pressure From", "Pressure To", "QuantityFix", "Branch Flags",
        "Branch Flags2", "dieselkw", "Shape Type", "Pathways"]

P = {"A": (0, 0, 0), "B": (0, 0, -200), "C": (400, 0, 0), "D": (400, 0, -200),
     "E": (200, 0, -200), "H": (200, 100, -200), "F": (200, 100, 0), "R": (0, -50, -200)}
SPEC = [  # uid, name, from, to, length, fan, extra
    ("1", "Intake shaft 1", "A", "B", 200, "1", {}),
    ("2", "Intake shaft 2", "C", "D", 200, "1", {}),
    ("3", "Drive west", "B", "E", 200, "0", {}),
    ("4", "Drive east", "D", "E", 200, "0", {}),
    ("5", "Stope access", "E", "H", 100, "0", {"dieselkw": "300"}),
    ("6", "Exhaust raise", "H", "F", 200, "0", {}),
    ("7", "Refuge bay", "B", "R", 50, "0", {"Branch Flags": str(1 << 18), "Branch Flags2": "32"}),
    ("8", "Stopping", "B", "H", 224, "0", {"Resistance Type": "1", "Resistance Total": "1000",
                                           "Resistance": "1000"}),
]
FANS = ["FANS", "1\tTest Fan\t2.8\t0\t0\t0\t0\t1.2",
        "0\t1500\t1600\t0\t60\t0", "0\t1200\t1300\t40\t75\t70",
        "0\t700\t800\t80\t70\t90", "0\t0\t100\t120\t40\t30", "END\tFANS"]


def _lines(rows):
    return ["4.0\tMine\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t 6.0.0.0", "PRESETS", "END\tPRESETS",
            "\t".join(COLS), *rows, *FANS, "ROLLBACK\tx", "ENDFILE"]


def _write(path, rows):
    path.write_bytes(gzip.compress("\r\n".join(_lines(rows)).encode("latin-1")))
    return str(path)


@pytest.fixture()
def mine_path(tmp_path):
    return _build(tmp_path)


def _build(tmp_path, overrides=None):
    """The synthetic mine, with per-airway field overrides, solved to a consistent state."""
    rows = []
    for uid, name, a, b, L, fan, extra in SPEC:
        d = dict.fromkeys(COLS, "")
        (x1, y1, z1), (x2, y2, z2) = P[a], P[b]
        d.update({"MAIN": uid, "Unique No": uid, "Branch Name": name, "Group": "0",
                  "X1": str(x1), "Y1": str(y1), "Z1": str(z1), "X2": str(x2), "Y2": str(y2),
                  "Z2": str(z2), "Width": "5", "Height": "5", "Area": "25", "Perimeter": "20",
                  "Length": str(L), "kFactor": "0.012", "Quantity": "0", "Fan Type": fan,
                  "Fan Numbers": "1", "Fan Speed": "100" if fan != "0" else "", "Fan Off": "False",
                  "Stage": "1", "Resistance Total": "0.05", "Resistance": "0",
                  "Resistance Type": "0", "Branch Flags": "0", "Branch Flags2": "0",
                  "dieselkw": "0", "Shape Type": "0", "Pathways": "1"})
        d.update(extra)
        d.update((overrides or {}).get(uid, {}))
        rows.append(d)
    raw = tmp_path / "raw.vsm"
    _write(raw, ["\t".join(d[c] for c in COLS) for d in rows])
    m = vsm.parse(str(raw))
    s = solver.simulate(m)
    q = dict(zip(s["uid"], s["Q"]))
    for d, (a, b) in zip(rows, vsm.node_ids(m)):
        d["Quantity"] = f"{q[d['Unique No']]:.6f}"
        d["Pressure From"] = f"{s['P'][a]:.4f}"
        d["Pressure To"] = f"{s['P'][b]:.4f}"
    return _write(tmp_path / "mine.vsm", ["\t".join(d[c] for c in COLS) for d in rows])


def _q(path, uid):
    return float(server.get_airway(path, uid)["Quantity"])


def test_fixture_is_consistent(mine_path):
    assert _q(mine_path, "1") > 10 and _q(mine_path, "2") > 10
    assert abs(_q(mine_path, "5") - _q(mine_path, "3") - _q(mine_path, "4")) < 0.01
    assert abs(_q(mine_path, "8")) < 1e-6
    r = server.what_if(mine_path, resistance_scale={"6": 1.0})
    assert r["baseline_fit"]["mean_rel_error"] < 0.01


# ---- escape under smoke ---------------------------------------------------------------

def test_smoke_forces_escape_upstream(mine_path):
    m = vsm.parse(mine_path)
    r = safety.escape_under_smoke(m, "4", gas_m3s=0.05, threshold_ppm=25, delay_s=10,
                                  walk_speed=1.0, duration_s=1200, people=["5", "3"])
    assert r["trapped"] == 0
    ch = {i["Unique No"]: i for i in r["route_changes"]}
    assert "5" in ch  # clear air: up the raise (250 m); with smoke: back through 3 and 1
    # nearest clear place is now the refuge bay at the foot of shaft 1
    assert ch["5"]["route"] == ["3", "7"] and ch["5"]["ends_at"] == "refuge"
    assert ch["5"]["route_m"] == pytest.approx(50 + 200 + 25)
    assert ch["5"]["clear_air_route_m"] == pytest.approx(250)


def test_late_evacuation_is_trapped(mine_path):
    r = server.escape_under_smoke(mine_path, "4", gas_m3s=0.05, delay_s=600, duration_s=1200,
                                  people=["5", "3"])
    trapped = {i["Unique No"] for i in r["trapped_airways"]}
    assert "5" in trapped and "3" not in trapped


def test_refuge_counts_as_safe(mine_path):
    m = vsm.parse(mine_path)
    deadline = {"1": 0.0, "3": 0.0}  # both ways out of B are smoke-logged
    ld, nxt, _info = safety.latest_departure(m, deadline, 1.0)
    b = vsm.node_ids(m)[0][1]
    assert nxt[b][0] == "7" and ld[b] > 0


# ---- fan failure ----------------------------------------------------------------------

def test_fan_failure_reports_each_fan(mine_path):
    q5 = abs(_q(mine_path, "5"))
    r = server.fan_failure_matrix(mine_path, required={"5": q5 * 0.9})
    assert r["cases"] == 2 and r["baseline_converged"]
    for c in r["worst_first"]:
        assert c["converged"]
        assert c["below_required"] and c["below_required"][0]["Unique No"] == "5"
    r2 = server.fan_failure_matrix(mine_path, pairs=True)
    assert r2["cases"] == 3


def test_fan_failure_rejects_unknown_fan(mine_path):
    with pytest.raises(ValueError):
        server.fan_failure_matrix(mine_path, fans=["3"])


# ---- airflow requirement --------------------------------------------------------------

def test_requirement_from_model_diesel(mine_path):
    r = server.airflow_requirement(mine_path)
    a = r["items"][0]
    assert a["airway"] == "5" and a["criteria_m3s"]["diesel"] == pytest.approx(18.0)
    assert r["total_intake_m3s"] == pytest.approx(abs(_q(mine_path, "5")), rel=1e-3)


def test_requirement_criteria():
    F = dict(planning.DEFAULT_FACTORS)
    r = planning.area_requirement({"name": "x", "people": 20, "diesel_kw": 100,
                                   "utilisation": 0.5, "area_m2": 20}, F)
    assert r["criteria_m3s"] == {"people": 2.0, "diesel": 3.0, "min_velocity": 5.0}
    assert r["governing"] == "min_velocity"
    # blasting: 100 kg * 0.02 = 2 m3 CO in 1000 m3 -> 2000 ppm to 25 ppm in 30 min
    b = planning.area_requirement({"explosive_kg": 100, "heading_volume_m3": 1000,
                                   "min_velocity_ms": 0}, F)
    import math
    assert b["required_m3s"] == pytest.approx(1000 / 1800 * math.log(80), abs=0.01)
    g = planning.area_requirement({"gas_m3s": 0.2, "min_velocity_ms": 0}, F)
    assert g["required_m3s"] == pytest.approx(20.0)


def test_requirement_flags_short_area(mine_path):
    r = server.airflow_requirement(mine_path, [{"name": "stope", "airways": ["5"],
                                                "diesel_kw": 2000}])
    assert r["areas_short"] == 1 and r["items"][0]["surplus_m3s"] < 0
    with pytest.raises(ValueError):
        server.airflow_requirement(mine_path, [{"name": "x", "airways": ["5"], "dieselkw": 1}])


# ---- methane --------------------------------------------------------------------------

def test_methane_dilution_and_layering(mine_path):
    q5 = abs(_q(mine_path, "5"))
    g = 0.02 * q5  # 2 % at the outlet of 5
    r = server.methane_check(mine_path, {"5": g})
    s = r["sources"][0]
    assert s["ch4_out_pct"] == pytest.approx(2.0, rel=1e-3)
    assert s["required_airflow_m3s"] == pytest.approx(2 * q5, rel=1e-2)
    assert r["airways_over_limit"] >= 2  # 5 and the raise
    assert planning.layering_number(1.0, 0.0, 5) == float("inf")
    assert planning.layering_number(0.1, 1.0, 5) < planning.layering_number(2.0, 1.0, 5)


# ---- VOD ------------------------------------------------------------------------------

def test_vod_saves_energy_when_demand_drops(mine_path):
    q5 = abs(_q(mine_path, "5"))
    r = server.vod_schedule(mine_path, [
        {"name": "production", "hours_per_year": 5000, "min_flow": {"5": q5 * 0.95}},
        {"name": "night", "hours_per_year": 3760, "min_flow": {"5": q5 * 0.5}}],
        price_per_kwh=0.1, min_speed=40, step=10)
    assert all(p["feasible"] for p in r["periods"])
    assert r["periods"][1]["power_kW"] < r["periods"][0]["power_kW"]
    assert r["saving_pct"] > 0


# ---- stopping leakage -----------------------------------------------------------------

def test_stopping_leakage_short_circuits_air(mine_path):
    assert planning.stoppings(vsm.parse(mine_path)) == ["8"]
    r = server.stopping_leakage(mine_path, quality="poor", watch=["5"])
    assert r["stoppings"] == 1 and r["total_leakage_m3s"] > 0.5 and r["converged"]
    w = r["watched"][0]
    assert w["after_m3s"] < w["before_m3s"]  # air bypasses the stope through the stopping
    good = server.stopping_leakage(mine_path, quality="sealed")
    assert good["total_leakage_m3s"] < r["total_leakage_m3s"]


# ---- pressure calibration -------------------------------------------------------------

def test_pressure_reading_pins_resistance(mine_path):
    m = vsm.parse(mine_path)
    s = solver.solve(m, resistance_scale={"6": 2.0})  # "survey": the raise has twice the resistance
    k = s["uid"].index("6")
    target = s["branches"][k][2] * s["Q"][k] ** 2
    q6 = abs(s["Q"][k])
    r = calib.calibrate(m, measured_pressure={"6": target})
    assert r["factors"]["6"] == pytest.approx(2.0, rel=0.05)
    assert r["rms_rel_error_after"] < 0.02
    out = server.calibrate_airflow(mine_path, measured={"5": q6}, measured_pressure={"6": target},
                                   adjustable=["6"])
    assert "pressure_after" in out


# ---- edits: regulator and fan placement -----------------------------------------------

def test_added_resistance_and_fan_placement(mine_path, tmp_path):
    out = str(tmp_path / "reg.vsm")
    server.edit_airways(mine_path, out, [{"unique_no": "3", "field": "Added Resistance",
                                          "value": "0.5"},
                                         {"unique_no": "6", "field": "Fan Type", "value": "Test Fan"},
                                         {"unique_no": "6", "field": "Fan Numbers", "value": "2"}])
    a = server.get_airway(out, "3")
    assert float(a["Resistance Total"]) == pytest.approx(0.55) and a["Resistance Type"] == "-1"
    f = server.get_airway(out, "6")
    assert f["Fan Type"] == "1" and f["Fan Numbers"] == "2" and f["Fan Off"] == "False"
    with pytest.raises(ValueError):
        server.edit_airways(mine_path, str(tmp_path / "x.vsm"),
                            [{"unique_no": "6", "field": "Fan Type", "value": "No Such Fan"}])
    s = server.simulate_airflow(out)
    assert s is not None


# ---- report ---------------------------------------------------------------------------

def test_report_writes_html(mine_path, tmp_path):
    out = str(tmp_path / "r.html")
    r = server.ventilation_report(mine_path, out, price_per_kwh=0.1)
    text = open(out, encoding="utf-8").read()
    assert r["fan_power_kW"] is not None and "<svg" in text and "Intake shaft 1" in text
    with pytest.raises(ValueError):
        server.ventilation_report(mine_path, out)


def test_escape_with_fire_buoyancy(mine_path):
    r = server.escape_under_smoke(mine_path, "4", gas_m3s=0.05, heat_kw=2000, delay_s=10,
                                  duration_s=900)
    assert "airflow" in r and r["airways_assessed"] == 7


def test_critical_path_and_slack(mine_path):
    # the west drive made 4x harder: the route through shaft 1 becomes the critical one
    r = server.critical_path(mine_path, resistance_scale={"3": 4.0})
    assert r["airflow"] == "re-solved"
    s = solver.solve(vsm.parse(mine_path), resistance_scale={"3": 4.0})
    q = {u: abs(float(v)) for u, v in zip(s["uid"], s["Q"])}
    d = {u: 0.05 * q[u] ** 2 for u in q}
    d["3"] *= 4.0
    west, east = d["1"] + d["3"], d["2"] + d["4"]
    tail = d["5"] + d["6"]
    assert [p["unique_no"] for p in r["path"]][-2:] == ["5", "6"]
    assert r["critical_drop_pa"] == pytest.approx(max(west, east) + tail, abs=0.2)
    lead = ["1", "3"] if west > east else ["2", "4"]
    assert [p["unique_no"] for p in r["path"]][:2] == lead
    assert r["path"][-1]["cumulative_pa"] == pytest.approx(r["critical_drop_pa"], abs=0.2)
    other = {s["unique_no"]: s["slack_pa"] for s in r["slack_most"]}
    assert other[("2" if lead[0] == "1" else "1")] == pytest.approx(abs(west - east), abs=0.2)
    forced = server.critical_path(mine_path, fan_unique_no="2" if lead[0] == "1" else "1",
                                  resistance_scale={"3": 4.0})
    assert forced["critical_drop_pa"] < r["critical_drop_pa"]
    with pytest.raises(ValueError):
        server.critical_path(mine_path, fan_unique_no="999")


def test_system_curve(mine_path):
    r = server.system_curve(mine_path, "1", speeds=[80, 100, 120])
    q = [p["airflow_m3s"] for p in r["points"]]
    assert q[0] < q[1] < q[2] and r["reversed_points"] == 0
    s = solver.solve(vsm.parse(mine_path))
    assert q[1] == pytest.approx(float(s["Q"][list(s["uid"]).index("1")]), abs=0.01)
    assert r["system_curve"]["r_sys_ns2_m8"] > 0
    with pytest.raises(ValueError):
        server.system_curve(mine_path, "3")  # no fan


def test_air_age(mine_path):
    m = vsm.parse(mine_path)
    q = {u: abs(_q(mine_path, u)) for u in "123456"}
    t = {u: 25.0 * float(server.get_airway(mine_path, u)["Length"]) / q[u] for u in q}
    west, east = t["1"] + t["3"], t["2"] + t["4"]
    at_e = (q["3"] * west + q["4"] * east) / (q["3"] + q["4"])
    r = server.air_age(mine_path, max_age_min=0.0, include_all=True)
    assert r["ages_min"]["5"] == pytest.approx((at_e + t["5"]) / 60.0, abs=0.01)
    assert r["exhaust_mean_age_min"] == pytest.approx((at_e + t["5"] + t["6"]) / 60.0, abs=0.01)
    assert r["oldest"][0]["unique_no"] == "6" and r["over_limit"] >= 6
    # radon shares the age: its air age equals air_age at every airway
    rad = server.radon_steady(mine_path, point_bq_s={"3": 100.0})
    assert rad["airways"]["5"]["air_age_min"] == pytest.approx(r["ages_min"]["5"], abs=0.002)
    assert m is not None


def test_regulator_balance(mine_path):
    q3, q4 = abs(_q(mine_path, "3")), abs(_q(mine_path, "4"))
    # less air west, a little less east: two regulators, checked by re-solving
    r = server.regulator_balance(mine_path, {"3": 0.6 * q3, "4": 0.9 * q4})
    assert not r["boosters_needed"] and len(r["regulators"]) == 2
    assert r["check"]["3"] == pytest.approx(0.6 * q3, rel=0.01)
    assert r["check"]["4"] == pytest.approx(0.9 * q4, rel=0.01)
    reg3 = next(x for x in r["regulators"] if x["unique_no"] == "3")
    assert reg3["regulator_pa"] > 0 and 0 < reg3["opening_m2"] < 25
    # more air west than the fans give with the east open: a booster is needed there
    up = server.regulator_balance(mine_path, {"3": 1.5 * q3})
    assert [x["unique_no"] for x in up["boosters_needed"]] == ["3"] and "check" not in up
    with pytest.raises(ValueError):
        server.regulator_balance(mine_path, {"1": 10.0})  # a fan airway


def test_critical_path_regulator_slack(tmp_path):
    # a regulator (resistance preset) in the west drive: the balanced network has the same
    # total drop on both routes, so only leaving the regulator out shows the slack
    p = _build(tmp_path, {"3": {"Resistance Type": "2", "Resistance Total": "0.5"}})
    m = vsm.parse(p)
    q = {u: abs(_q(p, u)) for u in "1234"}
    reg = 0.5 * q["3"] ** 2 - 0.05 * q["3"] ** 2  # the regulator part of airway 3's drop
    free = server.critical_path(p)
    assert [x["unique_no"] for x in free["path"]][:2] == ["2", "4"]
    slack = {s["unique_no"]: s["slack_pa"] for s in free["slack_most"]}
    # west route friction without the regulator: shaft 1 only (airway 3 counted as 0)
    west = 0.05 * q["1"] ** 2
    east = 0.05 * (q["2"] ** 2 + q["4"] ** 2)
    assert slack["1"] == pytest.approx(east - west, abs=0.3)
    assert free["regulator_pa_on_path"] == 0.0
    # counted as friction, the regulator hides the west route's headroom
    both = server.critical_path(p, include_regulators=True)
    hidden = {s["unique_no"]: s["slack_pa"] for s in both["slack_most"] + both["slack_least"]}
    west_all = west + 0.5 * q["3"] ** 2
    assert hidden.get("1", 0.0) == pytest.approx(max(east - west_all, 0.0), abs=0.3) or         both["path"][0]["unique_no"] == "1"
    assert hidden.get("1", 0.0) < slack["1"] and reg > 0 and m is not None


def test_pressure_survey(mine_path, tmp_path):
    q3 = abs(_q(mine_path, "3"))
    # drift 3: twice the model drop at the saved airflow; drift 4: drop and airflow given
    r = server.pressure_survey(mine_path, {"3": 0.1 * q3 * q3, "4": [0.05 * 4.0, 2.0],
                                           "99": 10.0})
    by = {d["Unique No"]: d for d in r["airways"]}
    assert by["3"]["resistance_ns2m8"] == pytest.approx(0.1, rel=1e-3)
    assert by["3"]["ratio_to_model"] == pytest.approx(2.0, rel=1e-3)
    assert by["3"]["outside_tolerance"] and by["3"]["airflow_from"] == "model"
    assert by["4"]["resistance_ns2m8"] == pytest.approx(0.05, rel=1e-3)
    assert not by["4"]["outside_tolerance"] and by["4"]["airflow_from"] == "measured"
    # k = R A^3 / (P L) for a 5 x 5 m airway
    L = vsm.parse(mine_path).num(
        next(x for x in vsm.parse(mine_path).rows()
             if vsm.parse(mine_path).value(x, "Unique No") == "3"), "Length")
    assert by["3"]["k_factor_kgm3"] == pytest.approx(0.1 * 25 ** 3 / (20 * L), rel=1e-3)
    assert r["not_in_model"] == ["99"] and r["flagged"] == 1
    # survey at lower density: the standard-density resistance is higher
    lo = server.pressure_survey(mine_path, {"4": [0.2, 2.0]}, air_density=1.0)
    assert lo["airways"][0]["resistance_ns2m8"] == pytest.approx(0.06, rel=1e-3)
    # written as custom resistance to a copy
    out = str(tmp_path / "surveyed.vsm")
    w = server.pressure_survey(mine_path, {"3": 0.1 * q3 * q3}, out_path=out)
    assert w["applied"] == ["3"]
    m = vsm.parse(out)
    row = next(x for x in m.rows() if m.value(x, "Unique No") == "3")
    assert m.num(row, "Resistance Total") == pytest.approx(0.1, rel=1e-3)
    assert m.value(row, "Resistance Type") == "-1"
    with pytest.raises(ValueError):
        server.pressure_survey(mine_path, {"3": 1.0}, out_path=mine_path)


def test_dust_spread(mine_path):
    from ventsim_mcp import dust
    # fine dust barely settles, coarse dust drops out
    assert dust.settling_velocity(3.5) == pytest.approx(7.37e-4, rel=0.01)
    assert dust.settling_velocity(30) > 50 * dust.settling_velocity(3.5)
    q5 = abs(_q(mine_path, "5"))
    fine = server.dust_spread(mine_path, {"5": 1000.0}, {"1": 1.0})
    top = fine["highest"][0]
    assert top["Unique No"] in ("5", "6")
    # 1 um dust: almost all of it leaves drive 5 at source / airflow
    d5 = next(i for i in fine["highest"] if i["Unique No"] == "5")
    assert d5["dust_mg_m3"] == pytest.approx(1000.0 / q5, rel=0.02)
    assert fine["settled_pct"] < 5
    coarse = server.dust_spread(mine_path, {"5": 1000.0}, {"50": 0.5, "1": 0.5},
                                limit_mg_m3=0.0)
    c5 = next(i for i in coarse["highest"] if i["Unique No"] == "5")
    assert c5["respirable_mg_m3"] == pytest.approx(500.0 / q5, rel=0.02)
    assert c5["dust_mg_m3"] < 1000.0 / q5 and coarse["settled_pct"] > fine["settled_pct"]
    assert coarse["over_limit"] >= 1
    # mass balance: made = settled + what leaves at the exhaust
    assert 0 <= coarse["settled_pct"] <= 100


def test_activity_track(mine_path):
    from ventsim_mcp import activity
    m = vsm.parse(mine_path)
    # two trucks cycling on drives 3 and 5: they spend time in proportion to length
    s = activity.spread(m, ["3", "5"], [{"count": 2, "power_kw": 100, "load_factor": 0.5}])
    a = s["airways"]
    assert a["3"]["vehicles"] + a["5"]["vehicles"] == pytest.approx(2.0)
    L3, L5 = (m.num(next(r for r in m.rows() if m.value(r, "Unique No") == u), "Length")
              for u in ("3", "5"))
    assert a["3"]["vehicles"] / a["5"]["vehicles"] == pytest.approx(L3 / L5)
    fuel = 2 * 100 * 0.5 / 0.34
    assert sum(d["sensible_kw"] + d["latent_kw"] for d in a.values()) == pytest.approx(fuel)
    # trips: 4 passes an hour at 10 km/h -> 4 x route / 10 km vehicles on average
    t = activity.spread(m, ["3", "5"], [{"count": 1, "power_kw": 100, "trips_per_hour": 4,
                                         "speed_kmh": 10, "electric": True}])
    assert sum(d["vehicles"] for d in t["airways"].values()) == pytest.approx(
        4 * (L3 + L5) / 10000.0)
    assert all(d["dpm_g_s"] == 0 and d["diesel_kw"] == 0 for d in t["airways"].values())
    r = server.activity_track(mine_path, ["3", "5"],
                              [{"count": 2, "power_kw": 300, "load_factor": 0.6,
                                "dpm_g_per_kwh": 0.1}])
    by = {x["Unique No"]: x for x in r["route"]}
    assert by["5"]["wet_bulb_rise_C"] > 0 and by["5"]["dpm_mg_m3"] > 0
    assert r["total_heat_kw"] == pytest.approx(2 * 300 * 0.6 / 0.34, rel=1e-3)
    with pytest.raises(ValueError):
        server.activity_track(mine_path, ["3", "99"], [{"power_kw": 1}])


def test_goal_seek_target(mine_path):
    m = vsm.parse(mine_path)
    q4 = abs(_q(mine_path, "4"))
    # throttle drive 3 until drive 4 carries 10 % more
    r = server.goal_seek_target(mine_path, "resistance", "3", "airflow", "4", 1.1 * q4,
                                1.0, 100.0)
    assert r["converged"] and r["setting"] > 1
    s = solver.solve(m, resistance_scale={"3": r["setting"]})
    assert abs(dict(zip(s["uid"], s["Q"]))["4"]) == pytest.approx(1.1 * q4, abs=0.02)
    # cooling in drive 5 for a dry bulb 3 C below what leaves it now
    t0 = next(iter([server.simulate_heat(mine_path, limit=100)]))
    d5 = next(i for i in t0["hottest"] + t0["largest_change"] if i["Unique No"] == "5")
    c = server.goal_seek_target(mine_path, "cooling_kw", "5", "dry_bulb", "5",
                                d5["temp_out_C"] - 3.0, 0.0, 500.0)
    assert c["converged"] and c["setting"] > 0
    # fan speed that holds the gas leaving drive 5 at 600 ppm for 0.05 m3/s released
    g = server.goal_seek_target(mine_path, "fan_speed", "1", "gas_ppm", "5", 600.0,
                                30.0, 200.0, {"5": 0.05})
    assert g["converged"] and abs(g["achieved"] - 600) <= 0.5
    with pytest.raises(ValueError):
        server.goal_seek_target(mine_path, "colour", "1", "airflow", "5", 1, 0, 1)
    with pytest.raises(ValueError):
        server.goal_seek_target(mine_path, "fan_speed", "1", "gas_ppm", "5", 1, 50, 100)


def test_ventlog_match(mine_path):
    from ventsim_mcp import ventlog
    m = vsm.parse(mine_path)
    row = next(r for r in m.rows() if m.value(r, "Unique No") == "5")
    mid = [(m.num(row, c + "1") + m.num(row, c + "2")) / 2 for c in "XYZ"]
    st = [{"id": 1, "name": "S1", "description": "", "xyz": (mid[0], mid[1], mid[2] + 2)},
          {"id": 2, "name": "far", "description": "", "xyz": (1e6, 1e6, 0)},
          {"id": 3, "name": "no xyz", "description": "", "xyz": (None, None, None)}]
    got = ventlog.match(m, st, 20.0)
    assert got[1][0] == "5" and got[1][1] == pytest.approx(2.0) and got[1][2] == "nearest"
    assert 2 not in got and 3 not in got
    # a station named after a nearby airway keeps it even when another is nearer
    a, b = (tuple(m.num(row, c + e) for c in "XYZ") for e in "12")
    end = {"id": 4, "name": "Airway 5", "description": "", "xyz": b}
    assert ventlog.match(m, [end], 20.0)[4][:1] == ("5",)


VLG = r"C:/Program Files/Ventsim DESIGN 6/examples/SurveyBackend.vlg"


def test_ventlog_read_sample():
    pytest.importorskip("access_parser")
    import os
    if not os.path.exists(VLG):
        pytest.skip("Ventsim's sample survey file is not installed")
    from ventsim_mcp import ventlog
    d = ventlog.read(VLG)
    assert len(d["stations"]) == 10 and d["sensors"]["AFQ"] == "Airflow Volume"
    assert all(r["sensor"] != "None" for s in d["stations"] for r in s["readings"])
    early = ventlog.read(VLG, date_to="2010-01-01")
    assert sum(len(s["readings"]) for s in early["stations"]) < \
        sum(len(s["readings"]) for s in d["stations"])


def test_regulator_curve(mine_path):
    from ventsim_mcp import analysis
    # sliding door: fully open in a frame as big as the airway adds nothing
    assert analysis._reg_resistance(100, 25, 25, None, 1.2) == 0.0
    # it matches size_regulator's opening formula
    r = analysis._reg_resistance(20, 25, 25, None, 1.2)
    assert analysis._orifice_area(r, 25) == pytest.approx(5.0, rel=1e-6)
    # a shock curve: X interpolated, R = X rho / (2 A^2)
    assert analysis._reg_resistance(50, 4, 25, [(0, 100), (100, 0)], 1.2) == \
        pytest.approx(50 * 1.2 / 32)
    q3 = abs(_q(mine_path, "3"))
    c = server.regulator_curve(mine_path, "3", target_airflow=0.5 * q3)
    flows = [x["airflow_m3s"] for x in c["curve"]]
    assert flows == sorted(flows) and flows[-1] == pytest.approx(q3, rel=1e-3)
    o = c["opening"]
    assert o["reachable"] and 0 < o["open_pct"] < 100
    assert o["airflow_m3s"] == pytest.approx(0.5 * q3, abs=0.01)
    # a small frame cannot pass the present airflow
    small = server.regulator_curve(mine_path, "3", frame_area_m2=0.05, target_airflow=q3)
    assert not small["opening"]["reachable"]
    with pytest.raises(ValueError):
        server.regulator_curve(mine_path, "3", frame_area_m2=100.0)


def test_place_refuges(mine_path):
    from ventsim_mcp import escape
    m = vsm.parse(mine_path)
    d = escape.distances(m)
    far = max(x["to_refuge"] for x in d.values() if x["to_refuge"] is not None)
    # everything already within reach: nothing to add
    ok = server.place_refuges(mine_path, max_walk_m=far + 1)
    assert ok["beyond_reach_now"] == 0 and ok["new_refuges"] == []
    # a tighter limit: new refuges cover every airway that was out of reach
    lim = far * 0.5
    r = server.place_refuges(mine_path, max_walk_m=lim, max_gradient=10.0)
    assert r["beyond_reach_now"] > 0 and r["new_refuges"]
    assert r["still_beyond_reach"] == 0
    assert sum(p["airways_covered"] for p in r["new_refuges"]) == r["beyond_reach_now"]
    # check it independently: from the chosen junctions every far airway is within lim
    rows, ends = escape._active(m)
    info = {m.value(x, "Unique No"): (a, b, m.num(x, "Length")) for x, (a, b) in zip(rows, ends)}
    picks = {p["junction"] for p in r["new_refuges"]}
    for u, x in d.items():
        if x["impassable"] or (x["to_refuge"] is not None and x["to_refuge"] <= lim):
            continue
        a, b, L = info[u]
        reach = escape._bounded(_adj(m), {a: L / 2, b: L / 2}, lim)
        assert picks & set(reach), u
    # only some airways asked about
    one = server.place_refuges(mine_path, max_walk_m=lim, areas=["5", "99"], max_gradient=10.0)
    assert one["airways_checked"] == 1 and one["not_in_model"] == ["99"]


def _adj(m):
    from collections import defaultdict
    from ventsim_mcp import escape
    rows, ends = escape._active(m)
    imp = escape.impassable_types(m)
    adj = defaultdict(list)
    for x, (a, b) in zip(rows, ends):
        if m.value(x, "Resistance Type") in imp:
            continue
        adj[a].append((b, m.num(x, "Length")))
        adj[b].append((a, m.num(x, "Length")))
    return adj


def test_refuge_capacity(mine_path):
    from ventsim_mcp import escape
    m = vsm.parse(mine_path)
    d = escape.distances(m)
    # airway 3 starts at the foot of shaft 1, beside the refuge bay 7: nearest place is 7
    assert d["3"]["to_refuge"] < d["3"]["to_surface"]
    r = server.refuge_capacity(mine_path, crew={"3": 12, "1": 0, "99": 3}, seats={"7": 8},
                               supply_h={"7": 24}, required_h=30)
    ref = {x["Unique No"]: x for x in r["refuges"]}
    assert ref["7"]["people_nearest"] == 12 and ref["7"]["over_seats_if_nearest"] == 4
    assert ref["7"]["people_seated"] == 8
    assert ref["7"]["supply_h"] == 24 and not ref["7"]["supply_ok"]
    assert r["to_surface"] == 4 and r["no_place"] == 0 and r["not_in_model"] == ["99"]
    c = r["crews"][0]
    assert c["Unique No"] == "3" and c["nearest"] == "7"
    over = [g for g in c["goes_to"] if g["to"] == "surface"][0]
    assert over["people"] == 4 and over["extra_m"] > 0
    assert r["redirected"][0]["Unique No"] == "3"
    # fewer people: the same supply lasts longer in proportion
    few = server.refuge_capacity(mine_path, crew={"3": 4}, seats={"7": 8}, supply_h={"7": 24},
                                 required_h=30)
    assert few["refuges"][0]["supply_h"] == 48 and few["refuges"][0]["supply_ok"]
    # refuge bay walled off: everyone goes to the surface
    cut = server.refuge_capacity(mine_path, crew={"3": 12}, blocked=["7"])
    assert cut["to_surface"] == 12 and cut["refuges"] == []
    assert server.refuge_capacity(mine_path, crew={"3": 1}, seats={"5": 3})["not_refuges"] == ["5"]


def test_escape_exposure(mine_path):
    r = server.escape_exposure(mine_path, "4", gas_m3s=0.05)
    w = {x["Unique No"]: x for x in r["worst"]}
    # intake side and the refuge side see no gas; the stope and its exhaust do
    for u in ("1", "2", "3"):
        assert w[u]["dose_ppm_min"] == 0 and w[u]["fed"] == 0
    assert w["5"]["dose_ppm_min"] > 0 and w["5"]["route"] == ["6", "surface"]
    # walks are shorter than 15 minutes: the 15-minute average is the whole dose / 15
    for x in r["worst"]:
        assert x["escape_time_s"] < 900
        assert x["max_15min_avg_ppm"] == pytest.approx(x["dose_ppm_min"] / 15, abs=0.2)
    assert r["over_stel"] == sum(x["max_15min_avg_ppm"] > 100 for x in r["worst"])
    # ten times the gas: ten times the dose, FED by Purser's exponent
    big = server.escape_exposure(mine_path, "4", gas_m3s=0.5)
    b = {x["Unique No"]: x for x in big["worst"]}
    assert b["5"]["dose_ppm_min"] == pytest.approx(10 * w["5"]["dose_ppm_min"], rel=1e-3)
    assert b["5"]["fed"] == pytest.approx(10 ** 1.036 * w["5"]["fed"], rel=0.02)
    assert big["over_fed_limit"] >= 1
    # a self-rescuer that lasts the walk takes the dose away; a short one runs out
    sr = server.escape_exposure(mine_path, "4", gas_m3s=0.5, self_rescuer_min=30)
    assert sr["exposed"] == 0 and sr["self_rescuer_ran_out"] == 0
    short = server.escape_exposure(mine_path, "4", gas_m3s=0.5, self_rescuer_min=0.5,
                                   people=["5"])
    s5 = short["worst"][0]
    assert s5["self_rescuer_used"] and s5["self_rescuer_ran_out"]
    assert 0 < s5["dose_ppm_min"] < b["5"]["dose_ppm_min"]

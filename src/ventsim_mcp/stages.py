"""Life-of-mine stages: solve every stage from its inputs and compare them (issue #102)."""
from __future__ import annotations

import copy
from collections import defaultdict

from . import solver, vsm


def stage_view(model: vsm.Model, stage: int) -> vsm.Model:
    """A view of the model that simulates 'stage' (shares the lines)."""
    view = copy.copy(model)
    view.__dict__ = dict(model.__dict__)
    view.__dict__["_active_stage"] = int(stage)
    return view


def present_stages(model: vsm.Model) -> list[int]:
    return sorted({k for b in vsm._stage_bits(model) for k in range(31) if b >> k & 1})


def _intake(s: dict) -> float:
    """Air entering the network at loose ends (portals, open surface connections)."""
    deg: dict[int, int] = defaultdict(int)
    for b in s["branches"]:
        deg[b[0]] += 1
        deg[b[1]] += 1
    total = 0.0
    for b, q in zip(s["branches"], s["Q"]):
        q = float(q)
        if q > 0 and deg[b[0]] == 1:
            total += q
        elif q < 0 and deg[b[1]] == 1:
            total -= q
    return total


def _fan_status(curve: dict | None, qr: float) -> str:
    if curve is None:
        return "no_curve"
    raw = curve["raw"]
    qmin, qmax = raw[0][0], raw[-1][0]
    peak = max(raw, key=lambda t: t[1])[0]
    if qr < 1e-6:
        return "no_flow"
    if peak > qmin and qr < peak:
        return "stall_region"
    if qr > qmax * 1.001:
        return "beyond_curve"
    if qr < qmin * 0.999:
        return "below_curve"
    if peak > qmin and qr < peak * 1.1:
        return "near_stall"
    return "ok"


def _power(m: vsm.Model, r: list[str], fn, n: float, q: float) -> float:
    """Shaft power (kW) at airflow q: Ventsim's saved 'Fan Power' scaled by the change of air
    power (airflow x curve pressure) from the saved duty point, efficiency held. Without a
    usable saved duty point: airflow x curve pressure / 65 %."""
    q_s, kw_s = abs(m.num(r, "Quantity")), m.num(r, "Fan Power")
    p_new = max(fn(q / n)[0], 0.0) if fn else 0.0
    p_s = max(fn(q_s / n)[0], 0.0) if fn else 0.0
    if kw_s > 0 and q_s > 1e-3 and p_s > 0:
        return kw_s * (q * p_new) / (q_s * p_s)
    return q * p_new / 0.65 / 1000.0


def _one(m: vsm.Model, compressible: bool) -> dict:
    s = solver.simulate(m, compressible=compressible)
    flows = {u: float(q) for u, q in zip(s["uid"], s["Q"])}
    curves = solver._curve(m)
    names = vsm.fan_types(m)
    fans, power = [], 0.0
    for b, q in zip(s["branches"], s["Q"]):
        r = b[8]
        if r is None:
            continue
        ft = m.value(r, "Fan Type")
        if ft in ("", "0") or b[3] is None:
            continue  # no fan, or switched off
        uid, n = b[5], b[4]
        speed = m.num(r, "Fan Speed", 100.0) or 100.0
        q = abs(float(q))
        qr = q / n / (speed / 100.0)
        qf = m.num(r, "QuantityFix")
        status = "fixed_flow" if qf and abs(abs(qf) - q) <= 0.001 * abs(qf) else _fan_status(curves.get(ft), qr)
        kw = _power(m, r, b[3], n, q)
        power += kw
        fans.append({"Unique No": uid, "Branch Name": m.value(r, "Branch Name"),
                     "Fan Name": names.get(ft, ft), "fans": int(n), "speed_pct": round(speed, 1),
                     "airflow_m3s": round(q, 2), "power_kw": round(kw, 1), "status": status,
                     "_saved": (abs(m.num(r, "Quantity")), m.num(r, "Fan Power"))})
    return {"airways": len(s["uid"]), "converged": bool(s["residual"] < 0.05),
            "residual_m3s": round(float(s["residual"]), 4),
            "intake_m3s": round(_intake(s), 2), "fan_power_kw": round(power, 1),
            "fans": fans, "flows": flows}


def compare(model: vsm.Model, required_airflow: dict[str, float] | None = None,
            stages: list[int] | None = None, price_per_kwh: float | None = None,
            hours_per_year: float = 8760.0, compressible: bool = False,
            reversal_min_m3s: float = 1.0) -> dict:
    """Solve each stage from its inputs and compare intake airflow, fan duty and power.

    required_airflow: {stage: m3/s} total intake each stage needs (e.g. from
    airflow_requirement); a stage whose intake falls below it is flagged 'short'.
    Airways in two consecutive stages whose airflow reverses (both beyond
    reversal_min_m3s) are counted; a reversal between plan periods is worth a look."""
    have = present_stages(model)
    if not have:
        raise ValueError("the model has no stages")
    todo = sorted({int(k) for k in stages}) if stages else have
    missing = [k for k in todo if k not in have]
    if missing:
        raise ValueError(f"stages {missing} not in the model (stages: {have})")
    req = {int(k): float(v) for k, v in (required_airflow or {}).items()}
    saved = vsm.active_stage(model)
    out, prev = [], None
    for k in todo:
        m = stage_view(model, k)
        r = _one(m, compressible)
        flags = []
        if not r["converged"]:
            flags.append("not_converged")
        bad = [f for f in r["fans"] if f["status"] in ("stall_region", "beyond_curve", "below_curve", "no_flow")]
        if bad:
            flags.append("fans_off_curve")
        if not r["fans"]:
            flags.append("no_running_fans")
        d = {"stage": k, "name": vsm.stage_name(model, k), "airways": r["airways"],
             "converged": r["converged"], "residual_m3s": r["residual_m3s"],
             "intake_m3s": r["intake_m3s"], "fan_power_kw": r["fan_power_kw"],
             "kw_per_m3s": round(r["fan_power_kw"] / r["intake_m3s"], 3) if r["intake_m3s"] > 0 else None,
             "fans": r["fans"]}
        if k in req:
            d["required_m3s"] = req[k]
            d["margin_m3s"] = round(r["intake_m3s"] - req[k], 2)
            if r["intake_m3s"] < req[k]:
                flags.append("short")
        if price_per_kwh is not None:
            d["energy_cost_per_year"] = round(r["fan_power_kw"] * hours_per_year * price_per_kwh, 0)
        for f in r["fans"]:
            q_s, kw_s = f.pop("_saved")
            if k == saved:
                f["saved_airflow_m3s"], f["saved_power_kw"] = round(q_s, 2), round(kw_s, 1)
        if k == saved:
            d["saved_fan_power_kw"] = round(sum(f.get("saved_power_kw", 0.0) for f in r["fans"]), 1)
            ref = [abs(m.num(row, "Quantity")) for row, a in zip(m.rows(), vsm.active_mask(m)) if a]
            uids = [m.value(row, "Unique No") for row, a in zip(m.rows(), vsm.active_mask(m)) if a]
            tot = sum(ref)
            if tot:
                err = sum(abs(abs(r["flows"].get(u, 0.0)) - q) for u, q in zip(uids, ref)) / tot
                d["vs_saved_error"] = round(err, 4)
        if prev is not None:
            common = r["flows"].keys() & prev[1].keys()
            rev = [u for u in common if r["flows"][u] * prev[1][u] < 0
                   and min(abs(r["flows"][u]), abs(prev[1][u])) >= reversal_min_m3s]
            d["vs_previous"] = {"stage": prev[0],
                                "delta_intake_m3s": round(r["intake_m3s"] - prev[2]["intake_m3s"], 2),
                                "delta_power_kw": round(r["fan_power_kw"] - prev[2]["fan_power_kw"], 1),
                                "airways_added": len(r["flows"].keys() - prev[1].keys()),
                                "airways_removed": len(prev[1].keys() - r["flows"].keys()),
                                "reversed_airflow": len(rev), "reversed_examples": sorted(rev, key=int)[:10]}
        d["flags"] = flags
        out.append(d)
        prev = (k, r["flows"], d)
    peak = max(out, key=lambda d: d["fan_power_kw"])
    res = {"saved_results_stage": saved, "stages": out,
           "peak_power_stage": peak["stage"], "peak_power_kw": peak["fan_power_kw"],
           "flagged": [{"stage": d["stage"], "flags": d["flags"]} for d in out if d["flags"]],
           "note": "Airflow solved from each stage's inputs (simulate_airflow); heat and natural "
                   "ventilation not modelled. Fan power: Ventsim's saved power scaled by airflow x "
                   "curve pressure, efficiency held."}
    return res

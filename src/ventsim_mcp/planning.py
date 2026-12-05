"""Ventilation planning: airflow requirement build-up, methane dilution and layering,
ventilation on demand schedules and leakage across stoppings.

The default factors are common practice values, not a particular regulation: pass the ones
your regulator or company standard sets.
"""
from __future__ import annotations

import math

from . import escape, optimize, solver, thermo, vsm

DEFAULT_FACTORS = {
    "air_per_diesel_kw_m3s": 0.06,  # m3/s per kW of rated diesel power
    "air_per_person_m3s": 0.1,  # 6 m3/min per person
    "min_velocity_ms": 0.25,
    "co_limit_ppm": 25.0,  # re-entry limit after blasting
    "fume_m3_per_kg": 0.02,  # m3 of CO per kg of explosive (product data sheet)
    "methane_limit_pct": 1.0,
    "leakage_allowance_pct": 0.0,  # added on top of the governing requirement
}

AREA_KEYS = {"name", "airways", "diesel_kw", "utilisation", "people", "explosive_kg",
             "heading_volume_m3", "re_entry_min", "gas_m3s", "gas_limit_pct", "min_velocity_ms",
             "extra_m3s", "area_m2"}


def _rows(model: vsm.Model) -> dict[str, list[str]]:
    return {model.value(r, "Unique No"): r for r in model.rows()}


def area_requirement(area: dict, F: dict, airway_area_m2: float | None = None) -> dict:
    """Airflow each criterion needs for one working area, and the governing one."""
    crit = {}
    kw = float(area.get("diesel_kw") or 0.0) * float(area.get("utilisation", 1.0))
    if kw > 0:
        crit["diesel"] = kw * F["air_per_diesel_kw_m3s"]
    n = float(area.get("people") or 0.0)
    if n > 0:
        crit["people"] = n * F["air_per_person_m3s"]
    kg = float(area.get("explosive_kg") or 0.0)
    if kg > 0:
        V = float(area.get("heading_volume_m3") or 0.0)
        t = float(area.get("re_entry_min") or 30.0) * 60.0
        if V <= 0:
            raise ValueError(f"area {area.get('name')!r}: explosive_kg needs heading_volume_m3")
        c0 = kg * F["fume_m3_per_kg"] / V
        lim = F["co_limit_ppm"] * 1e-6
        # well-mixed heading purged by fresh air: c(t) = c0 exp(-Q t / V)
        crit["blasting"] = V / t * math.log(c0 / lim) if c0 > lim else 0.0
    g = float(area.get("gas_m3s") or 0.0)
    if g > 0:
        lim = float(area.get("gas_limit_pct") or F["methane_limit_pct"]) / 100.0
        crit["gas_dilution"] = g / lim
    vmin = area.get("min_velocity_ms", F["min_velocity_ms"])
    a = area.get("area_m2") or airway_area_m2
    if vmin and a:
        crit["min_velocity"] = float(vmin) * float(a)
    if area.get("extra_m3s"):
        crit["extra"] = float(area["extra_m3s"])
    if not crit:
        raise ValueError(f"area {area.get('name')!r}: nothing to size it by")
    gov = max(crit, key=crit.get)
    total = crit[gov] * (1 + F["leakage_allowance_pct"] / 100.0)
    return {"criteria_m3s": {k: round(v, 2) for k, v in crit.items()}, "governing": gov,
            "required_m3s": round(total, 2)}


def airflow_requirement(model: vsm.Model, areas: list[dict] | None = None,
                        factors: dict | None = None, flow: dict[str, float] | None = None) -> dict:
    """Required airflow per working area against the airflow the model gives it (largest
    airflow among the area's airways). Without ``areas`` every airway with diesel power in
    the model ('dieselkw') is an area."""
    F = dict(DEFAULT_FACTORS)
    for k, v in (factors or {}).items():
        if k not in F:
            raise ValueError(f"unknown factor {k!r}; known: {sorted(F)}")
        F[k] = float(v)
    rows = _rows(model)
    mask = dict(zip((model.value(r, "Unique No") for r in model.rows()), vsm.active_mask(model)))
    if not areas:
        areas = [{"name": model.value(r, "Branch Name") or f"airway {u}", "airways": [u],
                  "diesel_kw": model.num(r, "dieselkw")}
                 for u, r in rows.items() if model.num(r, "dieselkw") > 0 and mask.get(u)]
        if not areas:
            raise ValueError("no areas given and no airway in the model has diesel power")
    out, short = [], 0
    for a in areas:
        unknown = set(a) - AREA_KEYS
        if unknown:
            raise ValueError(f"unknown area key(s) {sorted(unknown)}; known: {sorted(AREA_KEYS)}")
        uids = [str(u) for u in a.get("airways") or []]
        if not uids:
            raise ValueError(f"area {a.get('name')!r}: give its airways (Unique No)")
        for u in uids:
            if u not in rows or not mask.get(u):
                raise ValueError(f"airway {u} not in the simulated stage")
        def q(u):
            return abs(flow[u]) if flow is not None and u in flow else abs(model.num(rows[u], "Quantity"))
        main = max(uids, key=q)
        req = area_requirement(a, F, model.num(rows[main], "Area") or None)
        have = q(main)
        ok = have >= req["required_m3s"] - 1e-9
        short += not ok
        out.append({"name": a.get("name") or f"airway {main}", "airway": main, **req,
                    "available_m3s": round(have, 2),
                    "surplus_m3s": round(have - req["required_m3s"], 2), "ok": ok})
    out.sort(key=lambda x: x["surplus_m3s"])
    total_req = sum(x["required_m3s"] for x in out)
    return {"factors": F, "areas": len(out), "areas_short": short,
            "total_required_m3s": round(total_req, 2),
            "total_intake_m3s": round(intake(model, flow), 2),
            "items": out,
            "note": ("areas in series share their air: the total required is an upper bound when "
                     "one area's return feeds another. Factors are common practice, not a regulation.")}


def intake(model: vsm.Model, flow: dict[str, float] | None = None) -> float:
    """Air entering the network at surface connections (m3/s)."""
    mask = vsm.active_mask(model)
    rows = [r for r, k in zip(model.rows(), mask) if k]
    ends = [e for e, k in zip(vsm.node_ids(model), mask) if k]
    opens = escape.open_nodes(model, rows, ends)
    tot = 0.0
    for r, (a, b) in zip(rows, ends):
        u = model.value(r, "Unique No")
        q = flow[u] if flow is not None and u in flow else model.num(r, "Quantity")
        if a in opens and q > 0:
            tot += q
        if b in opens and q < 0:
            tot += -q
    return tot


# ---- methane -----------------------------------------------------------------------
METHANE_BUOYANCY = 0.445  # (rho_air - rho_CH4) / rho_air


def layering_number(velocity_ms: float, gas_m3s: float, width_m: float) -> float:
    """Bakke & Leach layering number LN = U / (g * (drho/rho) * q / W)^(1/3)."""
    if gas_m3s <= 0 or width_m <= 0:
        return math.inf
    return velocity_ms / (9.81 * METHANE_BUOYANCY * gas_m3s / width_m) ** (1 / 3)


def methane_check(model: vsm.Model, emissions: dict[str, float], limit_pct: float = 1.0,
                  background_pct: float = 0.0, min_layering: float = 5.0,
                  flow: dict[str, float] | None = None, limit: int = 30) -> dict:
    """Steady methane concentration from emissions ({Unique No: m3/s of CH4}), mixed at
    junctions; airways above ``limit_pct``; at each emitting airway the airflow that keeps
    its outlet at the limit and the layering number (layering risk below ``min_layering``)."""
    if not emissions:
        raise ValueError("give emissions {Unique No: m3/s of CH4}")
    rows = _rows(model)
    src = {str(k): float(v) for k, v in emissions.items()}
    c = thermo.concentrations(model, src, flow)
    miss = [u for u in src if u not in c]
    if miss:
        raise ValueError(f"airways not in the simulated stage: {miss}")
    bg = background_pct / 100.0
    lim = limit_pct / 100.0
    over = sorted(({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                    "ch4_pct": round(100 * (d["c_out"] + bg), 3), "airflow_m3s": round(d["airflow"], 2)}
                   for u, d in c.items() if d["c_out"] + bg > lim),
                  key=lambda i: -i["ch4_pct"])
    sources = []
    for u, g in src.items():
        r, d = rows[u], c[u]
        room = lim - bg - d["c_in"]
        need = g / room if room > 0 else None
        a, w = model.num(r, "Area"), model.num(r, "Width")
        v = d["airflow"] / a if a > 0 else 0.0
        ln = layering_number(v, g, w)
        sources.append({"Unique No": u, "Branch Name": model.value(r, "Branch Name"),
                        "emission_m3s": g, "airflow_m3s": round(d["airflow"], 2),
                        "ch4_in_pct": round(100 * (d["c_in"] + bg), 3),
                        "ch4_out_pct": round(100 * (d["c_out"] + bg), 3),
                        "required_airflow_m3s": None if need is None else round(need, 2),
                        "velocity_ms": round(v, 2),
                        "layering_number": None if ln == math.inf else round(ln, 2),
                        "layering_risk": ln < min_layering})
    return {"limit_pct": limit_pct, "background_pct": background_pct,
            "max_ch4_pct": round(100 * (max(d["c_out"] for d in c.values()) + bg), 3),
            "airways_over_limit": len(over), "over_limit": over[:limit], "sources": sources,
            "note": ("fully mixed at junctions; layering number after Bakke & Leach (LN < 5 "
                     "commonly taken as a layering risk, < 2.5 as layering). Required airflow "
                     "keeps the source airway's outlet at the limit with its present inlet air.")}


# ---- ventilation on demand ----------------------------------------------------------

def vod_schedule(model: vsm.Model, periods: list[dict], price_per_kwh: float,
                 fans: list[str] | None = None, min_speed: float = 50.0, max_speed: float = 100.0,
                 step: float = 5.0, compressible: bool = False) -> dict:
    """Fan speeds per period of the day or year (``periods``: [{"name", "hours_per_year",
    "min_flow": {Unique No: m3/s}}]) at the lowest fan power that still meets that period's
    airflow, and the energy and cost against running the saved speeds all the time."""
    if not periods:
        raise ValueError("give at least one period")
    out, e_vod, e_base, base_kw = [], 0.0, 0.0, None
    for p in periods:
        h = float(p.get("hours_per_year") or 0.0)
        if h <= 0:
            raise ValueError(f"period {p.get('name')!r} needs hours_per_year > 0")
        mf = {str(k): float(v) for k, v in (p.get("min_flow") or {}).items()}
        if not mf:
            raise ValueError(f"period {p.get('name')!r} needs min_flow")
        r = optimize.optimize_fans(model, fans, None, min_speed, max_speed, step,
                                   min_flow=mf, compressible=compressible)
        base_kw = r["baseline_power_kW"]
        best = r["best"]
        kw = best["power_kW"] if best else base_kw
        e_vod += kw * h
        e_base += base_kw * h
        out.append({"name": p.get("name"), "hours_per_year": h, "min_flow": mf,
                    "feasible": best is not None,
                    "speeds_pct": best["speeds_pct"] if best else None,
                    "power_kW": round(kw, 1), "energy_MWh": round(kw * h / 1000, 1),
                    "cost": round(kw * h * price_per_kwh, 0)})
    return {"periods": out, "baseline_power_kW": base_kw,
            "energy_MWh": round(e_vod / 1000, 1), "baseline_energy_MWh": round(e_base / 1000, 1),
            "cost": round(e_vod * price_per_kwh, 0), "baseline_cost": round(e_base * price_per_kwh, 0),
            "saving_pct": round(100 * (1 - e_vod / e_base), 1) if e_base else None,
            "note": ("fan power from the fan curves (affinity laws, saved efficiency) at each period's "
                     "speeds; infeasible periods are costed at the saved speeds. Velocity limits as in "
                     "optimize_fans_tool. Check the speeds in Ventsim.")}


# ---- leakage across stoppings -------------------------------------------------------
STOPPING_QUALITY = {  # Ns2/m8, indicative leakage resistance of one stopping
    "sealed": 2000.0, "good": 500.0, "average": 100.0, "poor": 20.0, "brattice": 2.0,
}


def stoppings(model: vsm.Model) -> list[str]:
    """Closed airways of the simulated stage (resistance type 1, or no saved flow with a
    pressure across)."""
    out = []
    for r, k in zip(model.rows(), vsm.active_mask(model)):
        if not k:
            continue
        q = model.num(r, "Quantity")
        dp = model.num(r, "Pressure From") - model.num(r, "Pressure To")
        if model.value(r, "Resistance Type") == "1" or (abs(q) < 1e-6 and abs(dp) > 0.01):
            out.append(model.value(r, "Unique No"))
    return out


def stopping_leakage(model: vsm.Model, quality: str = "average",
                     resistance: dict[str, float] | None = None, only: list[str] | None = None,
                     watch: list[str] | None = None, limit: int = 30) -> dict:
    """Leakage through closed airways (stoppings, doors) when they leak like the ``quality``
    class (or their own ``resistance`` in Ns2/m8): airflow through each, total leakage and
    the airways that lose air because of it."""
    if quality not in STOPPING_QUALITY:
        raise ValueError(f"quality must be one of {sorted(STOPPING_QUALITY)}")
    st = [str(u) for u in only] if only else stoppings(model)
    allst = set(stoppings(model))
    bad = [u for u in st if u not in allst]
    if bad:
        raise ValueError(f"not a closed airway of the simulated stage: {bad}")
    if not st:
        return {"stoppings": 0, "note": "no closed airways in the simulated stage"}
    res = {str(k): float(v) for k, v in (resistance or {}).items()}
    rows = _rows(model)
    scale = {}
    for u in st:
        R = res.get(u, STOPPING_QUALITY[quality])
        R0 = max(model.num(rows[u], "Resistance Total"), 1e-7)
        scale[u] = R / R0
    base = solver.solve(model)
    mod = solver.solve(model, resistance_scale=scale)
    q0 = dict(zip(base["uid"], map(float, base["Q"])))
    q1 = dict(zip(mod["uid"], map(float, mod["Q"])))
    leaks = sorted(({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                     "resistance_ns2m8": round(scale[u] * max(model.num(rows[u], "Resistance Total"), 1e-7), 1),
                     "leakage_m3s": round(abs(q1[u]), 2),
                     "pressure_pa": round(scale[u] * max(model.num(rows[u], "Resistance Total"), 1e-7)
                                          * q1[u] ** 2, 1)} for u in st),
                   key=lambda i: -i["leakage_m3s"])
    total = sum(i["leakage_m3s"] for i in leaks)
    losses = sorted(({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                      "before_m3s": round(abs(q0[u]), 2), "after_m3s": round(abs(q1[u]), 2),
                      "change_m3s": round(abs(q1[u]) - abs(q0[u]), 2)}
                     for u in q0 if u not in scale and abs(abs(q1[u]) - abs(q0[u])) > 0.01),
                    key=lambda i: i["change_m3s"])
    w = [{"Unique No": u, "before_m3s": round(abs(q0[u]), 2), "after_m3s": round(abs(q1[u]), 2)}
         for u in (watch or []) if u in q0]
    fan_q = sum(abs(q1[u]) for u in q1 if model.value(rows[u], "Fan Type") not in ("", "0"))
    return {"stoppings": len(st), "quality": quality, "total_leakage_m3s": round(total, 2),
            "leakage_pct_of_fan_airflow": round(100 * total / fan_q, 1) if fan_q else None,
            "converged": mod["residual"] < 0.05, "leaks": leaks[:limit],
            "largest_losses": losses[:limit], "watched": w,
            "note": ("experimental: stopping resistances are indicative classes; calibrate with "
                     "measured pressure and leakage (calibrate_airflow) where you can. Fans stay on "
                     "their curves (what_if solver).")}

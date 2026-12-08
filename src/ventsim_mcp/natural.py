"""Airflow and heat solved together: natural ventilation follows the air temperature
(experimental).

The what_if solver keeps each airway's natural ventilation pressure (NVP) as saved. Here a
heat change (new heat sources, a fire, cooling, another airflow) changes the air density
in every airway, and with it the NVP by g * (z1 - z2) * (rho_new - rho_base); the airflow
is re-solved with that change, the temperatures again, until the airflow settles. Ventsim's
saved NVP fits g * dz * (rho - rho_ref) with a reference density per model; the reference
cancels around any closed loop, so only the change is applied. Density: p / (287.05 T) at
the airway's mean temperature, moisture ignored (under 1 % at mine humidities)."""
from __future__ import annotations

from . import solver, thermo, vsm

G = 9.81


def _density(model: vsm.Model, rows: dict, temps: dict) -> dict[str, float]:
    out = {}
    for uid, d in temps.items():
        r = rows[uid]
        p = 0.5 * (model.num(r, "p air In") + model.num(r, "p air out")) or 101325.0
        if p < 5e4:
            p = 101325.0
        t = 0.5 * (d["t_in"] + d["t_out"]) + 273.15
        out[uid] = p / (287.05 * t)
    return out


def _nvp_change(rho, rho0, dz, flow, still_flow):
    out = {}
    for u in rho:
        if abs(dz[u]) <= 1e-6:
            continue
        w = min(abs(flow.get(u, 0.0)) / still_flow, 1.0) if still_flow > 0 else 1.0
        out[u] = w * G * dz[u] * (rho[u] - rho0[u])
    return out


def heat_coupled(model: vsm.Model, extra_heat_kw: dict[str, float] | None = None,
                 resistance_scale: dict[str, float] | None = None,
                 fans_off: set[str] | None = None, fan_speed: dict[str, float] | None = None,
                 surface_temp: float | None = None, rounds: int = 40, tol_rel: float = 1e-3,
                 relax: float = 0.3, tail: int = 6, still_flow: float = 0.5) -> dict:
    """Picard iteration flow -> temperatures -> NVP -> flow with under-relaxed airflow.
    Airways whose flow keeps swinging (buoyancy against a weak airflow can be bistable)
    are reported as unsettled; the result is the mean of the last ``tail`` iterates.

    An airway carrying less than ``still_flow`` m3/s gets its NVP change scaled down by
    |q| / still_flow: nearly still air is not heated along the airway in one direction, and
    without this a deep airway near zero flow flips its temperature, and its NVP, every
    time its flow changes sign, so the iteration never settles."""
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    dz = {u: model.num(r, "Z1") - model.num(r, "Z2") for u, r in rows.items()}
    rho0 = _density(model, rows, thermo.temperatures(model, None, None, None))
    kw = dict(resistance_scale=resistance_scale or {}, fans_off=fans_off or set(),
              fan_speed=fan_speed or {})
    s = solver.solve(model, **kw)
    flow = {u: float(q) for u, q in zip(s["uid"], s["Q"])}
    flow_frozen = dict(flow)
    hist: list[dict[str, float]] = []
    delta: dict[str, float] = {}
    change, it = float("inf"), 0
    step = relax
    for it in range(1, rounds + 1):
        t = thermo.temperatures(model, flow, extra_heat_kw, surface_temp)
        rho = _density(model, rows, t)
        delta = _nvp_change(rho, rho0, dz, flow, still_flow)
        s = solver.solve(model, nvp_delta=delta, **kw)
        new = {u: float(q) for u, q in zip(s["uid"], s["Q"])}
        tot = sum(abs(q) for q in new.values()) or 1.0
        prev_change, change = change, sum(abs(new[u] - flow[u]) for u in new) / tot
        if change > 0.9 * prev_change:  # not shrinking: oscillating, take smaller steps
            step = max(step * 0.5, 0.02)
        flow = {u: (1 - step) * flow[u] + step * new[u] for u in new}
        hist.append(flow)
        if change < tol_rel:
            break
    last = hist[-tail:] if hist else [flow]
    mean = {u: sum(h[u] for h in last) / len(last) for u in flow}
    swing = {u: max(h[u] for h in last) - min(h[u] for h in last) for u in flow}
    unsettled = sorted((u for u, w in swing.items() if w > max(0.05, 0.02 * abs(mean[u]))),
                       key=lambda u: -swing[u])
    temps = thermo.temperatures(model, mean, extra_heat_kw, surface_temp)
    rho = _density(model, rows, temps)
    delta = _nvp_change(rho, rho0, dz, mean, still_flow)
    return {"flow": mean, "flow_frozen_nvp": flow_frozen, "nvp_delta": delta,
            "temperatures": temps, "iterations": it, "converged": change < tol_rel,
            "last_change_rel": change, "unsettled": unsettled, "swing": swing}


def summarise(model: vsm.Model, res: dict, limit: int = 30) -> dict:
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    items, reversed_ = [], []
    for u, q in res["flow"].items():
        q0 = model.num(rows[u], "Quantity")
        qf = res["flow_frozen_nvp"][u]
        d = {"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
             "saved_m3s": round(q0, 3), "frozen_nvp_m3s": round(qf, 3),
             "coupled_m3s": round(q, 3), "nvp_change_pa": round(res["nvp_delta"].get(u, 0.0), 2),
             "temp_out_C": round(res["temperatures"][u]["t_out"], 2)}
        items.append(d)
        if abs(q0) > 0.1 and abs(q) > 0.1 and (q0 > 0) != (q > 0):
            reversed_.append(d)
    items.sort(key=lambda d: -abs(d["coupled_m3s"] - d["saved_m3s"]))
    return {"iterations": res["iterations"], "converged": res["converged"],
            "last_change_rel": round(res["last_change_rel"], 6),
            "unsettled_count": len(res["unsettled"]),
            "unsettled": [{"Unique No": u, "swing_m3s": round(res["swing"][u], 3)}
                          for u in res["unsettled"][:limit]],
            "reversed": reversed_, "reversed_count": len(reversed_),
            "largest_change": items[:limit],
            "total_abs_change_vs_frozen_m3s": round(sum(abs(d["coupled_m3s"] - d["frozen_nvp_m3s"])
                                                        for d in items), 3)}

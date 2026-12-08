"""A fire that grows in time: quasi-steady steps of the buoyancy-coupled airflow
(natural.heat_coupled) with the heat release growing as alpha t^2, capped by the oxygen
the airflow brings, and the throttling of hot air.

Experimental, not VentFIRE. Each step is a steady state at that heat release; the time
it takes the air to carry heat and smoke through the network is not modelled here (see
fire_scenario / contaminant_transient for smoke travel).

- Growth: Q(t) = alpha t^2 up to peak_kw (NFPA 92 / SFPE classes: slow 0.00293, medium
  0.01172, fast 0.0469, ultra-fast 0.1876 kW/s2).
- Oxygen limit: no more than the oxygen in the fire airway's air can burn, 13.1 MJ per kg
  of O2 consumed (Huggett), down to o2_min_pct in the fire's exhaust.
- Throttling: hot air of the same mass flow moves faster, so in an incompressible solver
  working with the cold-equivalent airflow, an airway's resistance rises by
  T_hot / T_cold (absolute), from the temperatures of the step before.
"""
from __future__ import annotations

from . import natural, thermo, vsm

GROWTH = {"slow": 0.00293, "medium": 0.01172, "fast": 0.0469, "ultrafast": 0.1876}
HUGGETT_KJ_PER_KG_O2 = 13100.0
O2_MASS_FRACTION = 0.232


def oxygen_limit_kw(airflow_m3s: float, density: float = 1.2, o2_min_pct: float = 12.0) -> float:
    """Largest heat release the oxygen in this airflow can support (kW)."""
    usable = max(20.9 - o2_min_pct, 0.0) / 20.9
    return abs(airflow_m3s) * density * O2_MASS_FRACTION * usable * HUGGETT_KJ_PER_KG_O2


def growth(model: vsm.Model, uid: str, peak_kw: float, alpha: float, duration_s: float,
           step_s: float, o2_min_pct: float = 12.0, throttle: bool = True,
           min_temp_rise: float = 5.0) -> dict:
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    if uid not in rows:
        raise ValueError(f"airway {uid} not in the model")
    if peak_kw <= 0 or alpha <= 0 or step_s <= 0 or duration_s <= 0:
        raise ValueError("peak_kw, growth, step_s and duration_s must be positive")
    base = natural.heat_coupled(model, {})
    base_t = base["temperatures"]
    base_dir = {u: q for u, q in base["flow"].items()}
    q_fire = base["flow"].get(uid)
    if q_fire is None:
        raise ValueError(f"airway {uid} is not in the simulated stage")
    scale: dict[str, float] = {}
    timeline, first_rev, reversed_at = [], None, {}
    res = base
    n = int(duration_s // step_s)
    for k in range(1, n + 1):
        t = k * step_s
        want = min(alpha * t * t, peak_kw)
        cap = oxygen_limit_kw(q_fire, thermo._density(model, rows[uid]) or 1.2, o2_min_pct)
        hrr = min(want, cap)
        res = natural.heat_coupled(model, {uid: hrr}, resistance_scale=dict(scale))
        temps = res["temperatures"]
        q_fire = res["flow"][uid]
        new_rev = []
        swinging = set(res["unsettled"])
        for u, q in res["flow"].items():
            if u in swinging:  # flow swinging between directions: not a settled reversal
                continue
            q0 = base_dir.get(u, 0.0)
            if abs(q0) > 0.1 and abs(q) > 0.1 and (q0 > 0) != (q > 0) and u not in reversed_at:
                reversed_at[u] = t
                new_rev.append(u)
        if new_rev and first_rev is None:
            first_rev = t
        if throttle:
            scale = {}
            for u, d in temps.items():
                b = base_t.get(u)
                if b is None:
                    continue
                th = (d["t_in"] + d["t_out"]) / 2 + 273.15
                tc = (b["t_in"] + b["t_out"]) / 2 + 273.15
                if th - tc > min_temp_rise:
                    scale[u] = th / tc
        hottest = max(temps.items(), key=lambda kv: kv[1]["t_out"])
        timeline.append({"time_s": t, "heat_kw": round(hrr, 1),
                         "oxygen_limited": cap < want,
                         "fire_airflow_m3s": round(q_fire, 3),
                         "fire_temp_out_C": round(temps[uid]["t_out"], 1),
                         "hottest": {"Unique No": hottest[0],
                                     "temp_out_C": round(hottest[1]["t_out"], 1)},
                         "reversed_so_far": len(reversed_at), "newly_reversed": new_rev[:20],
                         "throttled_airways": len(scale), "converged": res["converged"],
                         "unsettled_airways": len(swinging),
                         "unsettled": sorted(swinging)[:20]})
    return {"fire": uid, "peak_kw": peak_kw, "alpha_kw_s2": alpha,
            "time_to_peak_s": round((peak_kw / alpha) ** 0.5, 0),
            "timeline": timeline, "first_reversal_s": first_rev,
            "reversed": [{"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                          "at_s": s, "base_m3s": round(base_dir[u], 3),
                          "final_m3s": round(res["flow"][u], 3)}
                         for u, s in sorted(reversed_at.items(), key=lambda kv: kv[1])],
            "note": "quasi-steady steps (no travel time of heat), alpha t^2 growth, oxygen "
                    "limit by Huggett's 13.1 MJ/kg O2, throttling as resistance x T_hot/T_cold. "
                    "Unsettled airways swing between directions under the fire's buoyancy "
                    "(bistable); they are listed per step, not counted as reversed."}

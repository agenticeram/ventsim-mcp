"""Diesel exhaust gases beyond DPM: CO, CO2, NO, NO2 and the oxygen the engines burn.

Each engine (an airway with 'dieselkw') emits rated kW x load factor x an emission factor
in g/kWh. Ventsim's defaults are used unless the caller gives others, per model or per
engine: CO 3.5, CO2 700, NOx 9.2 g/kWh (NOx counted as NO2 mass), O2 used 780 g/kWh and
5 % of the NOx as NO2 (the rest NO). The gases are mixed along the airflow (c_out = c_in +
G/Q at every airway, as for contaminant_spread) as volumes at 25 degC and 101.325 kPa, so
the concentrations are ppm by volume, and compared with exposure limits.
"""
from __future__ import annotations

from . import thermo, vsm

MOLAR_VOLUME_M3 = 0.024465  # m3/mol at 25 degC, 101.325 kPa
MOLAR_MASS = {"co": 28.01, "co2": 44.01, "no": 30.01, "no2": 46.01, "o2": 32.00}
O2_AMBIENT_PCT = 20.95

DEFAULT_FACTORS = {"co": 3.5, "co2": 700.0, "nox": 9.2, "o2": 780.0, "no2_fraction": 0.05}
# Common 8-hour limits (ppm; O2 is a minimum in % by volume). Not a particular regulation.
DEFAULT_LIMITS = {"co": 25.0, "co2": 5000.0, "no": 25.0, "no2": 3.0, "o2_min_pct": 19.5}
GASES = ("co", "co2", "no", "no2")


def _check(d: dict, allowed: set, what: str) -> dict:
    bad = set(d) - allowed
    if bad:
        raise ValueError(f"unknown {what}: {sorted(bad)}; allowed: {sorted(allowed)}")
    return {k: float(v) for k, v in d.items()}


def gas_rates(kw: float, load_factor: float, f: dict) -> dict[str, float]:
    """Gas volume released (m3/s) by an engine: CO, CO2, NO, NO2 and O2 used."""
    g = {k: kw * load_factor * f[k] / 3600.0 for k in ("co", "co2", "nox", "o2")}  # g/s
    no2_g = g["nox"] * f["no2_fraction"]
    # NOx is NO2-equivalent mass: the NO part, as moles of NO2, is moles of NO.
    no_mol = (g["nox"] - no2_g) / MOLAR_MASS["no2"]
    mol = {"co": g["co"] / MOLAR_MASS["co"], "co2": g["co2"] / MOLAR_MASS["co2"],
           "no": no_mol, "no2": no2_g / MOLAR_MASS["no2"], "o2": g["o2"] / MOLAR_MASS["o2"]}
    return {k: v * MOLAR_VOLUME_M3 for k, v in mol.items()}


def assess(model: vsm.Model, load_factor: float = 1.0, factors: dict | None = None,
           engine_factors: dict | None = None, limits: dict | None = None,
           flow: dict[str, float] | None = None, top: int = 30) -> dict:
    """Engines, their gas release and the gas concentrations downstream."""
    base = dict(DEFAULT_FACTORS)
    base.update(_check(factors or {}, set(DEFAULT_FACTORS), "factor"))
    lim = dict(DEFAULT_LIMITS)
    lim.update(_check(limits or {}, set(DEFAULT_LIMITS), "limit"))
    per_engine = {str(u): _check(v, set(DEFAULT_FACTORS) | {"load_factor"}, "engine factor")
                  for u, v in (engine_factors or {}).items()}
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    missing = set(per_engine) - set(rows)
    if missing:
        raise ValueError(f"engine_factors for unknown airways: {sorted(missing)}")

    src: dict[str, dict[str, float]] = {k: {} for k in (*GASES, "o2")}
    engines = []
    for u, r in rows.items():
        kw = model.num(r, "dieselkw")
        if kw <= 0:
            if u in per_engine:
                raise ValueError(f"airway {u} has no diesel power ('dieselkw')")
            continue
        f = dict(base)
        f.update(per_engine.get(u, {}))
        lf = f.pop("load_factor", load_factor)
        rate = gas_rates(kw, lf, f)
        for k, v in rate.items():
            src[k][u] = v
        engines.append({"Unique No": u, "Branch Name": model.value(r, "Branch Name"),
                        "diesel_kW": kw, "load_factor": lf,
                        "g_per_kwh": {k: f[k] for k in ("co", "co2", "nox", "o2")},
                        "no2_fraction": f["no2_fraction"],
                        "release_l_s": {k: round(v * 1000, 3) for k, v in rate.items()}})
    if not engines:
        raise ValueError("no airway in the model has diesel power ('dieselkw')")

    conc = {k: thermo.concentrations(model, src[k], flow) for k in src}
    items, over = [], {k: 0 for k in (*GASES, "o2")}
    for u, d in conc["co"].items():
        if d["airflow"] <= 1e-6:
            continue
        ppm = {k: conc[k][u]["c_out"] * 1e6 for k in GASES}
        o2 = O2_AMBIENT_PCT * (1.0 - conc["o2"][u]["c_out"])
        if max(ppm.values()) <= 0:
            continue
        exceed = [k for k in GASES if ppm[k] > lim[k]]
        if o2 < lim["o2_min_pct"]:
            exceed.append("o2")
        for k in exceed:
            over[k] += 1
        worst = max(ppm[k] / lim[k] for k in GASES if lim[k] > 0)
        items.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                      "airflow_m3s": round(d["airflow"], 2),
                      **{f"{k}_ppm": round(ppm[k], 4) for k in GASES},
                      "o2_pct": round(o2, 3), "worst_ratio_to_limit": round(worst, 3),
                      "over_limit": exceed})
    items.sort(key=lambda i: -i["worst_ratio_to_limit"])
    return {"engines": engines, "limits": lim, "airways_with_exhaust": len(items),
            "airways_over_limit": over, "items": items[:top],
            "note": "steady state, full mixing; gas volumes at 25 degC and 101.325 kPa; "
                    "limits are common 8-hour values, not a particular regulation"}

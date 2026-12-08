"""Rock-to-air heat exchange that responds to a change in airflow (experimental).

Ventsim's saved heat for an airway already contains the heat from the rock at the saved
airflow and air temperature. When the airflow or the air temperature changes, that rock
heat changes too. This module gives the change only:

    Q_rock = U' * L * (T_rock - T_air)          [kW, U' = U * Perimeter, W/(m K)]
    dQ     = Q_rock(new) - Q_rock(saved)

so an unchanged model reproduces the saved heat exactly. The rock temperature is the mean
of the airway's 'Rock VRT1/VRT2' if set, else the ``rock_temp`` given by the caller.

U per unit wall area combines the air film (Dittus-Boelter, Re from the airway's own
velocity and hydraulic diameter 4A/P, laminar floor Nu = 3.66) with the rock conduction
film k / sqrt(pi * alpha * t), where alpha is the rock's diffusivity and t the rock age
(years, at least 1 year: Ventsim's saved age is often 0). Latent (wet-rock) heat is not
modelled. These are standard correlations, not Ventsim's own rock model; confirm changes
in Ventsim.
"""
from __future__ import annotations

import math

from . import vsm

AIR_K = 0.026  # W/(m K)
AIR_MU = 1.8e-5  # Pa s
AIR_PR = 0.71
SECONDS_PER_YEAR = 3.156e7
MIN_AGE_YEARS = 1.0


def _rock_alpha(model: vsm.Model, r: list[str]) -> float:
    """Rock thermal diffusivity, m2/s: 'rock diffuse' (1e-6 m2/s) if saved, else k/(rho cp)."""
    diffuse = model.num(r, "rock diffuse")
    if diffuse > 0:
        return diffuse * 1e-6
    k = model.num(r, "rock conductivity", 2.0)
    rho = model.num(r, "rock density", 2700.0) or 2700.0
    cp = model.num(r, "rock spec heat", 790.0) or 790.0
    return k / (rho * cp)


def rock_temperature(model: vsm.Model, r: list[str], default: float | None) -> float | None:
    """Mean of the saved virgin rock temperatures, or ``default`` if the airway has none."""
    v1, v2 = model.num(r, "Rock VRT1"), model.num(r, "Rock VRT2")
    if v1 > 0 or v2 > 0:
        vals = [v for v in (v1, v2) if v > 0]
        return sum(vals) / len(vals)
    return default


def wall_conductance(model: vsm.Model, r: list[str], flow_m3s: float, rho: float) -> float:
    """U' = U * Perimeter, W/(m K), for an airway carrying ``flow_m3s``."""
    A = model.num(r, "Area")
    P = model.num(r, "Perimeter")
    if A <= 0 or P <= 0 or rho <= 0:
        return 0.0
    v = abs(flow_m3s) / A
    dh = 4.0 * A / P
    mu = AIR_MU
    re = rho * v * dh / mu
    nu = max(3.66, 0.023 * re ** 0.8 * AIR_PR ** 0.4) if re > 0 else 3.66
    h_air = nu * AIR_K / dh
    k = model.num(r, "rock conductivity", 2.0)
    t = max(model.num(r, "rock age"), MIN_AGE_YEARS) * SECONDS_PER_YEAR
    h_rock = k / math.sqrt(math.pi * _rock_alpha(model, r) * t)
    U = 1.0 / (1.0 / h_air + 1.0 / h_rock)
    return U * P


def rock_heat_change_kw(model: vsm.Model, r: list[str], flow_new: float, rho_new: float,
                        t_air_new: float, flow_saved: float, rho_saved: float,
                        t_air_saved: float, t_rock: float) -> float:
    """Change of the rock-to-air heat (kW) of one airway, against the saved state."""
    L = model.num(r, "Length")
    if L <= 0:
        return 0.0
    up_new = wall_conductance(model, r, flow_new, rho_new)
    up_saved = wall_conductance(model, r, flow_saved, rho_saved)
    q_new = up_new * L * (t_rock - t_air_new) / 1000.0
    q_saved = up_saved * L * (t_rock - t_air_saved) / 1000.0
    return q_new - q_saved


HFG = 2.45e6  # J/kg
CP_AIR = 1005.0  # J/(kg K)


def _x_sat(t: float, p: float) -> float:
    from .thermo import p_sat
    ps = min(p_sat(t), 0.99 * p)
    return 0.622 * ps / (p - ps)


def films(model: vsm.Model, r: list[str], flow_m3s: float, rho: float,
          age_years: float | None = None) -> tuple[float, float]:
    """Air film and rock conduction coefficients (W/m2 K) for an airway; rock age from
    the model (at least 1 year) unless ``age_years`` is given (at least 1 day)."""
    A, P = model.num(r, "Area"), model.num(r, "Perimeter")
    if A <= 0 or P <= 0 or rho <= 0:
        return 0.0, 0.0
    v = abs(flow_m3s) / A
    dh = 4.0 * A / P
    re = rho * v * dh / AIR_MU
    nu = max(3.66, 0.023 * re ** 0.8 * AIR_PR ** 0.4) if re > 0 else 3.66
    h_air = nu * AIR_K / dh
    k = model.num(r, "rock conductivity", 2.0)
    age = max(age_years, 1 / 365) if age_years is not None else \
        max(model.num(r, "rock age"), MIN_AGE_YEARS)
    h_rock = k / math.sqrt(math.pi * _rock_alpha(model, r) * age * SECONDS_PER_YEAR)
    return h_air, h_rock


def wall_heat(model: vsm.Model, r: list[str], flow_m3s: float, rho: float, t_air: float,
              x_air: float, p: float, t_rock: float, age_years: float | None = None,
              wet_fraction: float | None = None) -> dict:
    """Sensible and latent heat (kW) from the rock walls of an airway at a given air state.

    The wall surface temperature T_s balances conduction from the rock, h_r (T_rock - T_s),
    against convection h_a (T_s - T_air) and, on the wet part, evaporation
    (h_a / cp) (x_sat(T_s) - x_air) h_fg (Lewis relation). The wet part of the wall is
    ``wet_fraction`` (else the model's 'rock wet fraction' where 'Wetness' is set, else 0)."""
    L, P = model.num(r, "Length"), model.num(r, "Perimeter")
    h_a, h_r = films(model, r, flow_m3s, rho, age_years)
    if L <= 0 or P <= 0 or h_a <= 0:
        return {"sensible_kw": 0.0, "latent_kw": 0.0, "wet_fraction": 0.0}
    if wet_fraction is None:
        wet_fraction = model.num(r, "rock wet fraction") if model.num(r, "Wetness") > 0 else 0.0
    w = min(max(wet_fraction, 0.0), 1.0)
    # dry part: linear balance
    ts_d = (h_r * t_rock + h_a * t_air) / (h_r + h_a)
    # wet part: bisection on the surface temperature
    lo, hi = min(t_air, t_rock) - 40.0, max(t_air, t_rock) + 1.0

    def resid(ts):
        evap = h_a / CP_AIR * (_x_sat(ts, p) - x_air) * HFG
        return h_r * (t_rock - ts) - h_a * (ts - t_air) - evap
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if resid(mid) > 0:
            lo = mid
        else:
            hi = mid
    ts_w = 0.5 * (lo + hi)
    area = P * L
    sens = area * ((1 - w) * h_a * (ts_d - t_air) + w * h_a * (ts_w - t_air)) / 1000.0
    lat = area * w * h_a / CP_AIR * max(_x_sat(ts_w, p) - x_air, 0.0) * HFG / 1000.0
    return {"sensible_kw": sens, "latent_kw": lat, "wet_fraction": w,
            "surface_dry_C": ts_d, "surface_wet_C": ts_w}


def rock_heat(model: vsm.Model, rock_temp: float | None = None,
              age_years: float | None = None, wet_fraction: float | None = None,
              ages: list[float] | None = None, top: int = 20) -> dict:
    """Rock heat of every airway with a rock temperature, at the saved airflow and air
    state: sensible and latent kW, totals, and with ``ages`` the totals against rock age."""
    from .thermo import _density, moisture
    items = []
    rows = []
    for r in model.rows():
        t_r = rock_temperature(model, r, rock_temp)
        q = model.num(r, "Quantity")
        if t_r is None or abs(q) < 0.1 or model.num(r, "Length") <= 0:
            continue
        rho = _density(model, r)
        db = (model.num(r, "db air In") + model.num(r, "db air out")) / 2
        wb = (model.num(r, "wb air In") + model.num(r, "wb air out")) / 2
        p = (model.num(r, "p air In") + model.num(r, "p air out")) / 2
        if not 5e4 < p < 2e5:
            p = 101325.0
        if db == 0 and wb == 0:
            db, wb = 20.0, 15.0
        x = moisture(db, min(wb, db), p)
        rows.append((r, q, rho, db, x, p, t_r))
    if not rows:
        raise ValueError("no airway carrying air has a rock temperature; give rock_temp")

    def total(age):
        s = lat = 0.0
        for r, q, rho, db, x, p, t_r in rows:
            h = wall_heat(model, r, q, rho, db, x, p, t_r, age, wet_fraction)
            s += h["sensible_kw"]
            lat += h["latent_kw"]
        return s, lat

    for r, q, rho, db, x, p, t_r in rows:
        h = wall_heat(model, r, q, rho, db, x, p, t_r, age_years, wet_fraction)
        items.append({"Unique No": model.value(r, "Unique No"),
                      "Branch Name": model.value(r, "Branch Name"),
                      "rock_C": round(t_r, 2), "air_db_C": round(db, 2),
                      "wet_fraction": round(h["wet_fraction"], 2),
                      "sensible_kw": round(h["sensible_kw"], 2),
                      "latent_kw": round(h["latent_kw"], 2),
                      "saved_latent_kw": round(model.num(r, "Calc Latent"), 2)})
    s = sum(i["sensible_kw"] for i in items)
    lat = sum(i["latent_kw"] for i in items)
    out = {"airways": len(items), "sensible_kw": round(s, 1), "latent_kw": round(lat, 1),
           "total_kw": round(s + lat, 1),
           "largest": sorted(items, key=lambda i: -(abs(i["sensible_kw"]) + i["latent_kw"]))[:top],
           "note": "rock heat only (no diesel, fans or other sources); standard film "
                   "correlations and the Lewis relation, not Ventsim's own rock model"}
    if ages:
        out["by_age"] = [dict(zip(("age_years", "sensible_kw", "latent_kw"),
                                  (a, *(round(v, 1) for v in total(float(a))))))
                         for a in ages]
    return out

"""Activity tracks: vehicles running along a route, their heat and diesel exhaust spread
over the route in proportion to the time spent in each airway (Ventsim's activity tracks,
distributed form).

Experimental. Steady state: a fleet cycling on the route, or making trips_per_hour passes,
is replaced by the average number of vehicles in each airway. The piston effect and the
moving peak of a single vehicle are not modelled."""
from __future__ import annotations

from . import thermo, vsm


def spread(model: vsm.Model, route: list[str], vehicles: list[dict],
           diesel_efficiency: float = 0.34, latent_fraction: float = 0.25) -> dict:
    """Average vehicles, heat (sensible, latent kW), diesel kW and DPM (g/s) per airway.

    Each vehicle: {"count": 2, "power_kw": 250, "load_factor": 0.5, "speed_kmh": 12,
    "trips_per_hour": None, "electric": False, "dpm_g_per_kwh": 0.1}. With trips_per_hour
    the vehicles pass along the route that many times an hour (count per trip), else they
    cycle on it all the time. A diesel engine releases its fuel energy, power x load /
    efficiency, latent_fraction of it as water vapour; an electric one its power x load."""
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    route = [str(u) for u in route]
    bad = [u for u in route if u not in rows]
    if bad:
        raise ValueError(f"airways not in the model: {bad}")
    if len(set(route)) != len(route):
        raise ValueError("an airway appears twice in the route")
    lengths = {u: max(model.num(rows[u], "Length"), 0.0) for u in route}
    total = sum(lengths.values())
    if total <= 0:
        raise ValueError("route has no length")
    out = {u: {"vehicles": 0.0, "sensible_kw": 0.0, "latent_kw": 0.0, "diesel_kw": 0.0,
               "dpm_g_s": 0.0} for u in route}
    fleet = []
    for v in vehicles:
        n = float(v.get("count", 1))
        kw = float(v["power_kw"])
        lf = float(v.get("load_factor", 0.5))
        speed = float(v.get("speed_kmh", 10.0)) * 1000.0  # m/h
        trips = v.get("trips_per_hour")
        electric = bool(v.get("electric", False))
        if speed <= 0 or kw < 0 or n < 0:
            raise ValueError("speed must be positive, power and count not negative")
        if trips is not None:
            on_route = n * float(trips) * total / speed  # average vehicles on the route
        else:
            on_route = n
        if electric:
            sens, lat = kw * lf, 0.0
        else:
            fuel = kw * lf / diesel_efficiency
            sens, lat = fuel * (1 - latent_fraction), fuel * latent_fraction
        dpm = 0.0 if electric else kw * lf * float(v.get("dpm_g_per_kwh", 0.1)) / 3600.0
        fleet.append({"name": v.get("name", ""), "on_route_avg": round(on_route, 3),
                      "heat_kw_each": round(sens + lat, 1)})
        for u in route:
            share = on_route * lengths[u] / total
            d = out[u]
            d["vehicles"] += share
            d["sensible_kw"] += share * sens
            d["latent_kw"] += share * lat
            d["dpm_g_s"] += share * dpm
            if not electric:
                d["diesel_kw"] += share * kw
    return {"route_length_m": total, "fleet": fleet, "airways": out}


def assess(model: vsm.Model, route: list[str], vehicles: list[dict], flow=None,
           diesel_efficiency: float = 0.34, latent_fraction: float = 0.25,
           air_per_kw_m3s: float = 0.06, top: int = 20) -> dict:
    """Spread the fleet, then solve temperatures and DPM with it against the model."""
    s = spread(model, route, vehicles, diesel_efficiency, latent_fraction)
    per = s["airways"]
    heat = {u: d["sensible_kw"] for u, d in per.items()}
    lat = {u: d["latent_kw"] for u, d in per.items()}
    base = thermo.temperatures(model, flow)
    t = thermo.temperatures(model, flow, heat, None, lat)
    c = thermo.concentrations(model, {u: d["dpm_g_s"] for u, d in per.items()}, flow)
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    along = []
    for u in route:
        d, tt = per[u], t.get(u)
        q = c[u]["airflow"] if u in c else 0.0
        need = d["diesel_kw"] * air_per_kw_m3s
        along.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                      "vehicles_avg": round(d["vehicles"], 3),
                      "heat_kw": round(d["sensible_kw"] + d["latent_kw"], 1),
                      "airflow_m3s": round(q, 2),
                      "dpm_mg_m3": round(c[u]["c_out"] * 1000, 4) if u in c else None,
                      "wet_bulb_out_C": round(tt["wb_out"], 2) if tt else None,
                      "wet_bulb_rise_C": round(tt["wb_out"] - base[u]["wb_out"], 2) if tt else None,
                      "air_for_diesel_m3s": round(need, 2),
                      "enough_air": q >= need})
    moving = [u for u in t if t[u]["massflow"] > 0.5]
    rise = sorted(moving, key=lambda u: -(t[u]["wb_out"] - base[u]["wb_out"]))[:top]
    dpm = sorted((u for u in c if c[u]["airflow"] > 1e-6 and c[u]["c_out"] > 0),
                 key=lambda u: -c[u]["c_out"])[:top]
    return {"route_length_m": round(s["route_length_m"], 1), "fleet": s["fleet"],
            "total_heat_kw": round(sum(d["sensible_kw"] + d["latent_kw"] for d in per.values()), 1),
            "route": along,
            "short_of_air": [a["Unique No"] for a in along if not a["enough_air"]],
            "largest_wet_bulb_rise": [{"Unique No": u, "wet_bulb_out_C": round(t[u]["wb_out"], 2),
                                       "rise_C": round(t[u]["wb_out"] - base[u]["wb_out"], 2)}
                                      for u in rise],
            "highest_dpm": [{"Unique No": u, "dpm_mg_m3": round(c[u]["c_out"] * 1000, 4)}
                            for u in dpm],
            "note": "distributed (average) form; no piston effect or single moving vehicle"}

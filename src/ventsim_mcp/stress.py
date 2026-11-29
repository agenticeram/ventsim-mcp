"""Heat stress at the workplace and the cooling needed to meet a limit (experimental).

WBGT underground is taken as 0.7 * wet bulb + 0.3 * dry bulb (no sun, globe temperature
about equal to dry bulb). Thermal Work Limit (W/m2, Brake & Bates 2002) is approximated by
a steady heat balance on a fully sweating, acclimatised worker in light clothing: dry
(convective + radiant) and maximum evaporative heat loss through the clothing at a skin
temperature of 35.5 deg C, plus respiratory loss. This follows the idea of TWL but is not
the published iterative model, so values can differ from TWL tables by some W/m2; the
zones use Brake & Bates' limits."""
from __future__ import annotations

from . import thermo, vsm

SKIN_C = 35.5
I_CL = 0.078      # m2K/W, 0.5 clo work clothing
F_CL = 1.1        # clothing area factor
I_M = 0.45        # clothing moisture permeability index
LEWIS = 16.5      # K/kPa
H_R = 4.7         # W/m2K linear radiation coefficient, walls at air temperature

ZONES = ((220.0, "unrestricted"), (140.0, "acclimatisation"), (115.0, "buffer"),
         (0.0, "withdrawal"))


def vapour_kpa(db: float, wb: float, p_pa: float) -> float:
    x = thermo.moisture(db, wb, p_pa)
    return x * p_pa / (0.622 + x) / 1000.0


def twl(db: float, wb: float, velocity: float, p_pa: float = 101325.0) -> float:
    """Approximate Thermal Work Limit in W/m2 (see module note)."""
    v = max(velocity, 0.2)
    hc = 8.3 * v ** 0.6
    he = LEWIS * hc
    pa = vapour_kpa(db, wb, p_pa)
    psk = thermo.p_sat(SKIN_C) / 1000.0
    dry = (SKIN_C - db) / (I_CL + 1.0 / (F_CL * (hc + H_R)))
    evap = max(psk - pa, 0.0) / (I_CL / (LEWIS * I_M) + 1.0 / (F_CL * he))
    resp = 1.0 - 0.0014 * (34.0 - db) - 0.0173 * (5.87 - pa)
    return max((dry + evap) / resp, 0.0)


def wbgt(db: float, wb: float) -> float:
    return 0.7 * wb + 0.3 * db


def zone(t: float) -> str:
    return next(name for lim, name in ZONES if t >= lim)


def assess(model: vsm.Model, temps: dict[str, dict], flow: dict[str, float] | None,
           wbgt_limit: float | None = None, min_airflow: float = 0.5) -> list[dict]:
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    out = []
    for uid, d in temps.items():
        r = rows[uid]
        q = abs(flow[uid]) if flow and uid in flow else abs(model.num(r, "Quantity"))
        if q < min_airflow:
            continue
        area = model.num(r, "Area") or 1.0
        v = q / area
        p = model.num(r, "p air out") or 101325.0
        db, wb = d["t_out"], d["wb_out"]
        t = twl(db, wb, v, p)
        w = wbgt(db, wb)
        item = {"Unique No": uid, "Branch Name": model.value(r, "Branch Name"),
                "dry_bulb_C": round(db, 2), "wet_bulb_C": round(wb, 2),
                "velocity_ms": round(v, 2), "twl_w_m2": round(t, 1), "twl_zone": zone(t),
                "wbgt_C": round(w, 2)}
        if wbgt_limit is not None:
            item["over_wbgt_limit"] = w > wbgt_limit
        out.append(item)
    out.sort(key=lambda i: i["twl_w_m2"])
    return out


def cooling_required(model: vsm.Model, cooler_uid: str, targets: list[str],
                     target_wet_bulb: float, flow: dict[str, float] | None = None,
                     surface_temp: float | None = None, max_kw: float = 50000.0,
                     tol_c: float = 0.05, extra_heat_kw: dict[str, float] | None = None) -> dict:
    """Sensible cooling (kW) at one airway so that the wet bulb leaving every target
    airway is at or below target_wet_bulb, by bisection on the heat balance. Condensation
    in the cooler is not modelled (moisture unchanged), so real plant duty is higher."""
    load = dict(extra_heat_kw or {})

    def heat(kw: float) -> dict[str, float]:
        e = dict(load)
        e[cooler_uid] = e.get(cooler_uid, 0.0) - kw
        return e

    base = thermo.temperatures(model, flow, heat(0.0), surface_temp)
    for u in [cooler_uid, *targets]:
        if u not in base:
            raise ValueError(f"airway {u} is not in the simulated stage")

    def worst(kw: float) -> float:
        t = thermo.temperatures(model, flow, heat(kw), surface_temp)
        return max(t[u]["wb_out"] for u in targets)

    w0 = worst(0.0)
    if w0 <= target_wet_bulb:
        return {"cooler": cooler_uid, "cooling_kw": 0.0, "wet_bulb_before_C": round(w0, 2),
                "note": "targets already at or below the limit"}
    if worst(max_kw) > target_wet_bulb:
        raise ValueError(f"even {max_kw} kW at airway {cooler_uid} does not reach "
                         f"{target_wet_bulb} C; cool closer to the targets or more air")
    lo, hi = 0.0, max_kw
    while hi - lo > max(1.0, 1e-4 * hi):
        mid = 0.5 * (lo + hi)
        if worst(mid) > target_wet_bulb + tol_c / 2:
            lo = mid
        else:
            hi = mid
    after = thermo.temperatures(model, flow, heat(hi), surface_temp)
    return {"cooler": cooler_uid, "cooling_kw": round(hi, 1),
            "refrigeration_tr": round(hi / 3.517, 1),
            "wet_bulb_before_C": round(w0, 2),
            "targets": {u: {"wet_bulb_before_C": round(base[u]["wb_out"], 2),
                            "wet_bulb_after_C": round(after[u]["wb_out"], 2),
                            "dry_bulb_after_C": round(after[u]["t_out"], 2)} for u in targets},
            "note": "sensible cooling only (no condensation), rock heat not re-balanced; "
                    "treat as a lower bound of plant duty"}


def _check() -> None:  # pragma: no cover
    for db, wb, v in ((30, 25, 0.5), (33, 28, 0.5), (28, 22, 1.0), (35, 31, 0.3)):
        print(db, wb, v, round(twl(db, wb, v), 1), zone(twl(db, wb, v)))


if __name__ == "__main__":  # pragma: no cover
    _check()

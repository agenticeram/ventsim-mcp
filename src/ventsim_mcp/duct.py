"""Auxiliary ventilation duct with leakage along its length (experimental).

The duct is split into short segments. Starting at the face end, each segment adds its
friction pressure (Atkinson, R = k * perimeter * dx / area^3) and leaks
c * dx * sqrt(dp) m3/s through the wall, dp being the pressure difference between the
inside and the airway around it. The leakage coefficient c comes from the user as the
airflow that leaks out of 100 m of duct at 1 kPa. Forcing and exhausting ducts give the
same magnitudes (forcing leaks out, exhausting leaks in). Shock losses at bends and the
fan's own curve are not modelled."""
from __future__ import annotations

import math


def _march(q_face: float, length: float, area: float, r_per_m: float, c_per_m: float,
           rho: float, segments: int) -> tuple[float, float, list[dict]]:
    dx = length / segments
    q = q_face
    p = 0.5 * rho * (q / area) ** 2  # velocity pressure lost at the outlet
    prof = [{"distance_from_fan_m": round(length, 1), "airflow_m3s": round(q, 4),
             "pressure_pa": round(p, 1)}]
    step = max(1, segments // 20)
    for i in range(1, segments + 1):
        p += r_per_m * dx * q * q
        q += c_per_m * dx * math.sqrt(p)
        if i % step == 0 or i == segments:
            prof.append({"distance_from_fan_m": round(length - i * dx, 1),
                         "airflow_m3s": round(q, 4), "pressure_pa": round(p, 1)})
    prof.reverse()
    return q, p, prof


def duct_leakage(length_m: float, diameter_m: float, leakage_m3s_per_100m_at_1kpa: float,
                 face_airflow_m3s: float | None = None, fan_airflow_m3s: float | None = None,
                 k_factor: float = 0.0037, air_density: float = 1.2,
                 fan_efficiency_pct: float = 65.0, segments: int = 400) -> dict:
    """Give either the airflow needed at the face (returns the fan airflow and pressure) or
    the fan airflow (returns what reaches the face)."""
    if (face_airflow_m3s is None) == (fan_airflow_m3s is None):
        raise ValueError("give exactly one of face_airflow_m3s and fan_airflow_m3s")
    if min(length_m, diameter_m) <= 0 or leakage_m3s_per_100m_at_1kpa < 0:
        raise ValueError("length and diameter must be positive, leakage not negative")
    if not 0 < fan_efficiency_pct <= 100:
        raise ValueError("fan_efficiency_pct must be in (0, 100]")
    area = math.pi * diameter_m ** 2 / 4
    per = math.pi * diameter_m
    r_per_m = k_factor * per / area ** 3 * air_density / 1.2
    c_per_m = leakage_m3s_per_100m_at_1kpa / (100.0 * math.sqrt(1000.0))
    if face_airflow_m3s is not None:
        q_face = float(face_airflow_m3s)
        q_fan, p_fan, prof = _march(q_face, length_m, area, r_per_m, c_per_m, air_density,
                                    segments)
    else:
        target = float(fan_airflow_m3s)
        lo, hi = 0.0, target
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            q, _p, _ = _march(mid, length_m, area, r_per_m, c_per_m, air_density, segments)
            lo, hi = (mid, hi) if q < target else (lo, mid)
        q_face = 0.5 * (lo + hi)
        q_fan, p_fan, prof = _march(q_face, length_m, area, r_per_m, c_per_m, air_density,
                                    segments)
    leak = q_fan - q_face
    return {"face_airflow_m3s": round(q_face, 4), "fan_airflow_m3s": round(q_fan, 4),
            "leakage_m3s": round(leak, 4),
            "leakage_pct_of_fan": round(100 * leak / q_fan, 2) if q_fan else 0.0,
            "fan_total_pressure_pa": round(p_fan, 1),
            "fan_air_power_kw": round(q_fan * p_fan / 1000, 3),
            "fan_input_power_kw": round(q_fan * p_fan / 1000 / (fan_efficiency_pct / 100), 3),
            "duct_resistance_ns2m8": round(r_per_m * length_m, 5),
            "face_velocity_in_duct_ms": round(q_face / area, 2),
            "profile": prof,
            "note": "uniform leakage, no bend or joint shock losses, no fan curve; set the "
                    "leakage coefficient from a duct survey (fan vs face airflow)"}

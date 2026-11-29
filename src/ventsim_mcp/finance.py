"""Fan upgrade economics: yearly energy saving and net present value (experimental).

A plain discounted-cash-flow calculator for a change of fan power, not Ventsim's costing
model (which also prices shafts, excavation and fixed costs)."""
from __future__ import annotations


def annuity_factor(rate: float, years: int) -> float:
    """Present value of 1 per year for ``years`` at discount ``rate`` (0.1 = 10 %)."""
    if years <= 0:
        return 0.0
    if rate == 0:
        return float(years)
    return (1.0 - (1.0 + rate) ** -years) / rate


def fan_upgrade_npv(power_now_kw: float, power_new_kw: float, hours_per_year: float,
                    price_per_kwh: float, capex: float, life_years: int,
                    discount_rate: float) -> dict:
    """Net present value of replacing a fan (or changing its speed) that moves from
    ``power_now_kw`` to ``power_new_kw``: yearly energy cost saving over ``life_years``,
    discounted at ``discount_rate``, minus the up-front ``capex``. Payback is simple
    (capex / yearly saving)."""
    if min(power_now_kw, power_new_kw, hours_per_year, price_per_kwh, capex) < 0:
        raise ValueError("power, hours, price and capex must not be negative")
    if life_years < 1:
        raise ValueError("life_years must be at least 1")
    saving_kwh = (power_now_kw - power_new_kw) * hours_per_year
    saving = saving_kwh * price_per_kwh
    pv = saving * annuity_factor(discount_rate, life_years)
    npv = pv - capex
    payback = capex / saving if saving > 0 else None
    return {"energy_saving_kwh_per_year": round(saving_kwh, 1),
            "cost_saving_per_year": round(saving, 2),
            "present_value_of_savings": round(pv, 2),
            "capex": capex, "npv": round(npv, 2),
            "simple_payback_years": round(payback, 2) if payback else None,
            "note": "constant power, price and rate; no fan maintenance, escalation or tax; "
                    "not Ventsim's costing model"}


def airway_size_economics(airflow_m3s: float, length_m: float, widths_m: list[float],
                          height_ratio: float = 1.0, k_factor: float = 0.012,
                          excavation_cost_per_m3: float = 100.0, price_per_kwh: float = 0.1,
                          hours_per_year: float = 8760.0, fan_efficiency_pct: float = 70.0,
                          life_years: int = 10, discount_rate: float = 0.1,
                          air_density: float = 1.2) -> dict:
    """Economic airway size: for each width (height = width * height_ratio, rectangular),
    the friction pressure (Atkinson, R = k * perimeter * length / area^3, scaled with air
    density), the fan power to move ``airflow_m3s`` through it, the discounted energy cost
    over ``life_years`` and the excavation cost (area * length * cost per m3). The best size
    has the lowest total. Ventsim's own Economic Size tool also prices fixed costs and
    support; this is the textbook trade-off only."""
    if airflow_m3s <= 0 or length_m <= 0 or not widths_m:
        raise ValueError("airflow and length must be positive and widths given")
    if not 0 < fan_efficiency_pct <= 100 or life_years < 1 or height_ratio <= 0:
        raise ValueError("check fan_efficiency_pct (0-100], life_years >= 1, height_ratio > 0")
    af = annuity_factor(discount_rate, life_years)
    rows = []
    for w in sorted(set(float(x) for x in widths_m)):
        if w <= 0:
            raise ValueError("widths must be positive")
        h = w * height_ratio
        a, per = w * h, 2 * (w + h)
        r = k_factor * per * length_m / a ** 3 * air_density / 1.2
        dp = r * airflow_m3s ** 2
        kw = airflow_m3s * dp / 1000 / (fan_efficiency_pct / 100)
        yearly = kw * hours_per_year * price_per_kwh
        capex = a * length_m * excavation_cost_per_m3
        rows.append({"width_m": w, "height_m": round(h, 3), "area_m2": round(a, 3),
                     "velocity_ms": round(airflow_m3s / a, 2), "resistance_ns2m8": round(r, 6),
                     "pressure_pa": round(dp, 1), "fan_power_kw": round(kw, 2),
                     "energy_cost_per_year": round(yearly, 2),
                     "energy_cost_present_value": round(yearly * af, 2),
                     "excavation_cost": round(capex, 2),
                     "total_cost": round(capex + yearly * af, 2)})
    best = min(rows, key=lambda d: d["total_cost"])
    edge = best is rows[0] or best is rows[-1]
    return {"sizes": rows, "economic": best,
            "note": ("the cheapest size is at the end of the widths given; extend the range"
                     if edge and len(rows) > 1 else
                     "constant airflow, price and rate; no support, fixed or maintenance costs")}

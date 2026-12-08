"""Analysis tools from Ventsim's analysis menu: shortest path, resistance sensitivity,
goal seek and steady-state radon. Experimental; each states what it approximates."""
from __future__ import annotations

import heapq
import math
import random

import numpy as np

from . import escape, solver, thermo, vsm

RADON_DECAY = 2.1e-6  # 1/s, Rn-222 (3.82 day half-life); decay along an airway neglected


def _angle_deg(model: vsm.Model, r: list[str]) -> float:
    dx = model.num(r, "X2") - model.num(r, "X1")
    dy = model.num(r, "Y2") - model.num(r, "Y1")
    dz = model.num(r, "Z2") - model.num(r, "Z1")
    h = math.hypot(dx, dy)
    return 90.0 if h == 0 and dz else math.degrees(math.atan2(abs(dz), h))


def shortest_path(model: vsm.Model, src: str, dst: str, weight: str = "distance",
                  mode: str = "any", max_angle_deg: float = 30.0,
                  min_area_m2: float = 0.0) -> dict:
    """Shortest route between two airways (through their nearest ends) over the simulated
    stage. weight: 'distance' (Length), 'resistance' (Resistance Total) or 'hops'.
    mode: 'any'; 'horizontal' (only airways inclined less than max_angle_deg, Ventsim's
    Shortest Horizontal uses 30 deg); 'follow_airflow' (only along the airflow direction).
    min_area_m2 leaves out smaller airways (e.g. vent ducts, as Shortest Distance does)."""
    if weight not in ("distance", "resistance", "hops"):
        raise ValueError("weight must be distance, resistance or hops")
    if mode not in ("any", "horizontal", "follow_airflow"):
        raise ValueError("mode must be any, horizontal or follow_airflow")
    net, _N = thermo._network(model, None)
    info = {uid: (r, a, b) for r, uid, a, b, _q in net}
    if src not in info or dst not in info:
        raise ValueError("source or destination airway is not in the simulated stage")
    adj: dict[int, list] = {}
    for r, uid, a, b, q in net:
        if uid not in (src, dst):
            if mode == "horizontal" and _angle_deg(model, r) >= max_angle_deg:
                continue
            if min_area_m2 and model.num(r, "Area") < min_area_m2:
                continue
        if weight == "distance":
            w = model.num(r, "Length")
        elif weight == "resistance":
            w = model.num(r, "Resistance Total")
        else:
            w = 1.0
        w = max(w, 1e-9)
        if mode == "follow_airflow":
            u_, v_ = (a, b) if q >= 0 else (b, a)
            adj.setdefault(u_, []).append((v_, w, uid))
            continue
        adj.setdefault(a, []).append((b, w, uid))
        adj.setdefault(b, []).append((a, w, uid))
    _rs, sa, sb = info[src]
    _rd, da, db = info[dst]
    dist: dict[int, float] = {}
    prev: dict[int, tuple[int, str]] = {}
    heap: list[tuple[float, int]] = []
    for n in (sa, sb):
        dist[n] = 0.0
        heapq.heappush(heap, (0.0, n))
    targets = {da, db}
    end = None
    while heap:
        d, n = heapq.heappop(heap)
        if d > dist.get(n, math.inf):
            continue
        if n in targets:
            end = n
            break
        for m, w, uid in adj.get(n, []):
            nd = d + w
            if nd < dist.get(m, math.inf):
                dist[m] = nd
                prev[m] = (n, uid)
                heapq.heappush(heap, (nd, m))
    if end is None:
        raise ValueError("no route between the two airways")
    path: list[str] = []
    n = end
    while n in prev:
        p, uid = prev[n]
        path.append(uid)
        n = p
    path.reverse()
    seq = [src] + [u for u in path if u not in (src, dst)] + [dst]
    seq = list(dict.fromkeys(seq))
    length = sum(model.num(info[u][0], "Length") for u in seq)
    resistance = sum(model.num(info[u][0], "Resistance Total") for u in seq)
    return {"weight": weight, "mode": mode, "airways": seq, "count": len(seq),
            "length_m": round(length, 2), "resistance_sum": round(resistance, 6),
            "note": "shortest by the chosen weight over airway ends; ducts are told apart "
                    "only by min_area_m2"}


def sensitivity(model: vsm.Model, targets: list[str] | None = None, runs: int = 100,
                spread_pct: float = 10.0, seed: int = 1) -> dict:
    """Monte Carlo on resistances: each airway's resistance is multiplied by a uniform
    factor in 1 +/- spread_pct %, the network re-solved, and the flow statistics reported.
    Confidence is the share of runs whose flow lies within 5 % of the mean."""
    if runs < 2 or runs > 1000:
        raise ValueError("runs must be between 2 and 1000")
    rng = random.Random(seed)
    base = solver.solve(model)
    uids = list(base["uid"])
    tgt = targets or uids[:]
    for t in tgt:
        if t not in uids:
            raise ValueError(f"airway {t} is not in the simulated stage")
    samples: dict[str, list[float]] = {t: [] for t in tgt}
    for _ in range(runs):
        scale = {u: 1.0 + rng.uniform(-spread_pct, spread_pct) / 100.0 for u in uids}
        s = solver.solve(model, resistance_scale=scale)
        q = dict(zip(s["uid"], map(float, s["Q"])))
        for t in tgt:
            samples[t].append(abs(q[t]))
    out = {}
    for t in tgt:
        arr = np.array(samples[t])
        mean = float(arr.mean())
        std = float(arr.std(ddof=1))
        within = float(np.mean(np.abs(arr - mean) <= 0.05 * abs(mean))) if mean else 0.0
        out[t] = {"mean_m3s": round(mean, 4), "std_m3s": round(std, 4),
                  "deviation_pct": round(100 * std / mean, 2) if mean else None,
                  "min_m3s": round(float(arr.min()), 4), "max_m3s": round(float(arr.max()), 4),
                  "confidence_within_5pct": round(100 * within, 1)}
    return {"runs": runs, "spread_pct": spread_pct, "seed": seed, "airways": out,
            "note": "uniform resistance perturbation; Ventsim's own distribution and its "
                    "'Direction Confidence' are not reproduced"}


def goal_seek(model: vsm.Model, fan_uid: str, target_uid: str, target_m3s: float,
              speed_min: float = 20.0, speed_max: float = 200.0, tol: float = 0.01,
              max_iter: int = 30) -> dict:
    """Find the fan speed (% of curve speed) that gives ``target_m3s`` in airway
    ``target_uid``, by bisection. Flow is assumed to change monotonically with speed over
    the bracket."""
    def flow(speed: float) -> float:
        s = solver.solve(model, fan_speed={fan_uid: speed})
        return abs(dict(zip(s["uid"], map(float, s["Q"])))[target_uid])

    lo, hi = speed_min, speed_max
    f_lo, f_hi = flow(lo), flow(hi)
    if not (min(f_lo, f_hi) <= target_m3s <= max(f_lo, f_hi)):
        raise ValueError(f"target {target_m3s} m3/s is outside the flow range "
                         f"{min(f_lo, f_hi):.3f}-{max(f_lo, f_hi):.3f} m3/s over speeds "
                         f"{speed_min}-{speed_max}%")
    rising = f_hi > f_lo
    it, mid, f_mid = 0, lo, f_lo
    for it in range(1, max_iter + 1):
        mid = 0.5 * (lo + hi)
        f_mid = flow(mid)
        if abs(f_mid - target_m3s) <= tol:
            break
        if (f_mid < target_m3s) == rising:
            lo = mid
        else:
            hi = mid
    return {"fan": fan_uid, "target_airway": target_uid, "target_m3s": target_m3s,
            "speed_pct": round(mid, 3), "achieved_m3s": round(f_mid, 4), "iterations": it,
            "converged": abs(f_mid - target_m3s) <= tol,
            "note": "result is not saved to the model; apply it with edit_airways (Fan Speed)"}


# Radon progeny (short-lived daughters). Half-lives: DDEP / NNDC (Po-218 3.098 min,
# Pb-214 26.8 min, Bi-214 19.9 min; Po-214 164 us follows Bi-214). Rn-222 (3.82 d) decay is
# neglected over ventilation residence times.
_PROGENY_HALF_LIFE_MIN = (3.098, 26.8, 19.9)
# Equilibrium-equivalent concentration weights (EEC = sum w_i C_i), from the potential
# alpha energy of each daughter (UNSCEAR 2000, Annex B; ICRP 65).
_EEC_WEIGHTS = (0.105, 0.516, 0.379)
BQ_M3_EEC_PER_WL = 3700.0          # 1 WL = 1.3e5 MeV/l = 2.08e-5 J/m3 ~ 3700 Bq/m3 EEC
MJ_M3_PER_BQ_M3_EEC = 5.56e-6      # PAEC of 1 Bq/m3 EEC, mJ/m3 (ICRP 65 / ICRP 137)
HOURS_PER_WLM = 170.0              # 1 WLM = 1 WL for 170 h
ICRP137_MSV_PER_MJ_H_M3 = 3.0      # ICRP 137 (2017) dose coefficient, mines and most workplaces


def progeny_ratios(age_s: float) -> tuple[float, float, float]:
    """Activity of Po-218, Pb-214 and Bi-214 as a fraction of the radon activity after radon
    has been in the air for ``age_s`` seconds with no progeny at the start (Bateman ingrowth,
    no plate-out or removal)."""
    from scipy.linalg import expm
    if age_s <= 0:
        return 0.0, 0.0, 0.0
    lam = [math.log(2) / (h * 60.0) for h in _PROGENY_HALF_LIFE_MIN]
    # state [A1, A2, A3, A_Rn]; dA_i/dt = lam_i (A_{i-1} - A_i), A_Rn constant
    M = np.zeros((4, 4))
    M[0, 3], M[0, 0] = lam[0], -lam[0]
    M[1, 0], M[1, 1] = lam[1], -lam[1]
    M[2, 1], M[2, 2] = lam[2], -lam[2]
    x = expm(M * age_s) @ np.array([0.0, 0.0, 0.0, 1.0])
    return float(x[0]), float(x[1]), float(x[2])


def equilibrium_factor(age_s: float) -> float:
    """Equilibrium factor F = EEC / C_Rn for air of a given radon age."""
    return sum(w * a for w, a in zip(_EEC_WEIGHTS, progeny_ratios(age_s)))


def radon_dose(eec_bq_m3: float, hours_per_year: float = 2000.0,
               msv_per_mj_h_m3: float = ICRP137_MSV_PER_MJ_H_M3) -> dict:
    """Working level, WLM per year and effective dose (mSv/year) from an EEC in Bq/m3."""
    wl = eec_bq_m3 / BQ_M3_EEC_PER_WL
    exposure = eec_bq_m3 * MJ_M3_PER_BQ_M3_EEC * hours_per_year  # mJ h/m3
    return {"wl": wl, "wlm_year": wl * hours_per_year / HOURS_PER_WLM,
            "msv_year": exposure * msv_per_mj_h_m3}


def _ages(model: vsm.Model, flow: dict[str, float] | None = None, min_flow: float = 0.01):
    """Air age (s since intake, flow-weighted at junctions) at each airway's entry, the
    transit time through it, its downstream node and airflow: uid -> (age_in, t, v, q).
    Airways below min_flow (m3/s) do not feed the mixing: a near-stagnant dead end would
    otherwise bring its days-old air into the junction it leaks into."""
    net, N = thermo._network(model, flow)
    links, info = [], []
    for r, uid, a, b, q in net:
        u, v = (a, b) if q >= 0 else (b, a)
        aq = abs(q)
        t = model.num(r, "Area") * model.num(r, "Length") / aq if aq > thermo.MIN_MASSFLOW else 0.0
        if aq >= min_flow:
            links.append((u, v, aq, t))
        info.append((uid, u, v, aq, t, r))
    age = thermo._mix(N, links, {}, 0.0)
    return {uid: (float(age[u]), t, v, aq, r) for uid, u, v, aq, t, r in info}, N


def air_age(model: vsm.Model, flow: dict[str, float] | None = None,
            max_age_min: float | None = None, min_flow: float = 0.1, top: int = 20) -> dict:
    """Air age: minutes since the air entered the mine, at the exit of every airway.
    Transit time through an airway = Area x Length / Q; ages are flow-weighted where
    airflows meet (well mixed). Airways carrying less than min_flow are left out of the
    ranking (stagnant air has no meaningful age here). Exhaust age is the flow-weighted
    mean age leaving the mine through loose ends."""
    ages, N = _ages(model, flow, min(min_flow, 0.01))
    deg = [0] * N
    rows = []
    for uid, (a_in, t, v, q, r) in ages.items():
        rows.append((uid, a_in + t, t, q, v, r))
    for r_ in thermo._network(model, flow)[0]:
        deg[r_[2]] += 1
        deg[r_[3]] += 1
    ranked = sorted((x for x in rows if x[3] >= min_flow), key=lambda x: -x[1])

    def item(x):
        uid, age, t, q, _v, r = x
        return {"unique_no": uid, "name": model.value(r, "Branch Name"),
                "age_out_min": round(age / 60.0, 2), "transit_min": round(t / 60.0, 2),
                "airflow_m3s": round(q, 3)}
    out_q = sum(x[3] for x in rows if deg[x[4]] == 1 and x[3] >= min_flow)
    out_age = sum(x[3] * x[1] for x in rows if deg[x[4]] == 1 and x[3] >= min_flow)
    res = {"airways": len(rows), "oldest": [item(x) for x in ranked[:top]],
           "exhaust_mean_age_min": round(out_age / out_q / 60.0, 2) if out_q else None,
           "max_age_min": round(ranked[0][1] / 60.0, 2) if ranked else None,
           "ages_min": {x[0]: round(x[1] / 60.0, 3) for x in rows},
           "note": "plug flow in each airway, full mixing at junctions; recirculating air "
                   "keeps ageing round the loop, so ages there are large or unbounded"}
    if max_age_min is not None:
        over = [item(x) for x in ranked if x[1] / 60.0 > max_age_min]
        res.update({"limit_min": max_age_min, "over_limit": len(over), "over": over[:top]})
    return res


def radon_steady(model: vsm.Model, surface_bq_s_m2: dict[str, float] | None = None,
                 point_bq_s: dict[str, float] | None = None, hours_per_year: float = 2000.0,
                 msv_per_mj_h_m3: float = ICRP137_MSV_PER_MJ_H_M3) -> dict:
    """Steady-state radon in every airway: surface exhalation (Bq/s/m2 over the airway's
    wall area Perimeter x Length) plus point sources (Bq/s), carried by the airflow and
    mixed at junctions. Concentration in Bq/m3 and pCi/l (1 pCi/l = 37 Bq/m3). Radon decay
    along an airway is neglected (transit times are minutes).

    Progeny: the air age (residence time since intake, volume/flow accumulated along the
    path, flow-weighted at junctions) at each airway's exit gives the progeny ingrowth
    (Bateman, fresh air without progeny) and the equilibrium factor F. EEC = F x C_Rn,
    working level WL = EEC / 3700, effective dose with the ICRP 137 coefficient
    (3 mSv per mJ h/m3, ~10 mSv/WLM) over ``hours_per_year`` occupancy. Radon picked up late
    in the path has had less ingrowth than the air age suggests, and plate-out on walls is
    not modelled, so F (and the dose) is an upper estimate."""
    net, N = thermo._network(model, None)
    src_bq: dict[str, float] = {}
    for r, uid, _a, _b, _q in net:
        s = 0.0
        if surface_bq_s_m2 and uid in surface_bq_s_m2:
            s += surface_bq_s_m2[uid] * model.num(r, "Perimeter") * model.num(r, "Length")
        if point_bq_s and uid in point_bq_s:
            s += point_bq_s[uid]
        if s:
            src_bq[uid] = s
    ages, _N = _ages(model)
    links, info = [], []
    for r, uid, a, b, q in net:
        u, v = (a, b) if q >= 0 else (b, a)
        aq = abs(q)
        s = src_bq.get(uid, 0.0)
        inc = s / aq if aq > thermo.MIN_MASSFLOW and s else 0.0
        links.append((u, v, aq, inc))
        info.append((uid, u, aq, inc, ages[uid][1]))
    C = thermo._mix(N, links, {}, 0.0)
    out = {}
    for uid, u, aq, inc, t in info:
        c = float(C[u]) + inc
        age_s = ages[uid][0] + t
        f = equilibrium_factor(age_s)
        eec = f * c
        d = radon_dose(eec, hours_per_year, msv_per_mj_h_m3)
        out[uid] = {"bq_m3": round(c, 3), "pci_l": round(c / 37.0, 4), "airflow_m3s": round(aq, 4),
                    "air_age_min": round(age_s / 60.0, 3), "equilibrium_factor": round(f, 4),
                    "eec_bq_m3": round(eec, 3), "wl": round(d["wl"], 5),
                    "wlm_year": round(d["wlm_year"], 4), "msv_year": round(d["msv_year"], 3)}
    vals = out.values()
    return {"airways": out, "max_bq_m3": max((d["bq_m3"] for d in vals), default=0.0),
            "max_wl": max((d["wl"] for d in vals), default=0.0),
            "max_msv_year": max((d["msv_year"] for d in vals), default=0.0),
            "hours_per_year": hours_per_year, "msv_per_mj_h_m3": msv_per_mj_h_m3,
            "note": "steady state, well mixed at junctions; progeny from air age (Bateman, no "
                    "plate-out, radon assumed present from intake: F is an upper estimate); "
                    "dose ICRP 137, 1 WL = 3700 Bq/m3 EEC, 1 WLM = 170 WL h"}


def goal_seek_regulator(model: vsm.Model, regulator_uid: str, target_uid: str,
                        target_m3s: float | None = None, target_velocity: float | None = None,
                        target_pressure_pa: float | None = None, factor_min: float = 0.01, factor_max: float = 1e4, tol: float = 0.01,
                        max_iter: int = 60) -> dict:
    """Resistance factor on one airway (regulator, door, damper, or an airway being
    resized) that gives the target airflow, or the target velocity (m/s, times the
    airway's area), in another airway (Ventsim's Goal Seek, resistance mode). Bisection on
    log(factor); flow is assumed monotonic in the factor over the bracket."""
    if sum(x is not None for x in (target_m3s, target_velocity, target_pressure_pa)) != 1:
        raise ValueError("give exactly one of target_m3s, target_velocity, target_pressure_pa")
    base = solver.solve(model)
    uids = list(base["uid"])
    for u in (regulator_uid, target_uid):
        if u not in uids:
            raise ValueError(f"airway {u} is not in the simulated stage")
    k = uids.index(target_uid)
    row = next(r for r in model.rows() if model.value(r, "Unique No") == target_uid)
    if target_velocity is not None:
        target_m3s = abs(target_velocity) * model.num(row, "Area")
    pressure = target_pressure_pa is not None
    target = abs(float(target_pressure_pa if pressure else target_m3s))
    tol_ = tol * 10 if pressure else tol

    def flow(log_f: float) -> float:
        s = solver.solve(model, resistance_scale={regulator_uid: 10 ** log_f})
        q = float(s["Q"][k])
        if pressure:  # frictional / regulator pressure drop across the target airway
            return abs(s["branches"][k][2] * q * q)
        return abs(q)

    lo, hi = math.log10(factor_min), math.log10(factor_max)
    f_lo, f_hi = flow(lo), flow(hi)
    if not (min(f_lo, f_hi) <= target <= max(f_lo, f_hi)):
        unit = "Pa" if pressure else "m3/s"
        raise ValueError(f"target {target:.3f} {unit} is outside the range "
                         f"{min(f_lo, f_hi):.3f}-{max(f_lo, f_hi):.3f} {unit} for resistance "
                         f"factors {factor_min}-{factor_max}")
    rising = f_hi > f_lo
    it, mid, f_mid = 0, lo, f_lo
    for it in range(1, max_iter + 1):
        mid = 0.5 * (lo + hi)
        f_mid = flow(mid)
        if abs(f_mid - target) <= tol_:
            break
        if (f_mid < target) == rising:
            lo = mid
        else:
            hi = mid
    factor = 10 ** mid
    rrow = next(r for r in model.rows() if model.value(r, "Unique No") == regulator_uid)
    r0 = model.num(rrow, "Resistance Total")
    unit = "pa" if pressure else "m3s"
    return {"regulator": regulator_uid, "target_airway": target_uid,
            f"target_{unit}": round(target, 4), f"achieved_{unit}": round(f_mid, 4),
            "resistance_factor": round(factor, 5), "resistance_before": r0,
            "resistance_after": round(r0 * factor, 6), "iterations": it,
            "converged": abs(f_mid - target) <= tol_,
            "note": "not saved; apply with edit_airways (kFactor or Resistance) and confirm in "
                    "Ventsim. A factor below 1 means the airway must be opened up"}


def heat_sensitivity(model: vsm.Model, targets: list[str] | None = None, runs: int = 50,
                     spread_pct: float = 20.0, seed: int = 1) -> dict:
    """Monte Carlo on heat: each airway's heat input (as simulate_heat reads it) is
    multiplied by a uniform factor in 1 +/- spread_pct %, temperatures re-mixed, and the
    leaving wet and dry bulb statistics reported for the target airways (default: the 20
    hottest by wet bulb). Airflow is held."""
    if runs < 2 or runs > 1000:
        raise ValueError("runs must be between 2 and 1000")
    rng = random.Random(seed)
    base = thermo.temperatures(model)
    uids = [u for u, d in base.items() if d["heat_kw"]]
    tgt = targets or sorted((u for u, d in base.items() if d["massflow"] > 0.5),
                            key=lambda u: -base[u]["wb_out"])[:20]
    for t in tgt:
        if t not in base:
            raise ValueError(f"airway {t} is not in the simulated stage")
    wb: dict[str, list[float]] = {t: [] for t in tgt}
    db: dict[str, list[float]] = {t: [] for t in tgt}
    for _ in range(runs):
        extra = {u: base[u]["heat_kw"] * rng.uniform(-spread_pct, spread_pct) / 100.0
                 for u in uids}
        t_ = thermo.temperatures(model, None, extra)
        for t in tgt:
            wb[t].append(t_[t]["wb_out"])
            db[t].append(t_[t]["t_out"])
    out = {}
    for t in tgt:
        w, d = np.array(wb[t]), np.array(db[t])
        out[t] = {"wet_bulb_mean_C": round(float(w.mean()), 2),
                  "wet_bulb_std_C": round(float(w.std(ddof=1)), 3),
                  "wet_bulb_range_C": [round(float(w.min()), 2), round(float(w.max()), 2)],
                  "dry_bulb_mean_C": round(float(d.mean()), 2),
                  "dry_bulb_std_C": round(float(d.std(ddof=1)), 3)}
    return {"runs": runs, "spread_pct": spread_pct, "heat_sources": len(uids), "airways": out,
            "note": "uniform perturbation of every heat input, airflow fixed"}


def critical_path(model: vsm.Model, flow: dict[str, float] | None = None,
                  fan_uid: str | None = None, min_flow: float = 0.1, top: int = 20,
                  resistance_scale: dict[str, float] | None = None,
                  include_regulators: bool = False) -> dict:
    """Critical (index) path: the route from a loose intake end to a loose exhaust end,
    along the airflow, with the largest sum of frictional pressure drops. It sets the
    pressure the main fans must deliver; every other route has 'slack', the extra pressure
    drop (e.g. a regulator) it could take before it, too, raised the fan duty.

    Frictional drop per airway: |Pressure Branch| when the saved airflow is used and the
    file has it, otherwise Resistance Total x Q^2. fan_uid forces the path through one fan
    airway. Shock losses in junctions and natural ventilation are not added.

    Regulators, doors and stoppings (airways with a resistance preset, Resistance Type > 1,
    as energy_report counts them) are left out of the route drops unless
    include_regulators: in a balanced network every route between the same ends has the
    same total drop once they are counted (Kirchhoff's loop law), so the slack would be
    zero everywhere. Without them this is the free-split critical path; a regulator found
    on it wastes fan pressure."""
    net, N = thermo._network(model, flow)
    deg = [0] * N
    for _r, _u, a, b, _q in net:
        deg[a] += 1
        deg[b] += 1
    edges = []  # (u, v, uid, drop, q, row)
    regulator: dict[str, float] = {}  # drop of regulator / door airways, kept apart
    for r, uid, a, b, q in net:
        if abs(q) < min_flow:
            continue
        pb = model.num(r, "Pressure Branch")
        drop = abs(pb) if flow is None and pb else (
            model.num(r, "Resistance Total") * (resistance_scale or {}).get(uid, 1.0) * q * q)
        u, v = (a, b) if q > 0 else (b, a)
        rt = model.value(r, "Resistance Type")
        if not include_regulators and rt.isdigit() and int(rt) > 1:
            regulator[uid] = max(drop, 0.0)
            drop = 0.0
        edges.append((u, v, uid, max(drop, 0.0), abs(q), r))
    if fan_uid is not None and fan_uid not in {e[2] for e in edges}:
        raise ValueError(f"airway {fan_uid} carries no airflow in the simulated stage")
    # air going round a closed loop has no longest route: each loop is merged into one
    # node and its own airways are left out of the search (listed in airways_in_loops)
    comp = escape.strong_components([(e[0], e[1]) for e in edges])
    looped = sorted({e[2] for e in edges if comp[e[0]] == comp[e[1]]}, key=str)
    loop_nodes = {comp[e[0]] for e in edges if comp[e[0]] == comp[e[1]]}
    edges = [(comp[u], comp[v], *x) for u, v, *x in edges if comp[u] != comp[v]]
    if fan_uid is not None and fan_uid not in {e[2] for e in edges}:
        raise ValueError(f"airway {fan_uid} lies inside a recirculation loop")
    out_adj: dict[int, list[int]] = {}
    indeg = [0] * N
    for k, (u, v, *_x) in enumerate(edges):
        out_adj.setdefault(u, []).append(k)
        indeg[v] += 1
    order, stack = [], [n for n in range(N) if indeg[n] == 0]
    while stack:
        n = stack.pop()
        order.append(n)
        for k in out_adj.get(n, []):
            v = edges[k][1]
            indeg[v] -= 1
            if indeg[v] == 0:
                stack.append(v)
    sources = {e[0] for e in edges if deg[e[0]] == 1}
    sinks = {e[1] for e in edges if deg[e[1]] == 1}
    if not sources or not sinks:
        raise ValueError("no loose intake and exhaust ends carry airflow")
    NEG = -math.inf
    # longest drop from any intake end to each node, and from each node to an exhaust end
    to_n = [NEG] * N
    prev: dict[int, int] = {}
    for s in sources:
        to_n[s] = 0.0
    for n in order:
        if to_n[n] == NEG:
            continue
        for k in out_adj.get(n, []):
            v, d = edges[k][1], edges[k][3]
            if to_n[n] + d > to_n[v]:
                to_n[v] = to_n[n] + d
                prev[v] = k
    from_n = [NEG] * N
    nxt: dict[int, int] = {}
    for s in sinks:
        from_n[s] = 0.0
    for n in reversed(order):
        for k in out_adj.get(n, []):
            v, d = edges[k][1], edges[k][3]
            if from_n[v] != NEG and from_n[v] + d > from_n[n]:
                from_n[n] = from_n[v] + d
                nxt[n] = k
    through = {}
    for k, (u, v, uid, d, _q, _r) in enumerate(edges):
        if to_n[u] != NEG and from_n[v] != NEG:
            through[k] = to_n[u] + d + from_n[v]
    if fan_uid is not None:
        cand = [k for k in through if edges[k][2] == fan_uid]
        if not cand:
            raise ValueError(f"no intake-to-exhaust route passes airway {fan_uid}")
        best = cand[0]
    else:
        if not through:
            raise ValueError("no intake-to-exhaust route along the airflow")
        best = max(through, key=through.get)
    crit = through[best]
    # rebuild: back from the chosen airway's start, forward from its end
    seq = [best]
    n = edges[best][0]
    while n in prev:  # intake ends have no inflow, so this stops there
        k = prev[n]
        seq.insert(0, k)
        n = edges[k][0]
    n = edges[best][1]
    while n in nxt:
        k = nxt[n]
        seq.append(k)
        n = edges[k][1]
    profile, cum, fan_p = [], 0.0, 0.0
    for k in seq:
        u, v, uid, d, q, r = edges[k]
        cum += d
        is_fan = model.value(r, "Fan Type") not in ("", "0")
        pf = abs(model.num(r, "Pressure Fan")) if is_fan else 0.0
        fan_p += pf
        profile.append({"unique_no": uid, "name": model.value(r, "Branch Name"),
                        "quantity_m3s": round(q, 3), "drop_pa": round(d, 1),
                        "share_pct": round(100 * d / crit, 1) if crit else 0.0,
                        "cumulative_pa": round(cum, 1), "fan": is_fan,
                        **({"leaves_loop": True} if u in loop_nodes else {}),
                        **({"regulator_pa": round(regulator[uid], 1)} if uid in regulator else {}),
                        **({"fan_pressure_pa": round(pf, 1)} if is_fan else {})})
    on_path = {edges[k][2] for k in seq}
    slack = sorted(({"unique_no": edges[k][2], "name": model.value(edges[k][5], "Branch Name"),
                     "quantity_m3s": round(edges[k][4], 3),
                     "slack_pa": round(crit - t, 1)}
                    for k, t in through.items() if edges[k][2] not in on_path),
                   key=lambda x: -x["slack_pa"])
    return {"critical_drop_pa": round(crit, 1), "airways": len(seq),
            "length_m": round(sum(model.num(edges[k][5], "Length") for k in seq), 1),
            "fan_pressure_on_path_pa": round(fan_p, 1), "forced_fan": fan_uid,
            "regulators_counted": include_regulators,
            "regulator_pa_on_path": round(sum(regulator.get(edges[k][2], 0.0) for k in seq), 1),
            "path": profile,
            "largest_drops": sorted(profile, key=lambda x: -x["drop_pa"])[:top],
            "slack_most": slack[:top], "slack_least": slack[::-1][:top],
            "airways_in_loops": len(looped), "loop_airways": looped[:top],
            "loops_on_path": sum(1 for k in seq if edges[k][0] in loop_nodes),
            "note": "frictional drops only (no junction shock, no natural ventilation; "
                    "regulators/doors left out unless include_regulators); "
                    "slack = critical drop minus the largest route through that airway; "
                    "recirculation loops are crossed at no drop (their airways are listed). "
                    "An airway with slack can take a regulator of up to that pressure "
                    "without raising the fan duty"}


def system_curve(model: vsm.Model, fan_uid: str,
                 speeds: list[float] | None = None) -> dict:
    """Operating points of one fan over a range of speeds, each from a full network solve
    (the other fans and natural ventilation stay as they are), and the system resistance
    the fan sees: R_sys = fan static pressure / Q^2, fitted over the solved points as
    P = R_sys Q^2 + P0 (P0: pressure from the rest of the system, e.g. other fans or
    natural ventilation; negative when they help). Air power = P x Q."""
    speeds = sorted(speeds or [60.0, 70.0, 80.0, 90.0, 100.0, 110.0, 120.0])
    if any(s <= 0 for s in speeds):
        raise ValueError("speeds must be positive (% of curve speed)")
    base = solver.solve(model)
    uids = list(base["uid"])
    if fan_uid not in uids:
        raise ValueError(f"airway {fan_uid} is not in the simulated stage")
    k = uids.index(fan_uid)
    if base["branches"][k][3] is None:
        raise ValueError(f"airway {fan_uid} has no fan curve")
    row = base["branches"][k][8]
    s0 = model.num(row, "Fan Speed", 100.0) or 100.0
    sign = 1.0 if float(base["Q"][k]) >= 0 else -1.0
    pts = []
    for s in speeds:
        sol = solver.solve(model, fan_speed={fan_uid: s})
        i, j, R, _c, n, _u, _a, _b, _r, _qf, nv = sol["branches"][k]
        q = float(sol["Q"][k])
        p_fan = R * q * abs(q) - (float(sol["P"][i]) - float(sol["P"][j]) + nv)
        pts.append({"speed_pct": s, "airflow_m3s": round(q, 3),
                    "airflow_per_fan_m3s": round(q / n, 3),
                    "fan_pressure_pa": round(p_fan, 1),
                    "air_power_kw": round(p_fan * abs(q) / 1000.0, 2),
                    "converged": sol["residual"] < 0.05,
                    **({"reversed": True} if q * sign < 0 else {})})
    # a reversed fan (e.g. overpowered by fans in parallel) is off the system curve
    ok = [p for p in pts if p["airflow_m3s"] * sign > 1e-3]
    fit = None
    if len(ok) >= 2:
        A = np.array([[p["airflow_m3s"] ** 2, 1.0] for p in ok])
        y = np.array([p["fan_pressure_pa"] for p in ok])
        (r_sys, p0), *_ = np.linalg.lstsq(A, y, rcond=None)
        resid = y - A @ np.array([r_sys, p0])
        fit = {"r_sys_ns2_m8": round(float(r_sys), 6), "p0_pa": round(float(p0), 1),
               "max_misfit_pa": round(float(np.max(np.abs(resid))), 1)}
    return {"fan": fan_uid, "name": model.value(row, "Branch Name"),
            "current_speed_pct": s0, "points": pts, "system_curve": fit,
            "reversed_points": sum(1 for p in pts if p.get("reversed")),
            "note": "each point is a full re-solve with the what_if solver (affinity laws, "
                    "saved densities); the fitted curve is what this fan sees with the rest "
                    "of the network unchanged. Speeds beyond the fan's rating are not checked"}


def regulator_balance(model: vsm.Model, targets: dict[str, float]) -> dict:
    """Regulators for several target airflows at once (Ventsim's fixed quantity method):
    each target airway is forced to its airflow (m3/s, in its saved direction), the
    network solved, and the pressure the airway has beyond its own friction is what a
    regulator must take: dP = (P_in - P_out + NVP) - R Q^2, R_reg = dP / Q^2. A negative dP
    means regulators cannot give that airflow: the airway needs a booster (or the fans
    more pressure). When all are regulators, the network is solved again with them in
    place (no fixed flows) to check the airflows they give and the new fan duties."""
    if not targets:
        raise ValueError("give at least one target airway and airflow")
    base = solver.solve(model)
    uids = list(base["uid"])
    sign, fixed = {}, {}
    for u, q in targets.items():
        if u not in uids:
            raise ValueError(f"airway {u} is not in the simulated stage")
        k = uids.index(u)
        if base["branches"][k][3] is not None:
            raise ValueError(f"airway {u} has a fan; target a plain airway")
        if q <= 0:
            raise ValueError("target airflows must be positive (saved direction)")
        sign[u] = -1.0 if float(base["Q"][k]) < 0 else 1.0
        fixed[u] = sign[u] * float(q)
    sol = solver.solve(model, fixed_flow=fixed)
    regs, boosters, scale = [], [], {}
    for u in targets:
        k = uids.index(u)
        i, j, R, _c, _n, _u, _a, _b, r, _qf, nv = sol["branches"][k]
        q = fixed[u]
        avail = (float(sol["P"][i]) - float(sol["P"][j]) + nv) * sign[u]
        friction = R * q * q
        dp = avail - friction
        d = {"unique_no": u, "name": model.value(r, "Branch Name"),
             "airflow_before_m3s": round(abs(float(base["Q"][k])), 3),
             "target_m3s": round(abs(q), 3), "friction_pa": round(friction, 1)}
        if dp >= 0:
            r_add = dp / (q * q)
            scale[u] = (R + r_add) / R
            d.update({"regulator_pa": round(dp, 1), "regulator_r_ns2_m8": round(r_add, 6),
                      "resistance_factor": round(scale[u], 4),
                      "opening_m2": round(_orifice_area(r_add, model.num(r, "Area")), 3)})
            regs.append(d)
        else:
            d.update({"booster_pa": round(-dp, 1)})
            boosters.append(d)
    fans = [k for k, b in enumerate(base["branches"]) if b[3] is not None]

    def fan_state(s):
        return {uids[k]: round(abs(float(s["Q"][k])), 3) for k in fans}
    out = {"regulators": regs, "boosters_needed": boosters,
           "fan_airflow_before_m3s": fan_state(base),
           "fan_airflow_fixed_m3s": fan_state(sol), "converged": sol["residual"] < 0.05}
    if not boosters:
        chk = solver.solve(model, resistance_scale=scale)
        out["check"] = {u: round(abs(float(chk["Q"][uids.index(u)])), 3) for u in targets}
        out["fan_airflow_after_m3s"] = fan_state(chk)
    out["note"] = ("not saved: add the regulators with edit_airways ('Added Resistance' or "
                   "resistance_scale in what_if) and confirm in Ventsim. Opening as in "
                   "size_regulator (McPherson, standard air); a booster means regulators alone cannot "
                   "reach that airflow. Targets on airways in series split the pressure "
                   "arbitrarily: one regulator for the series is enough")
    return out



def _orifice_area(r_add: float, airway_area: float) -> float:
    """Regulator opening for an added resistance, as size_regulator gives it (McPherson,
    standard air): A_o = A / (1 + 0.759 A sqrt(R_add))."""
    if r_add <= 0 or airway_area <= 0:
        return airway_area
    return airway_area / (1.0 + 0.759 * airway_area * math.sqrt(r_add))


MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")


def seasonal_climate(model, summer_db: float, summer_wb: float, winter_db: float,
                     winter_wb: float, hottest_month: int = 7, flow=None,
                     rock_temp: float | None = None, targets: list[str] | None = None,
                     wb_limit: float | None = None, min_flow: float = 0.5) -> dict:
    """Month by month underground climate over a year (Ventsim's annual flywheel, steady
    form): the surface dry and wet bulb follow a cosine between the winter and summer
    values, peaking in ``hottest_month``; each month is solved as a steady state. The rock
    heat responds to the air temperature (rock.py) when the airways have a virgin rock
    temperature or ``rock_temp`` is given, measured from the saved climate: in summer the
    rock takes heat up, in winter it gives it back. The rock's stored heat from earlier
    months (thermal lag) is not carried over, so the swing underground is an upper bound."""
    if not 1 <= hottest_month <= 12:
        raise ValueError("hottest_month must be 1..12")
    if summer_wb > summer_db or winter_wb > winter_db:
        raise ValueError("wet bulb cannot be above dry bulb")
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    has_rock = rock_temp is not None or any(
        model.num(r, "Rock VRT1") > 0 or model.num(r, "Rock VRT2") > 0 for r in rows.values())
    mid_db, amp_db = (summer_db + winter_db) / 2, (summer_db - winter_db) / 2
    mid_wb, amp_wb = (summer_wb + winter_wb) / 2, (summer_wb - winter_wb) / 2

    def solve(db, wb):
        if has_rock:
            return thermo.temperatures_with_rock(model, flow, None, db, None, rock_temp,
                                                 surface_wb=wb, reference_saved_surface=True)
        return thermo.temperatures(model, flow, None, db, None, wb)

    months = []
    for i in range(12):
        c = math.cos(2 * math.pi * (i + 1 - hottest_month) / 12)
        db, wb = mid_db + amp_db * c, mid_wb + amp_wb * c
        months.append((MONTHS[i], db, min(wb, db), solve(db, min(wb, db))))
    peak = max(months, key=lambda m: m[1])[3]
    moving = [u for u, d in peak.items() if d["massflow"] > min_flow * 1.2]
    if targets:
        tg = [str(t) for t in targets if str(t) in peak]
        missing = [str(t) for t in targets if str(t) not in peak]
    else:
        tg = sorted(moving, key=lambda u: -peak[u]["wb_out"])[:5]
        missing = []
    table = []
    for name, db, wb, t in months:
        row = {"month": name, "surface_db_C": round(db, 1), "surface_wb_C": round(wb, 1),
               "max_wb_C": round(max(t[u]["wb_out"] for u in moving), 2) if moving else None,
               "targets_wb_C": {u: round(t[u]["wb_out"], 2) for u in tg},
               "targets_db_C": {u: round(t[u]["t_out"], 2) for u in tg}}
        if wb_limit is not None:
            row["airways_over_wb_limit"] = sum(1 for u in moving if t[u]["wb_out"] > wb_limit)
        table.append(row)
    out = {"months": table, "targets": {u: model.value(rows[u], "Branch Name") for u in tg},
           "rock_response": has_rock,
           "underground_swing_wb_C": {u: round(max(r["targets_wb_C"][u] for r in table)
                                              - min(r["targets_wb_C"][u] for r in table), 2)
                                      for u in tg},
           "note": "each month a steady state; the rock's thermal lag between months is "
                   "not modelled, so the underground swing is an upper bound"}
    if missing:
        out["targets_not_found"] = missing
    if wb_limit is not None:
        out["months_over_wb_limit"] = [r["month"] for r in table if r["airways_over_wb_limit"]]
    return out


GOAL_QUANTITIES = ("airflow", "velocity", "wet_bulb", "dry_bulb", "gas_ppm")
GOAL_SETTINGS = ("fan_speed", "resistance", "heat_kw", "cooling_kw")


def goal_seek_any(model, adjust: str, adjust_uid: str, quantity: str, target_uid: str,
                  value: float, lo: float, hi: float, gas_sources_m3s=None,
                  tol: float | None = None, max_iter: int = 40) -> dict:
    """Goal seek with more settings and targets (Ventsim's Goal Seek): set ``adjust``
    (fan_speed %, resistance factor, heat_kw or cooling_kw added) on ``adjust_uid`` so that
    ``quantity`` (airflow, velocity, wet_bulb, dry_bulb, gas_ppm) leaving ``target_uid``
    reaches ``value``. Bisection between lo and hi (log scale for resistance); the target
    is assumed monotonic in the setting over the bracket."""
    if adjust not in GOAL_SETTINGS:
        raise ValueError(f"adjust must be one of {GOAL_SETTINGS}")
    if quantity not in GOAL_QUANTITIES:
        raise ValueError(f"quantity must be one of {GOAL_QUANTITIES}")
    if quantity == "gas_ppm" and not gas_sources_m3s:
        raise ValueError("gas_ppm needs gas_sources_m3s")
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    for u in (adjust_uid, target_uid):
        if u not in rows:
            raise ValueError(f"airway {u} not in the model")
    if lo >= hi:
        raise ValueError("lo must be below hi")
    if adjust == "resistance" and lo <= 0:
        raise ValueError("resistance factors must be positive")
    area = model.num(rows[target_uid], "Area")
    flow_saved = None
    if adjust in ("heat_kw", "cooling_kw"):
        flow_saved = {u: model.num(r, "Quantity") for u, r in rows.items()}

    def evaluate(x: float) -> float:
        if adjust == "fan_speed":
            s = solver.solve(model, fan_speed={adjust_uid: x})
            flow = dict(zip(s["uid"], map(float, s["Q"])))
        elif adjust == "resistance":
            s = solver.solve(model, resistance_scale={adjust_uid: x})
            flow = dict(zip(s["uid"], map(float, s["Q"])))
        else:
            flow = flow_saved
        if quantity == "airflow":
            return abs(flow[target_uid])
        if quantity == "velocity":
            return abs(flow[target_uid]) / area if area > 0 else 0.0
        if quantity in ("wet_bulb", "dry_bulb"):
            extra = {adjust_uid: x if adjust == "heat_kw" else -x} \
                if adjust in ("heat_kw", "cooling_kw") else None
            t = thermo.temperatures(model, None if flow is flow_saved else flow, extra)
            return t[target_uid]["wb_out" if quantity == "wet_bulb" else "t_out"]
        c = thermo.concentrations(model, gas_sources_m3s, None if flow is flow_saved else flow)
        return c[target_uid]["c_out"] * 1e6

    tol = tol if tol is not None else {"airflow": 0.01, "velocity": 0.005, "wet_bulb": 0.01,
                                       "dry_bulb": 0.01, "gas_ppm": 0.5}[quantity]
    log = adjust == "resistance"
    a, b = (math.log(lo), math.log(hi)) if log else (lo, hi)
    fa, fb = evaluate(lo), evaluate(hi)
    if not min(fa, fb) - tol <= value <= max(fa, fb) + tol:
        raise ValueError(f"target {value} is outside {min(fa, fb):.3f}-{max(fa, fb):.3f} "
                         f"over {adjust} {lo}-{hi}")
    rising = fb > fa
    x, fx, it = lo, fa, 0
    for it in range(1, max_iter + 1):
        m_ = 0.5 * (a + b)
        x = math.exp(m_) if log else m_
        fx = evaluate(x)
        if abs(fx - value) <= tol:
            break
        if (fx < value) == rising:
            a = m_
        else:
            b = m_
    return {"adjust": adjust, "adjust_airway": adjust_uid, "quantity": quantity,
            "target_airway": target_uid, "target": value, "setting": round(x, 4),
            "achieved": round(fx, 4), "iterations": it, "converged": abs(fx - value) <= tol,
            "note": "not saved to the model; heat and cooling are solved with the saved "
                    "airflow, fan speed and resistance re-solve the airflow (heat unchanged)"}


def _reg_resistance(pct: float, frame_area: float, airway_area: float,
                    curve: list[tuple[float, float]] | None, density: float) -> float:
    """Added resistance (Ns2/m8) of a regulator at ``pct`` % open. With a curve of
    (opening %, shock factor X) points: R = X rho / (2 A_frame^2), X interpolated linearly.
    Without: a sliding door or drop-board orifice, opening = frame area x pct (McPherson,
    as size_regulator)."""
    if curve:
        pts = sorted(curve)
        if pct <= pts[0][0]:
            x = pts[0][1]
        elif pct >= pts[-1][0]:
            x = pts[-1][1]
        else:
            x = next(x0 + (x1 - x0) * (pct - p0) / (p1 - p0)
                     for (p0, x0), (p1, x1) in zip(pts, pts[1:]) if p0 <= pct <= p1)
        return max(x, 0.0) * density / (2.0 * frame_area ** 2)
    a_o = frame_area * pct / 100.0
    if a_o >= airway_area:
        return 0.0
    return ((airway_area / a_o - 1.0) / (0.759 * airway_area)) ** 2 * density / 1.2


def regulator_curve(model, uid: str, frame_area: float | None = None,
                    curve: list[list[float]] | None = None, density: float = 1.2,
                    target_airflow: float | None = None,
                    openings: list[float] | None = None) -> dict:
    """Airflow in airway ``uid`` against the opening of a regulator placed in it, and the
    opening for ``target_airflow`` (Ventsim's regulator database: frame size, opening-shock
    curve). frame_area defaults to the airway area."""
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    if uid not in rows:
        raise ValueError(f"airway {uid} not in the model")
    area = model.num(rows[uid], "Area")
    frame = float(frame_area) if frame_area else area
    if frame <= 0 or area <= 0:
        raise ValueError("airway and regulator areas must be positive")
    if frame > area:
        raise ValueError("the regulator frame cannot be larger than the airway")
    pts = [(float(p), float(x)) for p, x in curve] if curve else None
    if pts and any(x < 0 for _p, x in pts):
        raise ValueError("shock factors must not be negative")
    base = solver.solve(model)
    if uid not in base["uid"]:
        raise ValueError(f"airway {uid} is not in the simulated stage")
    k = base["uid"].index(uid)
    R0 = base["branches"][k][2]

    def q_at(pct: float) -> tuple[float, float]:
        r_add = _reg_resistance(pct, frame, area, pts, density)
        if R0 <= 0:
            raise ValueError("airway has no resistance to scale")
        s = solver.solve(model, resistance_scale={uid: (R0 + r_add) / R0})
        return abs(float(s["Q"][k])), r_add

    table = []
    for pct in openings or [5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]:
        q, r_add = q_at(float(pct))
        table.append({"open_pct": pct, "added_resistance_Ns2m8": float(f"{r_add:.5g}"),
                      "airflow_m3s": round(q, 3), "pressure_drop_pa": round(r_add * q * q, 1)})
    out = {"Unique No": uid, "airway_area_m2": area, "frame_area_m2": frame,
           "type": "curve" if pts else "sliding door / orifice",
           "airflow_without_m3s": round(abs(float(base["Q"][k])), 3), "curve": table}
    if target_airflow is not None:
        t = abs(float(target_airflow))
        lo, hi = 0.5, 100.0
        q_lo, q_hi = q_at(lo)[0], q_at(hi)[0]
        if t > q_hi + 1e-3:
            out["opening"] = {"reachable": False,
                              "reason": f"fully open gives {q_hi:.2f} m3/s; a larger frame or "
                                        "less resistance elsewhere is needed"}
        elif t < q_lo - 1e-3:
            out["opening"] = {"reachable": False,
                              "reason": f"even {lo} % open passes {q_lo:.2f} m3/s"}
        else:
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                q, r_add = q_at(mid)
                if abs(q - t) <= max(1e-3, 1e-4 * t):
                    break
                lo, hi = (mid, hi) if q < t else (lo, mid)
            out["opening"] = {"reachable": True, "open_pct": round(mid, 2),
                              "airflow_m3s": round(q, 3),
                              "added_resistance_Ns2m8": float(f"{r_add:.5g}"),
                              "pressure_drop_pa": round(r_add * q * q, 1)}
    return out

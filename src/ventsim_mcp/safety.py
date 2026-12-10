"""Emergency checks: escape while smoke spreads, and the loss of one fan (N-1).

Escape under smoke (experimental): smoke or gas from a release (a fire's CO, an outburst)
is carried over the airflow in time (``transient``). An airway is walkable only if a
person can walk all the way through it before any part of it is above the tenability
limit. A backward search gives every junction the latest time a person can leave it and
still reach the surface or a refuge in clear air; a person in the middle of an airway at
the evacuation start (alarm and reaction delay) is safe when that time is not yet past.
People are not slowed by smoke because they never enter it; self-rescuer travel through
smoke is not modelled.

Fan failure (N-1): every running fan is switched off in turn and the network is re-solved;
the airways that lose air, reverse or start to recirculate are listed per fan.
"""
from __future__ import annotations

import heapq
import itertools
import math
from collections import defaultdict

from . import escape, natural, solver, transient, vsm

INF = math.inf


def _active(model: vsm.Model):
    mask = vsm.active_mask(model)
    rows = [r for r, k in zip(model.rows(), mask) if k]
    ends = [e for e, k in zip(vsm.node_ids(model), mask) if k]
    return rows, ends


def latest_departure(model: vsm.Model, deadline: dict[str, float], walk_speed: float,
                     blocked: set[str] | None = None):
    """Latest time a person may leave each junction and still reach safety, walking only
    through airways before their ``deadline`` (s; INF = never smoke-logged). Returns
    (latest time per node, next airway and node towards safety per node, airway info)."""
    rows, ends = _active(model)
    imp = escape.impassable_types(model)
    blocked = blocked or set()
    adj = defaultdict(list)
    info = {}
    for r, (a, b) in zip(rows, ends):
        uid = model.value(r, "Unique No")
        L = max(model.num(r, "Length"), 0.0)
        refuge = bool(escape._int(model, r, "Branch Flags2") & escape.REFUGE_FLAG2)
        walk = model.value(r, "Resistance Type") not in imp and uid not in blocked
        info[uid] = {"a": a, "b": b, "L": L, "refuge": refuge, "walk": walk, "row": r}
        if walk:
            adj[a].append((b, uid))
            adj[b].append((a, uid))
    ld: dict[int, float] = {}
    nxt: dict[int, tuple[str, int | None]] = {}
    for n in escape.open_nodes(model, rows, ends):
        ld[n] = INF
        nxt[n] = ("surface", None)
    for uid, x in info.items():
        if x["refuge"] and x["walk"]:
            t = deadline.get(uid, INF) - x["L"] / 2 / walk_speed
            for n in (x["a"], x["b"]):
                if t > ld.get(n, -INF):
                    ld[n] = t
                    nxt[n] = (uid, None)  # the refuge itself
    heap = [(-t, n) for n, t in ld.items()]
    heapq.heapify(heap)
    done = set()
    while heap:
        t, n = heapq.heappop(heap)
        t = -t
        if n in done or t < ld.get(n, -INF):
            continue
        done.add(n)
        for v, uid in adj[n]:
            x = info[uid]
            cand = min(deadline.get(uid, INF), t) - x["L"] / walk_speed
            if cand > ld.get(v, -INF):
                ld[v] = cand
                nxt[v] = (uid, n)
                heapq.heappush(heap, (-cand, v))
    return ld, nxt, info


def _route(nxt, node, limit=500) -> list[str]:
    out = []
    while node is not None and len(out) < limit:
        step = nxt.get(node)
        if step is None:
            break
        uid, node = step
        out.append(uid)
    return out


def _safe_seeds(model, info):
    """Safe places: surface connections (0 m) and the middle of refuge airways."""
    rows, ends = _active(model)
    seeds = {n: (0.0, ("surface", None)) for n in escape.open_nodes(model, rows, ends)}
    for uid, x in info.items():
        if x["refuge"] and x["walk"]:
            for n in (x["a"], x["b"]):
                if x["L"] / 2 < seeds.get(n, (INF,))[0]:
                    seeds[n] = (x["L"] / 2, (uid, None))
    return seeds


def _adj(info):
    adj = defaultdict(list)
    for uid, x in info.items():
        if x["walk"]:
            adj[x["a"]].append((x["b"], uid))
            adj[x["b"]].append((x["a"], uid))
    return adj


def shortest_to_safety(info, seeds):
    """Clear-air distance from every junction to safety, and the next step on that route."""
    adj = _adj(info)
    dist = {n: d for n, (d, _s) in seeds.items()}
    nxt = {n: s for n, (_d, s) in seeds.items()}
    h = [(d, n) for n, d in dist.items()]
    heapq.heapify(h)
    while h:
        d, n = heapq.heappop(h)
        if d > dist.get(n, INF):
            continue
        for v, uid in adj[n]:
            nd = d + info[uid]["L"]
            if nd < dist.get(v, INF):
                dist[v] = nd
                nxt[v] = (uid, n)
                heapq.heappush(h, (nd, v))
    return dist, nxt


def _walk(info, deadline, route, t, v):
    """Arrival time walking ``route`` from time t, or None if smoke gets there first."""
    for uid in route:
        if uid == "surface":
            return t
        x = info[uid]
        t += (x["L"] / 2 if x["refuge"] else x["L"]) / v
        if t > deadline.get(uid, INF):
            return None
    return t


def earliest_route(info, seeds, deadline, start_nodes: dict[int, float], v: float):
    """Shortest route to safety that never walks into smoke: earliest-arrival search from the
    start junctions ({node: time there}); with constant speed earliest = shortest."""
    adj = _adj(info)
    best = dict(start_nodes)
    prev: dict[int, tuple[str, int] | None] = {n: None for n in start_nodes}
    h = [(t, n) for n, t in start_nodes.items()]
    heapq.heapify(h)
    goal, goal_t = None, INF
    while h:
        t, n = heapq.heappop(h)
        if t > best.get(n, INF) or t >= goal_t:
            continue
        if n in seeds:
            d, (uid, _x) = seeds[n]
            ta = t + d / v
            if ta <= deadline.get(uid, INF) and ta < goal_t:
                goal, goal_t = n, ta
        for w, uid in adj[n]:
            ta = t + info[uid]["L"] / v
            if ta <= deadline.get(uid, INF) and ta < best.get(w, INF):
                best[w] = ta
                prev[w] = (uid, n)
                heapq.heappush(h, (ta, w))
    if goal is None:
        return None
    route, n = [], goal
    while prev.get(n) is not None:
        uid, n = prev[n]
        route.append(uid)
    route.reverse()
    return route + [seeds[goal][1][0]], goal_t, n


def escape_under_smoke(model: vsm.Model, source: str, gas_m3s: float, threshold_ppm: float,
                       heat_kw: float = 0.0, delay_s: float = 120.0, walk_speed: float = 1.0,
                       duration_s: float = 3600.0, dispersion: float = 0.3,
                       flow: dict[str, float] | None = None, people: list[str] | None = None,
                       limit: int = 30) -> dict:
    """Escape from every airway (or the ``people`` airways) while gas from ``source`` spreads.
    ``heat_kw`` > 0 re-solves the airflow with the fire's buoyancy first."""
    if gas_m3s <= 0 or threshold_ppm <= 0 or walk_speed <= 0:
        raise ValueError("gas_m3s, threshold_ppm and walk_speed must be positive")
    fire = None
    if heat_kw > 0:
        fire = natural.heat_coupled(model, {source: float(heat_kw)})
        flow = fire["flow"]
    tr = transient.simulate(model, flow, [{"airway": source, "rate_m3s": gas_m3s}],
                            duration_s=duration_s, threshold_ppm=threshold_ppm,
                            dispersion=dispersion, first_any_cell=True)
    deadline = {u: (INF if t is None else t) for u, t in tr["first_any_above_s"].items()}
    deadline[source] = 0.0
    v = walk_speed
    ld, _nxt, info = latest_departure(model, deadline, v)
    seeds = _safe_seeds(model, info)
    cdist, cnxt = shortest_to_safety(info, seeds)
    starts = [str(u) for u in people] if people else [u for u, x in info.items() if x["walk"]]
    for u in starts:
        if u not in info:
            raise ValueError(f"airway {u} not in the simulated stage")
    safe, trapped, changed, margins = [], [], [], []
    for u in starts:
        x = info[u]
        if u == source:
            continue
        name = model.value(x["row"], "Branch Name")
        if x["refuge"]:
            safe.append(u)
            continue
        half = x["L"] / 2
        t_out = delay_s + half / v
        best = max(min(deadline.get(u, INF), ld.get(n, -INF)) - t_out for n in (x["a"], x["b"]))
        item = {"Unique No": u, "Branch Name": name,
                "smoke_arrives_s": None if deadline.get(u, INF) == INF else round(deadline[u], 1)}
        if best < 0:
            item["reason"] = ("smoke-logged before the evacuation starts or before they leave it"
                              if deadline.get(u, INF) <= t_out else "every route is cut by smoke")
            trapped.append(item)
            continue
        # clear-air route; if smoke cuts it, the shortest route that stays in clear air
        end = min((x["a"], x["b"]), key=lambda n: cdist.get(n, INF))
        clear_m = half + cdist.get(end, INF)
        clear_route = _route(cnxt, end)
        t_arr = _walk(info, deadline, clear_route, t_out, v) if clear_m < INF else None
        if t_arr is not None and t_out <= deadline.get(u, INF):
            route, length = clear_route, clear_m
        else:
            found = earliest_route(info, seeds, deadline, {x["a"]: t_out, x["b"]: t_out}, v)
            if found is None:  # numerical edge: the latest-departure search was optimistic
                item["reason"] = "every route is cut by smoke"
                trapped.append(item)
                continue
            route, t_arr, _n = found
            length = (t_arr - delay_s) * v
        item.update({"margin_s": None if best == INF else round(best, 1),
                     "route_m": round(length, 1),
                     "clear_air_route_m": None if clear_m == INF else round(clear_m, 1),
                     "escape_time_s": round(delay_s + length / v, 1),
                     "route": route[:40],
                     "ends_at": "surface" if route and route[-1] == "surface" else "refuge"})
        safe.append(u)
        if clear_m < INF and length > clear_m + 1.0:
            changed.append(item)
        if best != INF:
            margins.append(item)
    margins.sort(key=lambda i: i["margin_s"])
    changed.sort(key=lambda i: -(i["route_m"] - (i["clear_air_route_m"] or 0)))
    out = {"source": source, "gas_m3s": gas_m3s, "threshold_ppm": threshold_ppm,
           "delay_s": delay_s, "walk_speed_ms": walk_speed, "duration_s": duration_s,
           "airways_assessed": len([u for u in starts if u != source]),
           "safe": len(safe), "trapped": len(trapped),
           "route_changed_by_smoke": len(changed),
           "airways_smoke_logged": sum(1 for t in deadline.values() if t < INF),
           "trapped_airways": trapped[:limit],
           "tightest_margins": margins[:limit],
           "route_changes": changed[:limit],
           "note": ("experimental: steady airflow during the spread (re-solved once for the fire's "
                    "buoyancy when heat_kw > 0), no smoke layering or throttling, people never "
                    "enter air above the limit (no self-rescuer travel), refuges assumed sealed. "
                    "Smoke that has not arrived by duration_s counts as never arriving. Routes "
                    "end with 'surface' or the refuge airway.")}
    if fire is not None:
        out["airflow"] = {"iterations": fire["iterations"], "converged": fire["converged"],
                          "unsettled_airways": fire["unsettled"][:limit]}
    return out


def _fed_co(ppm: float, dt_min: float) -> float:
    """Purser / ISO 13571 fractional effective dose of CO for light work: 35 000 ppm.min
    incapacitates (exponent 1.036)."""
    return (ppm ** 1.036) / 35000.0 * dt_min if ppm > 0 else 0.0


def escape_exposure(model: vsm.Model, source: str, gas_m3s: float, heat_kw: float = 0.0,
                    delay_s: float = 120.0, walk_speed: float = 1.0, duration_s: float = 3600.0,
                    dispersion: float = 0.3, flow: dict[str, float] | None = None,
                    people: list[str] | None = None, stel_ppm: float = 100.0,
                    fed_limit: float = 0.3, self_rescuer_min: float = 0.0,
                    don_ppm: float = 50.0, record_s: float = 10.0, limit: int = 30) -> dict:
    """Gas taken in by people who walk their usual (shortest, clear-air) escape route while
    gas from ``source`` spreads: peak and 15-minute average ppm met on the way, ppm.min dose
    and the CO fractional effective dose (FED, Purser / ISO 13571). A self-rescuer, if
    given, is put on when the air first goes above ``don_ppm`` and protects for
    ``self_rescuer_min`` minutes. The concentration in an airway is taken as its outlet
    concentration at that time (cells are mixed along the airway)."""
    if gas_m3s <= 0 or walk_speed <= 0 or record_s <= 0:
        raise ValueError("gas_m3s, walk_speed and record_s must be positive")
    fire = None
    if heat_kw > 0:
        fire = natural.heat_coupled(model, {source: float(heat_kw)})
        flow = fire["flow"]
    _ld, _nxt, info = latest_departure(model, {}, walk_speed)
    if source not in info:
        raise ValueError(f"source {source} not in the simulated stage")
    seeds = _safe_seeds(model, info)
    cdist, cnxt = shortest_to_safety(info, seeds)
    starts = [str(u) for u in people] if people else [u for u, x in info.items() if x["walk"]]
    for u in starts:
        if u not in info:
            raise ValueError(f"airway {u} not in the simulated stage")
    plans = {}
    for u in starts:
        x = info[u]
        if x["refuge"] or not x["walk"]:
            continue
        end = min((x["a"], x["b"]), key=lambda n: cdist.get(n, INF))
        if cdist.get(end, INF) == INF:
            plans[u] = None
            continue
        route = _route(cnxt, end)
        legs = [(u, x["L"] / 2)]
        for w in route:
            if w == "surface":
                break
            legs.append((w, info[w]["L"] / 2 if info[w]["refuge"] else info[w]["L"]))
        plans[u] = (route, legs, x["L"] / 2 + cdist[end])
    watch = sorted({w for p in plans.values() if p for w, _L in p[1]})
    tr = transient.simulate(model, flow, [{"airway": source, "rate_m3s": gas_m3s}],
                            duration_s=duration_s, dispersion=dispersion, monitor=watch,
                            record_every_s=record_s) if watch else None
    ht = [0.0] + (tr["history_time_s"] if tr else [])
    hist = {w: [0.0] + v for w, v in (tr["history_ppm"] if tr else {}).items()}

    def conc(w, t):
        h = hist.get(w)
        if not h or info[w]["refuge"]:
            return 0.0  # refuge air taken as clean (sealed)
        if t >= ht[-1]:
            return h[-1]
        i = min(int(t // record_s), len(ht) - 2)
        while i > 0 and ht[i] > t:
            i -= 1
        while i < len(ht) - 2 and ht[i + 1] < t:
            i += 1
        f = (t - ht[i]) / max(ht[i + 1] - ht[i], 1e-9)
        return h[i] + f * (h[i + 1] - h[i])

    step = min(record_s, 5.0)
    rows_out, no_route = [], []
    for u, p in plans.items():
        name = model.value(info[u]["row"], "Branch Name")
        if p is None:
            no_route.append({"Unique No": u, "Branch Name": name})
            continue
        route, legs, length = p
        t = delay_s
        dose = fed = peak = 0.0
        series = []  # (t, ppm breathed)
        donned, sr_end = False, -1.0
        for w, L in legs:
            dur = L / walk_speed
            n = max(1, int(math.ceil(dur / step)))
            dt = dur / n
            for k in range(n):
                tm = t + (k + 0.5) * dt
                c = conc(w, tm)
                peak = max(peak, c)
                if self_rescuer_min > 0 and not donned and c > don_ppm:
                    donned, sr_end = True, tm + 60.0 * self_rescuer_min
                breathed = 0.0 if donned and tm <= sr_end else c
                series.append((tm, breathed, dt))
                dose += breathed * dt / 60.0
                fed += _fed_co(breathed, dt / 60.0)
            t += dur
        # highest 15-minute average breathed (time outside the route counts as clean air)
        best15, j, acc = 0.0, 0, 0.0
        for i, (tm, c, dt) in enumerate(series):
            acc += c * dt
            while series[j][0] < tm - 900.0:
                acc -= series[j][1] * series[j][2]
                j += 1
            best15 = max(best15, acc / 900.0)
        rows_out.append({"Unique No": u, "Branch Name": name, "route_m": round(length, 1),
                         "escape_time_s": round(t, 1), "peak_ppm_on_route": round(peak, 1),
                         "max_15min_avg_ppm": round(best15, 1), "dose_ppm_min": round(dose, 1),
                         "fed": round(fed, 3), "over_stel": best15 > stel_ppm,
                         "over_fed_limit": fed >= fed_limit,
                         "self_rescuer_used": donned,
                         "self_rescuer_ran_out": bool(donned and t > sr_end),
                         "ends_at": "surface" if route and route[-1] == "surface" else "refuge",
                         "route": route[:40]})
    rows_out.sort(key=lambda r: (-r["fed"], -r["peak_ppm_on_route"]))
    out = {"source": source, "gas_m3s": gas_m3s, "delay_s": delay_s,
           "walk_speed_ms": walk_speed, "stel_ppm": stel_ppm, "fed_limit": fed_limit,
           "self_rescuer_min": self_rescuer_min,
           "airways_assessed": len(plans),
           "exposed": sum(1 for r in rows_out if r["dose_ppm_min"] > 0),
           "over_stel": sum(1 for r in rows_out if r["over_stel"]),
           "over_fed_limit": sum(1 for r in rows_out if r["over_fed_limit"]),
           "self_rescuer_ran_out": sum(1 for r in rows_out if r["self_rescuer_ran_out"]),
           "no_route": no_route[:limit],
           "worst": rows_out[:limit],
           "note": ("experimental: people walk their shortest clear-air route at constant "
                    "speed, through smoke if it is there (escape_under_smoke finds routes that "
                    "avoid it); an airway's air is its outlet concentration; refuges are clean; "
                    "FED is Purser's CO dose for light work (35 000 ppm.min = 1), no CO2 "
                    "hyperventilation, heat or visibility; STEL is the highest 15-minute "
                    "average breathed. Steady airflow as escape_under_smoke.")}
    if fire is not None:
        out["airflow"] = {"iterations": fire["iterations"], "converged": fire["converged"],
                          "unsettled_airways": fire["unsettled"][:limit]}
    return out


# ---- fan failure ------------------------------------------------------------------

def running_fans(model: vsm.Model) -> list[str]:
    rows, _ = _active(model)
    return [model.value(r, "Unique No") for r in rows
            if model.value(r, "Fan Type") not in ("", "0") and model.value(r, "Fan Off") != "True"]


def _solve(model, airflow, fans_off=None, compressible=False):
    if airflow == "simulated":
        s = solver.simulate(model, fans_off=fans_off or set(), compressible=compressible)
    elif airflow == "saved":
        s = solver.solve(model, fans_off=fans_off or set(), compressible=compressible)
    else:
        raise ValueError("airflow must be 'saved' or 'simulated'")
    return {u: float(q) for u, q in zip(s["uid"], s["Q"])}, s["residual"]


def fan_failure(model: vsm.Model, required: dict[str, float] | None = None,
                fans: list[str] | None = None, drop_pct: float = 25.0, min_flow: float = 0.5,
                pairs: bool = False, airflow: str = "saved", compressible: bool = False,
                limit: int = 15) -> dict:
    """Re-solve with each running fan off (and each pair, with ``pairs``). Per case: airways
    below their ``required`` airflow, airways that lose more than ``drop_pct`` % of a flow of
    at least ``min_flow`` m3/s, reversed airways, new recirculation loops and the change at
    the other fans."""
    allf = running_fans(model)
    tune = [str(u) for u in fans] if fans else allf
    bad = [u for u in tune if u not in allf]
    if bad:
        raise ValueError(f"not a running fan of the simulated stage: {bad}")
    if not tune:
        raise ValueError("no running fans")
    required = {str(k): float(v) for k, v in (required or {}).items()}
    base, res0 = _solve(model, airflow, compressible=compressible)
    miss = [u for u in required if u not in base]
    if miss:
        raise ValueError(f"required airways not in the simulated stage: {miss}")
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    loops0 = {frozenset(g["airways"]) for g in escape.recirculation(model, base, min_flow)}
    short0 = {u for u, q in required.items() if abs(base[u]) < q}
    cases = [(u,) for u in tune]
    if pairs:
        cases += list(itertools.combinations(tune, 2))
    out = []
    for off in cases:
        flow, res = _solve(model, airflow, set(off), compressible)
        short, drops, rev = [], [], []
        for u, q in required.items():
            if abs(flow[u]) < q and u not in short0:
                short.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                              "required_m3s": q, "airflow_m3s": round(abs(flow[u]), 2),
                              "before_m3s": round(abs(base[u]), 2)})
        for u, q0 in base.items():
            q1 = flow[u]
            if u in off:
                continue
            if abs(q0) >= min_flow and abs(q1) >= min_flow and q0 * q1 < 0:
                rev.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                            "before_m3s": round(q0, 2), "after_m3s": round(q1, 2)})
            elif abs(q0) >= min_flow and abs(q1) < abs(q0) * (1 - drop_pct / 100):
                drops.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                              "before_m3s": round(abs(q0), 2), "after_m3s": round(abs(q1), 2),
                              "change_pct": round(100 * (abs(q1) - abs(q0)) / abs(q0), 1)})
        drops.sort(key=lambda d: d["change_pct"])
        loops = escape.recirculation(model, flow, min_flow)
        new_loops = [g for g in loops if frozenset(g["airways"]) not in loops0]
        others = [{"Unique No": u, "before_m3s": round(abs(base[u]), 2),
                   "after_m3s": round(abs(flow[u]), 2)} for u in allf if u not in off]
        sev = (len(short) * 100 + len(rev) * 10 + len(new_loops) * 10 + len(drops))
        out.append({"fans_off": list(off),
                    "fan_names": [model.value(rows[u], "Branch Name") for u in off],
                    "severity": sev, "converged": res < 0.05,
                    "below_required": short, "airways_reversed": len(rev),
                    "reversed": rev[:limit], "airways_losing_air": len(drops),
                    "largest_losses": drops[:limit], "new_recirculation_loops": len(new_loops),
                    "loops": new_loops[:5], "other_fans": others})
    out.sort(key=lambda c: -c["severity"])
    return {"airflow": airflow, "fans": tune, "cases": len(out), "drop_pct": drop_pct,
            "baseline_converged": res0 < 0.05,
            "already_below_required": sorted(short0),
            "worst_first": out,
            "note": ("experimental: steady airflow with the stopped fan as a plain airway "
                     "(no backflow damper); no heat or density change. Confirm in Ventsim.")}

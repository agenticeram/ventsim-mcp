"""Travel distance to the surface and to refuges, and recirculation (air that returns to a
point it already passed).

Distances follow Ventsim's own rule (reproduces its 'distancetosurface' / 'distancetorefuge'
columns): shortest path along airways, measured from the middle of an airway, from any
surface connection or from the middle of a refuge airway; airways whose resistance type is
marked impassable (stoppings, roof falls, ...) cannot be walked and get no distance.
"""
from __future__ import annotations

import heapq
from collections import defaultdict

from . import vsm

SURFACE_FLAGS = (1 << 12, 1 << 13)
DEAD_END_FLAG = 1 << 18
REFUGE_FLAG2 = 1 << 5  # 'Branch Flags2' bit of a refuge station airway


def _int(model: vsm.Model, r: list[str], col: str) -> int:
    try:
        return int(float(model.value(r, col) or 0))
    except ValueError:
        return 0


def impassable_types(model: vsm.Model) -> set[str]:
    """Resistance preset numbers flagged as impassable in the RESISTANCES table."""
    return {x[0] for x in model.section("RESISTANCES") if len(x) > 1 and x[-1] == "True"}


def _active(model: vsm.Model):
    mask = vsm.active_mask(model)
    rows = [r for r, k in zip(model.rows(), mask) if k]
    ends = [e for e, k in zip(vsm.node_ids(model), mask) if k]
    return rows, ends


def open_nodes(model: vsm.Model, rows, ends) -> set[int]:
    deg: dict[int, int] = defaultdict(int)
    for a, b in ends:
        deg[a] += 1
        deg[b] += 1
    out = set()
    for r, (a, b) in zip(rows, ends):
        f = _int(model, r, "Branch Flags")
        for s, k in enumerate((a, b)):
            if deg[k] == 1 and (f & SURFACE_FLAGS[s] or not f & DEAD_END_FLAG):
                out.add(k)
    return out


def _dijkstra(adj, seeds: dict[int, float]) -> dict[int, float]:
    d = dict(seeds)
    h = [(x, n) for n, x in seeds.items()]
    heapq.heapify(h)
    while h:
        x, n = heapq.heappop(h)
        if x > d.get(n, float("inf")):
            continue
        for v, L in adj[n]:
            if x + L < d.get(v, float("inf")):
                d[v] = x + L
                heapq.heappush(h, (x + L, v))
    return d


def distances(model: vsm.Model, blocked: set[str] | None = None) -> dict[str, dict]:
    """{Unique No: {"to_surface": m or None, "to_refuge": m or None, "refuge": bool,
    "impassable": bool}}. ``to_refuge`` is the nearer of a refuge and the surface, as in
    Ventsim. ``blocked``: extra airways to treat as impassable (e.g. a fire)."""
    blocked = blocked or set()
    rows, ends = _active(model)
    imp = impassable_types(model)
    adj = defaultdict(list)
    info = []
    for r, (a, b) in zip(rows, ends):
        uid = model.value(r, "Unique No")
        L = model.num(r, "Length")
        no_pass = model.value(r, "Resistance Type") in imp or uid in blocked
        refuge = bool(_int(model, r, "Branch Flags2") & REFUGE_FLAG2)
        if not no_pass:
            adj[a].append((b, L))
            adj[b].append((a, L))
        info.append((uid, a, b, L, no_pass, refuge))
    surf = {n: 0.0 for n in open_nodes(model, rows, ends)}
    ds = _dijkstra(adj, surf)
    seeds = dict(surf)
    for uid, a, b, L, no_pass, refuge in info:
        if refuge and not no_pass:
            for n in (a, b):
                seeds[n] = min(seeds.get(n, float("inf")), L / 2)
    dr = _dijkstra(adj, seeds)
    out = {}
    inf = float("inf")
    for uid, a, b, L, no_pass, refuge in info:
        if no_pass:
            out[uid] = {"to_surface": None, "to_refuge": None, "refuge": refuge, "impassable": True}
            continue
        s = min(ds.get(a, inf), ds.get(b, inf)) + L / 2
        q = 0.0 if refuge else min(dr.get(a, inf), dr.get(b, inf)) + L / 2
        out[uid] = {"to_surface": None if s == inf else s, "to_refuge": None if q == inf else q,
                    "refuge": refuge, "impassable": False}
    return out


def strong_components(arcs: list[tuple[int, int]]) -> dict[int, int]:
    """Strongly connected components of a directed graph (iterative Tarjan): node -> the
    root node of its component."""
    succ = defaultdict(list)
    for u, v in arcs:
        succ[u].append(v)
    index, low, on, stack, comp = {}, {}, set(), [], {}
    counter = [0]
    nodes = {n for e in arcs for n in e}
    for root in nodes:
        if root in index:
            continue
        work = [(root, iter(succ[root]))]
        index[root] = low[root] = counter[0]; counter[0] += 1
        stack.append(root); on.add(root)
        while work:
            n, it = work[-1]
            nxt = next(it, None)
            if nxt is not None:
                if nxt not in index:
                    index[nxt] = low[nxt] = counter[0]; counter[0] += 1
                    stack.append(nxt); on.add(nxt)
                    work.append((nxt, iter(succ[nxt])))
                elif nxt in on:
                    low[n] = min(low[n], index[nxt])
                continue
            work.pop()
            if work:
                low[work[-1][0]] = min(low[work[-1][0]], low[n])
            if low[n] == index[n]:
                while True:
                    x = stack.pop(); on.discard(x); comp[x] = n
                    if x == n:
                        break
    return comp


def recirculation(model: vsm.Model, flow: dict[str, float] | None = None,
                  min_flow: float = 0.1) -> list[dict]:
    """Groups of airways where the air goes round in a closed loop (strongly connected parts
    of the directed airflow graph), with the airflow that circulates and the fans in them."""
    rows, ends = _active(model)
    edges = []
    for r, (a, b) in zip(rows, ends):
        uid = model.value(r, "Unique No")
        q = flow[uid] if flow is not None and uid in flow else model.num(r, "Quantity")
        if abs(q) < min_flow:
            continue
        u, v = (a, b) if q > 0 else (b, a)
        edges.append((u, v, uid, abs(q), model.value(r, "Fan Type") not in ("", "0")))
    comp = strong_components([(u, v) for u, v, *_ in edges])
    groups = defaultdict(list)
    for u, v, uid, q, fan in edges:
        if comp[u] == comp[v]:
            groups[comp[u]].append((uid, q, fan))
    out = []
    for g in groups.values():
        out.append({"airways": [u for u, _q, _f in g],
                    "fans": [u for u, _q, f in g if f],
                    "min_loop_airflow_m3s": round(min(q for _u, q, _f in g), 3)})
    out.sort(key=lambda g: -g["min_loop_airflow_m3s"])
    return out


def _bounded(adj, seeds: dict[int, float], cutoff: float) -> dict[int, float]:
    """Dijkstra that stops at ``cutoff`` metres."""
    d = {n: x for n, x in seeds.items() if x <= cutoff}
    h = [(x, n) for n, x in d.items()]
    heapq.heapify(h)
    while h:
        x, n = heapq.heappop(h)
        if x > d.get(n, float("inf")):
            continue
        for v, L in adj[n]:
            y = x + L
            if y <= cutoff and y < d.get(v, float("inf")):
                d[v] = y
                heapq.heappush(h, (y, v))
    return d


def place_refuges(model: vsm.Model, max_m: float = 1000.0, areas: list[str] | None = None,
                  max_new: int = 20, max_gradient: float = 0.3) -> dict:
    """Fewest new refuge stations (greedy set cover) so that every walkable airway, or
    every airway in ``areas``, is within ``max_m`` walking metres of a refuge or the
    surface. A refuge goes at a junction that touches an airway no steeper than
    ``max_gradient`` (rise / length; not in a shaft or raise)."""
    if max_m <= 0:
        raise ValueError("max_m must be positive")
    d = distances(model)
    rows, ends = _active(model)
    imp = impassable_types(model)
    adj = defaultdict(list)
    info = {}
    flat_nodes = set()
    for r, (a, b) in zip(rows, ends):
        uid = model.value(r, "Unique No")
        L = model.num(r, "Length")
        if model.value(r, "Resistance Type") in imp:
            continue
        adj[a].append((b, L))
        adj[b].append((a, L))
        info[uid] = (a, b, L, model.value(r, "Branch Name"))
        dz = abs(model.num(r, "Z2") - model.num(r, "Z1"))
        if L > 0 and dz / L <= max_gradient:
            flat_nodes.update((a, b))
    want = [str(u) for u in areas] if areas else list(info)
    missing = [u for u in want if u not in info]
    want = [u for u in want if u in info]
    far = [u for u in want if d[u]["to_refuge"] is None or d[u]["to_refuge"] > max_m]
    # which candidate junctions would cover each far airway
    covers: dict[int, set[str]] = defaultdict(set)
    for u in far:
        a, b, L, _n = info[u]
        reach = _bounded(adj, {a: L / 2, b: L / 2}, max_m)
        for n in reach:
            if n in flat_nodes:
                covers[n].add(u)
    left = set(far)
    picks = []
    while left and len(picks) < max_new:
        best = max(covers, key=lambda n: len(covers[n] & left), default=None)
        if best is None or not covers[best] & left:
            break
        got = covers[best] & left
        left -= got
        picks.append((best, got))
    at_node: dict[int, list[str]] = defaultdict(list)
    for u, (a, b, _L, _n) in info.items():
        at_node[a].append(u)
        at_node[b].append(u)
    out_picks = []
    for node, got in picks:
        at = sorted(at_node[node], key=lambda u: -info[u][2])
        out_picks.append({"junction": node, "next_to_airways": at[:3],
                          "airways_covered": len(got),
                          "length_covered_m": round(sum(info[u][2] for u in got), 1)})
    unreachable = sorted(u for u in left if not any(u in c for c in covers.values()))
    return {"max_walk_m": max_m, "airways_checked": len(want),
            "beyond_reach_now": len(far),
            "existing_refuges": sum(1 for x in d.values() if x["refuge"]),
            "new_refuges": out_picks, "still_beyond_reach": len(left),
            "no_site_within_reach": unreachable[:50],
            "not_in_model": missing,
            "note": "greedy cover (near the fewest, not proven minimal); walking distance as "
                    "escape_routes; capacity and supply duration not checked"}


def _graph(model: vsm.Model, blocked: set[str]):
    rows, ends = _active(model)
    imp = impassable_types(model)
    adj = defaultdict(list)
    info = {}
    for r, (a, b) in zip(rows, ends):
        uid = model.value(r, "Unique No")
        L = model.num(r, "Length")
        no_pass = model.value(r, "Resistance Type") in imp or uid in blocked
        if not no_pass:
            adj[a].append((b, L))
            adj[b].append((a, L))
        info[uid] = (a, b, L, no_pass, bool(_int(model, r, "Branch Flags2") & REFUGE_FLAG2),
                     model.value(r, "Branch Name"))
    return rows, ends, adj, info


def refuge_capacity(model: vsm.Model, crew: dict[str, float], seats: dict[str, float] | None = None,
                    default_seats: float = 20.0, supply_h: dict[str, float] | None = None,
                    default_supply_h: float = 36.0, required_h: float = 36.0,
                    max_walk_m: float | None = None, blocked: set[str] | None = None) -> dict:
    """Crew numbers against refuge seats and supply. Everyone in ``crew`` ({airway: people})
    walks (Ventsim's walking rule, as ``distances``) to the nearest refuge or the surface;
    a full refuge sends the rest to their next nearest place with room (people nearest a
    place are seated first). ``supply_h``: hours a refuge supports a full house of seats
    (oxygen, CO2 scrubbing, water); with fewer people it lasts seats / people times longer
    (supply scales per person). Returns each refuge's load against seats and hours, and
    where each crew goes."""
    blocked = blocked or set()
    seats = {str(k): float(v) for k, v in (seats or {}).items()}
    supply_h = {str(k): float(v) for k, v in (supply_h or {}).items()}
    rows, ends, adj, info = _graph(model, blocked)
    refuges = [u for u, x in info.items() if x[4] and not x[3]]
    unknown = sorted(k for k in set(seats) | set(supply_h) if k not in refuges)
    surf = {n: 0.0 for n in open_nodes(model, rows, ends)}
    inf = float("inf")
    places: dict[str, dict[int, float]] = {"surface": _dijkstra(adj, surf)}
    for u in refuges:
        a, b, L, *_ = info[u]
        places[u] = _dijkstra(adj, {a: L / 2, b: L / 2})
    room = {p: (inf if p == "surface" else seats.get(p, default_seats)) for p in places}
    missing = sorted(str(u) for u in crew if str(u) not in info)
    groups = {}
    options = []
    for u, n in crew.items():
        u = str(u)
        if u not in info or float(n) <= 0:
            continue
        a, b, L, no_pass, is_ref, _name = info[u]
        groups[u] = {"people": float(n), "go": defaultdict(float), "dist": {}}
        for p, d in places.items():
            if p == u:
                x = 0.0
            elif no_pass:
                x = inf
            else:
                x = min(d.get(a, inf), d.get(b, inf)) + L / 2
            if x < inf:
                groups[u]["dist"][p] = x
                options.append((x, u, p))
    options.sort()
    left = {u: g["people"] for u, g in groups.items()}
    nearest_load: dict[str, float] = defaultdict(float)
    for u, g in groups.items():
        if g["dist"]:
            nearest_load[min(g["dist"], key=g["dist"].get)] += g["people"]
    for x, u, p in options:
        take = min(left[u], room[p])
        if take <= 0:
            continue
        groups[u]["go"][p] += take
        left[u] -= take
        room[p] -= take
    load: dict[str, float] = defaultdict(float)
    for g in groups.values():
        for p, k in g["go"].items():
            load[p] += k
    out_ref = []
    for u in refuges:
        s = seats.get(u, default_seats)
        h_full = supply_h.get(u, default_supply_h)
        n = load.get(u, 0.0)
        near = nearest_load.get(u, 0.0)
        lasts = None if n <= 0 else h_full * s / n
        out_ref.append({"Unique No": u, "Branch Name": info[u][5], "seats": s,
                        "people_nearest": round(near, 1), "people_seated": round(n, 1),
                        "over_seats_if_nearest": round(max(0.0, near - s), 1),
                        "supply_h": None if lasts is None else round(lasts, 1),
                        "supply_ok": lasts is None or lasts >= required_h})
    out_crew = []
    for u, g in groups.items():
        dist = g["dist"]
        near = min(dist, key=dist.get) if dist else None
        go = [{"to": p, "people": round(k, 1), "walk_m": round(dist[p], 1),
               "extra_m": round(dist[p] - dist[near], 1)} for p, k in g["go"].items()]
        go.sort(key=lambda r: r["walk_m"])
        far = max((r["walk_m"] for r in go), default=None)
        out_crew.append({"Unique No": u, "Branch Name": info[u][5], "people": g["people"],
                         "nearest": near, "goes_to": go,
                         "no_place": round(left[u], 1),
                         "beyond_max_walk": bool(max_walk_m is not None and far is not None
                                                 and far > max_walk_m)})
    out_crew.sort(key=lambda r: (-r["no_place"], -max((x["extra_m"] for x in r["goes_to"]),
                                                      default=0.0)))
    return {"people": round(sum(g["people"] for g in groups.values()), 1),
            "to_surface": round(load.get("surface", 0.0), 1),
            "in_refuges": round(sum(v for k, v in load.items() if k != "surface"), 1),
            "no_place": round(sum(left.values()), 1),
            "refuges": out_ref,
            "refuges_over_seats_if_nearest": [r["Unique No"] for r in out_ref
                                              if r["over_seats_if_nearest"] > 0],
            "refuges_short_of_supply": [r["Unique No"] for r in out_ref if not r["supply_ok"]],
            "redirected": [c for c in out_crew if any(x["extra_m"] > 0 for x in c["goes_to"])],
            "beyond_max_walk": [c["Unique No"] for c in out_crew if c["beyond_max_walk"]],
            "crews": out_crew, "required_h": required_h,
            "not_in_model": missing, "not_refuges": unknown,
            "note": "walking distance as escape_routes; the surface takes everyone; a full "
                    "refuge sends the rest on (nearest first); supply scales with people "
                    "(seats x supply_h person-hours); walking time and smoke not included "
                    "(see escape_under_smoke)"}

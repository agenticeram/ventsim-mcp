"""Building HVAC airflow: ducts joined through rooms, rooms joined through doors
(experimental).

Reading of the file (checked on Ventsim's HVACDemo / HVACDemoB examples, not documented):
- ROOMS: a room record ``kind, x, y, z, height, ...`` followed by a ``N, dx1, dy1, ...``
  line with N polygon corners as offsets from (x, y).
- DOORS: ``room_a, room_b, height, width, f4, x, y, z, ...``: the two room indices the
  door joins (-1 = outside), its size and its position on the wall.

Model built here: every loose duct end that lies inside a room (plan polygon, between the
floor and the ceiling plus 0.5 m) is joined to one node for that room. A door is an
orifice between the two rooms its record names (or, with use_door_fields=False, the rooms
whose walls it lies on within ``door_snap`` m; a door on one wall only opens outside). Door resistance R = rho / (2 (Cd A)^2),
A = height x width, Cd = 0.65. Ducts ending outside any room stay open to the atmosphere
as in simulate_airflow. Field f4 (often 0.5) and the other door fields are not used.

Status: ``simulate`` is not exposed as a tool. Against the airflow Ventsim saved it is off
by 38 % (HVACDemo), 69 % (HVACDemoA) and 117 % (HVACDemoB) of total flow, with or without
effective (shock-loss) resistances; the door fields, grille losses and fan handling in
these models need a Ventsim re-run to pin down (ROADMAP #32)."""
from __future__ import annotations

import math
from collections import defaultdict

from . import vsm

CD = 0.65
RHO = 1.2


def rooms(model: vsm.Model) -> list[dict]:
    lines = vsm._section_lines(model, "ROOMS")
    out, i = [], 0
    while i < len(lines):
        a = lines[i].split("\t")
        nxt = lines[i + 1].split("\t") if i + 1 < len(lines) else []
        try:
            n = int(float(nxt[0])) if nxt else 0
            vals = [float(v) for v in nxt[1:1 + 2 * n]] if n else []
        except ValueError:
            n, vals = 0, []
        if n >= 3 and len(vals) == 2 * n:
            try:
                x, y, z, h = (float(v) for v in a[1:5])
            except ValueError:
                i += 1
                continue
            offs = [(vals[2 * k], vals[2 * k + 1]) for k in range(n)]
            out.append({"index": len(out), "origin": (x, y, z), "height": h, "offsets": offs,
                        "polygon": [(x + dx, y + dy) for dx, dy in offs]})
            i += 2
        else:
            i += 1
    return out


def doors(model: vsm.Model) -> list[dict]:
    out = []
    for line in vsm._section_lines(model, "DOORS"):
        f = line.split("\t")
        if len(f) < 8:
            continue
        try:
            h, w = float(f[2]), float(f[3])
            x, y, z = float(f[5]), float(f[6]), float(f[7])
        except ValueError:
            continue
        out.append({"height": h, "width": w, "point": (x, y, z), "fields": f})
    return out


def _inside(pt, poly) -> bool:
    x, y = pt
    c = False
    for (x1, y1), (x2, y2) in zip(poly, poly[1:] + poly[:1]):
        if (y1 > y) != (y2 > y) and x < (x2 - x1) * (y - y1) / (y2 - y1 + 1e-300) + x1:
            c = not c
    return c


def _wall_dist(pt, poly) -> float:
    x, y = pt
    best = math.inf
    for (x1, y1), (x2, y2) in zip(poly, poly[1:] + poly[:1]):
        dx, dy = x2 - x1, y2 - y1
        L2 = dx * dx + dy * dy
        t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((x - x1) * dx + (y - y1) * dy) / L2))
        best = min(best, math.hypot(x - (x1 + t * dx), y - (y1 + t * dy)))
    return best


# the axis convention of the corner offsets is not documented: the examples fit
# (-dx, dy) best (HVACDemo 31 / 33 duct ends inside a room, HVACDemoB 46 / 50) but
# HVACDemoA fits (dx, dy); the reading that puts most duct ends in rooms is used
TRANSFORMS = {"-dx,dy": lambda dx, dy: (-dx, dy), "dx,dy": lambda dx, dy: (dx, dy),
              "-dy,dx": lambda dx, dy: (-dy, dx), "dy,dx": lambda dx, dy: (dy, dx),
              "-dx,-dy": lambda dx, dy: (-dx, -dy), "dx,-dy": lambda dx, dy: (dx, -dy),
              "-dy,-dx": lambda dx, dy: (-dy, -dx), "dy,-dx": lambda dx, dy: (dy, -dx)}


def _apply(rs: list[dict], name: str) -> None:
    tf = TRANSFORMS[name]
    for room in rs:
        x, y, _z = room["origin"]
        room["polygon"] = [(x + a, y + b) for a, b in (tf(dx, dy) for dx, dy in room["offsets"])]


def layout(model: vsm.Model, door_snap: float = 0.3) -> dict:
    """Which loose duct ends sit in which room, and which rooms each door joins."""
    rs = rooms(model)
    ds = doors(model)
    mask = vsm.active_mask(model)
    rows = [r for r, k in zip(model.rows(), mask) if k]
    ends = [e for e, k in zip(vsm.node_ids(model), mask) if k]
    deg: dict[int, int] = defaultdict(int)
    for a, b in ends:
        deg[a] += 1
        deg[b] += 1
    loose = []
    for r, (a, b) in zip(rows, ends):
        for node, (cx, cy, cz) in ((a, ("X1", "Y1", "Z1")), (b, ("X2", "Y2", "Z2"))):
            if deg[node] == 1:
                loose.append((node, (model.num(r, cx), model.num(r, cy)), model.num(r, cz)))

    def assign() -> dict[int, int]:
        found: dict[int, int] = {}
        for node, p, z in loose:
            for room in rs:
                z0 = room["origin"][2]
                if z0 - 0.5 <= z <= z0 + room["height"] + 0.5 and _inside(p, room["polygon"]):
                    found[node] = room["index"]
                    break
        return found

    best_name, end_room = "-dx,dy", {}
    for name in TRANSFORMS:
        _apply(rs, name)
        got = assign()
        if len(got) > len(end_room):
            best_name, end_room = name, got
    _apply(rs, best_name)
    links = []
    for d in ds:
        p = d["point"][:2]
        near = [room["index"] for room in rs
                if _wall_dist(p, room["polygon"]) <= door_snap
                and room["origin"][2] - 0.5 <= d["point"][2] <= room["origin"][2] + room["height"]]
        if not near:
            continue
        area = d["height"] * d["width"]
        R = RHO / (2 * (CD * area) ** 2) if area > 0 else 1e6
        a = near[0]
        b = near[1] if len(near) > 1 else None  # None = outside
        links.append({"rooms": (a, b), "resistance": R, "area_m2": area})
    return {"rooms": rs, "doors": ds, "end_room": end_room, "door_links": links,
            "offset_reading": best_name, "loose_duct_ends": len(loose)}


def door_rooms(d: dict) -> tuple[int, int]:
    """Room indices a door joins, from its first two fields (-1 = outside)."""
    f = d["fields"]
    return int(float(f[0])), int(float(f[1]))


def simulate(model: vsm.Model, use_door_fields: bool = True, cd: float = CD, **kw) -> dict:
    """Solve a building HVAC model from its inputs with rooms as junctions and doors as
    orifices (see module note). Extra keyword arguments go to solver.simulate."""
    from . import solver

    lay = layout(model)
    rs = lay["rooms"]
    base = max((max(a, b) for a, b in vsm.node_ids(model)), default=-1) + 1
    node_map = {end: base + room for end, room in lay["end_room"].items()}
    outside = base + len(rs)
    links = []
    if use_door_fields:
        for k, d in enumerate(lay["doors"]):
            a, b = door_rooms(d)
            if not (-1 <= a < len(rs) and -1 <= b < len(rs)) or a == b:
                continue
            area = d["height"] * d["width"]
            R = RHO / (2 * (cd * area) ** 2) if area > 0 else 1e6
            na = outside if a < 0 else base + a
            nb = outside if b < 0 else base + b
            links.append((na, nb, R, f"door{k + 1}"))
    else:
        for k, link in enumerate(lay["door_links"]):
            a, b = link["rooms"]
            links.append((base + a, outside if b is None else base + b,
                          link["resistance"], f"door{k + 1}"))
    out = solver.simulate(model, node_map=node_map, extra_links=links, open_nodes={outside},
                          **kw)
    out["rooms"] = len(rs)
    out["duct_ends_in_rooms"] = len(node_map)
    out["doors_used"] = len(links)
    return out

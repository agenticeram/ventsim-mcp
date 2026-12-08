"""Read a VentLOG survey file (.vlg, an Access/Jet database) and match its stations to the
model's airways.

Experimental. Needs the optional ``access-parser`` package (pip install
"ventsim-mcp[ventlog]"). Tables used: tblLocations (station name and X, Y, Z), tblRecords
(date, station, sensor type, value, units, deleted flag), tblSensorType (short names such
as AFQ, AFV, DBT, WBT, DPR, CO). A station is matched to the airway its name gives
("Unique 314 in Ventsim") when that airway is within max_distance_m, else to the nearest
airway centreline of the simulated stage within max_distance_m."""
from __future__ import annotations

import inspect
import math
import re
import textwrap

from . import vsm


def _parser(path: str):
    try:
        from access_parser import AccessParser
        from access_parser import access_parser as ap
    except ImportError as e:  # pragma: no cover - optional dependency
        raise ValueError('reading .vlg files needs access-parser: pip install '
                         '"ventsim-mcp[ventlog]"') from e
    if not getattr(ap.AccessTable, "_vsm_patched", False):
        # access-parser 0.0.6 looks up index columns by an id that is missing when a column
        # was deleted from the table (VentLOG's tblLocations); skip such index entries.
        src = textwrap.dedent(inspect.getsource(ap.AccessTable._get_table_columns))
        old = "column_dict[col.col_id].col_name_str\n"
        if old in src:
            src = src.replace(old, "column_dict[col.col_id].col_name_str if col.col_id in "
                                   "column_dict else ''\n")
            ns: dict = {}
            exec(compile(src, ap.__file__, "exec"), ap.__dict__, ns)  # noqa: S102
            ap.AccessTable._get_table_columns = ns["_get_table_columns"]
        ap.AccessTable._vsm_patched = True
    return AccessParser(path)


def _table(db, name: str) -> list[dict]:
    d = db.parse_table(name)
    cols = [c for c in d if c]
    n = len(d[cols[0]]) if cols else 0
    return [{c: d[c][i] for c in cols if c != "Picture"} for i in range(n)]


def read(path: str, date_from: str | None = None, date_to: str | None = None) -> dict:
    """Stations with their readings (deleted readings left out), dates as text
    'YYYY-MM-DD hh:mm:ss' filtered by date_from / date_to (inclusive, text compare)."""
    db = _parser(path)
    types = {t["SensorTypeID"]: t["SensorShortName"] for t in _table(db, "tblSensorType")}
    long = {t["SensorShortName"]: t["SensorLongName"] for t in _table(db, "tblSensorType")}
    stations = {}
    for s in _table(db, "tblLocations"):
        stations[s["LocationID"]] = {"id": s["LocationID"], "name": s.get("LocationName") or "",
                                     "description": s.get("LocationDescription") or "",
                                     "xyz": (s.get("X"), s.get("Y"), s.get("Z")),
                                     "area": s.get("Area"), "readings": []}
    for r in _table(db, "tblRecords"):
        if (r.get("Deleted") or r.get("Location") not in stations
                or r.get("RecordValue") is None or r.get("SensorType") is None):
            continue
        when = str(r.get("DateTimeVal") or "")
        if date_from and when < date_from or date_to and when[:len(date_to)] > date_to:
            continue
        stations[r["Location"]]["readings"].append(
            {"date": when, "sensor": types.get(r.get("SensorType"), str(r.get("SensorType"))),
             "value": float(r["RecordValue"]), "units": r.get("RecordUnits") or ""})
    return {"stations": list(stations.values()), "sensors": long}


def _dist(p, a, b) -> float:
    ab = [b[i] - a[i] for i in range(3)]
    ap_ = [p[i] - a[i] for i in range(3)]
    L2 = sum(x * x for x in ab)
    t = max(0.0, min(1.0, sum(ab[i] * ap_[i] for i in range(3)) / L2)) if L2 > 0 else 0.0
    return math.dist(p, [a[i] + t * ab[i] for i in range(3)])


def match(model: vsm.Model, stations: list[dict], max_distance_m: float = 20.0) -> dict:
    """Nearest airway (simulated stage) for each station with coordinates."""
    mask = vsm.active_mask(model)
    segs = [(model.value(r, "Unique No"),
             tuple(model.num(r, c + "1") for c in "XYZ"),
             tuple(model.num(r, c + "2") for c in "XYZ"))
            for r, k in zip(model.rows(), mask) if k]
    out = {}
    for s in stations:
        p = s["xyz"]
        if p is None or any(v is None for v in p):
            continue
        near = sorted((_dist(p, a, b), u) for u, a, b in segs)
        near = [x for x in near if x[0] <= max_distance_m]
        if not near:
            continue
        # a station named after its airway ("Unique 314 in Ventsim") keeps that airway
        # when it is within reach; otherwise the nearest centreline
        named = set(re.findall(r"\d+", f'{s["name"]} {s["description"]}'))
        pick = next((x for x in near if x[1] in named), near[0])
        out[s["id"]] = (pick[1], pick[0], "name" if pick[1] in named else "nearest")
    return out

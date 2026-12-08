"""Compare survey measurements (VentLOG export, spreadsheet, hand readings) with the model.

Experimental. The model side is the airflow saved in the file (what Ventsim last solved);
measurements are matched by Unique No. Airflow direction is compared only when the
measurement carries a sign."""
from __future__ import annotations

import csv
import math

from . import vsm

_ID_COLS = ("unique no", "unique_no", "uid", "airway", "id")
_Q_COLS = ("quantity", "airflow", "airflow_m3s", "q", "measured", "measured_m3s")
_V_COLS = ("velocity", "velocity_m3s", "velocity_ms", "v")


def read_csv(path: str) -> dict[str, float]:
    """Read measurements from a CSV with an airway column (Unique No / uid / airway) and an
    airflow column (Quantity / airflow / q, m3/s) or a velocity column (velocity / v, m/s;
    converted with the airway's area later, marked by a 'v:' prefix in the key)."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        sample = f.read(4096)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        rows = list(csv.DictReader(f, dialect=dialect))
    if not rows:
        raise ValueError("no rows in the measurement file")
    cols = {c.strip().lower(): c for c in rows[0] if c}
    idc = next((cols[c] for c in _ID_COLS if c in cols), None)
    qc = next((cols[c] for c in _Q_COLS if c in cols), None)
    vc = next((cols[c] for c in _V_COLS if c in cols), None)
    if idc is None or (qc is None and vc is None):
        raise ValueError("need an airway column (Unique No) and an airflow or velocity column; "
                         f"found {list(rows[0])}")
    out: dict[str, float] = {}
    for r in rows:
        uid = (r.get(idc) or "").strip()
        raw = (r.get(qc) if qc else None) or ""
        key = uid
        if not raw.strip() and vc:
            raw, key = r.get(vc) or "", "v:" + uid
        if not uid or not raw.strip():
            continue
        out[key] = float(raw.replace(",", ".")) if raw.count(",") == 1 and "." not in raw \
            else float(raw)
    return out


def compare(model: vsm.Model, measured: dict[str, float], tolerance_pct: float = 10.0,
            min_airflow: float = 0.5) -> dict:
    """Deviation of each measurement from the model airflow. Keys are Unique No (airflow,
    m3/s) or 'v:<Unique No>' (velocity, m/s, turned into airflow with the airway's area).
    An airway is flagged when the deviation exceeds tolerance_pct of the larger of the two
    values, or min_airflow m3/s for small flows, whichever is greater."""
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    out, missing, flagged = [], [], 0
    sq = 0.0
    for key, val in measured.items():
        uid = key[2:] if key.startswith("v:") else key
        r = rows.get(uid)
        if r is None:
            missing.append(uid)
            continue
        area = model.num(r, "Area")
        meas = val * area if key.startswith("v:") else val
        mq = model.num(r, "Quantity")
        diff = abs(meas) - abs(mq)
        ref = max(abs(meas), abs(mq))
        pct = 100 * diff / ref if ref else 0.0
        limit = max(tolerance_pct / 100 * ref, min_airflow)
        bad = abs(diff) > limit
        reversed_ = meas < 0 < mq or mq < 0 < meas
        flagged += bad or reversed_
        sq += (diff / ref) ** 2 if ref else 0.0
        out.append({"Unique No": uid, "Branch Name": model.value(r, "Branch Name"),
                    "measured_m3s": round(abs(meas), 3), "model_m3s": round(abs(mq), 3),
                    "difference_m3s": round(diff, 3), "difference_pct": round(pct, 1),
                    "outside_tolerance": bool(bad), "direction_reversed": bool(reversed_)})
    out.sort(key=lambda d: -abs(d["difference_pct"]))
    n = len(out)
    tm = sum(d["measured_m3s"] for d in out)
    tq = sum(d["model_m3s"] for d in out)
    return {"compared": n, "flagged": flagged, "not_in_model": missing,
            "rms_rel_error_pct": round(100 * math.sqrt(sq / n), 2) if n else None,
            "measured_total_m3s": round(tm, 3), "model_total_m3s": round(tq, 3),
            "airways": out,
            "note": "model = airflow saved in the file; to fit resistances to these readings "
                    "pass the same measurements to calibrate_airflow"}


def pressure_survey(model: vsm.Model, readings: dict[str, float | list[float]],
                    air_density: float = 1.2, tolerance_pct: float = 25.0) -> dict:
    """Resistance and friction factor from a pressure survey (gauge and trailing hose, or
    barometer pairs corrected for elevation): {Unique No: frictional pressure drop Pa} or
    {Unique No: [drop Pa, airflow m3/s]}. Without an airflow the model's saved airflow is
    used. R = dP / Q^2 is brought to standard density (1.2 kg/m3) and k = R A^3 / (P L),
    Atkinson, the friction factor Ventsim stores. The measured drop holds the shock losses
    along the airway as well, so k comes out above a pure wall friction value. Airways off
    the model's resistance by more than tolerance_pct are flagged."""
    if air_density <= 0:
        raise ValueError("air_density must be positive")
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    out, missing, skipped = [], [], []
    for uid, val in readings.items():
        uid = str(uid)
        r = rows.get(uid)
        if r is None:
            missing.append(uid)
            continue
        if isinstance(val, (list, tuple)):
            dp, q = float(val[0]), abs(float(val[1]))
            q_src = "measured"
        else:
            dp, q = float(val), abs(model.num(r, "Quantity"))
            q_src = "model"
        if q < 1e-6 or dp == 0:
            skipped.append({"Unique No": uid, "reason": "no airflow" if q < 1e-6 else "no drop"})
            continue
        rm = abs(dp) / (q * q) * 1.2 / air_density
        a, p, L = (model.num(r, c) for c in ("Area", "Perimeter", "Length"))
        k = rm * a ** 3 / (p * L) if min(a, p, L) > 0 else None
        r0 = model.num(r, "Resistance Total")
        ratio = rm / r0 if r0 > 0 else None
        tol = tolerance_pct / 100
        bad = ratio is not None and not 1 / (1 + tol) <= ratio <= 1 + tol
        out.append({"Unique No": uid, "Branch Name": model.value(r, "Branch Name"),
                    "drop_pa": round(abs(dp), 2), "airflow_m3s": round(q, 3),
                    "airflow_from": q_src, "resistance_ns2m8": float(f"{rm:.5g}"),
                    "model_resistance_ns2m8": float(f"{r0:.5g}"),
                    "ratio_to_model": round(ratio, 3) if ratio is not None else None,
                    "k_factor_kgm3": round(k, 5) if k is not None else None,
                    "model_k_factor_kgm3": model.num(r, "kFactor"),
                    "outside_tolerance": bool(bad)})
    out.sort(key=lambda d: -abs(math.log(d["ratio_to_model"])) if d["ratio_to_model"] else 0)
    return {"airways": out, "flagged": sum(d["outside_tolerance"] for d in out),
            "not_in_model": missing, "skipped": skipped,
            "note": "k includes shock losses along the airway; write measured values with "
                    "pressure_survey(out_path=...) as custom resistances, or fit the whole "
                    "network with calibrate_airflow"}


def apply_resistances(model: vsm.Model, rows_out: list[dict]) -> list[str]:
    """Store each surveyed resistance as the airway's custom resistance."""
    from . import edit
    want = {d["Unique No"]: d["resistance_ns2m8"] for d in rows_out}
    done = []
    for n, cells in enumerate(model.rows()):
        uid = model.value(cells, "Unique No")
        if uid in want:
            edit.set_custom_resistance(model, cells, want[uid])
            model.lines[model.row_indexes[n]] = "	".join(cells)
            done.append(uid)
    return done

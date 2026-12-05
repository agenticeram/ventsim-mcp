"""One-file HTML ventilation report from a saved model: summary, fans, airflow at the
surface, model warnings, limit checks, energy and a plan drawing."""
from __future__ import annotations

import datetime
from html import escape

from . import checks, design, planning, render, solver, vsm

CSS = """
body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;margin:32px auto;max-width:1100px;
color:#1d1d1f;line-height:1.45;padding:0 16px}
h1{font-size:26px;margin-bottom:4px}h2{font-size:19px;margin-top:32px;border-bottom:1px solid #ddd;
padding-bottom:4px}.sub{color:#666;margin-top:0}
table{border-collapse:collapse;width:100%;font-size:13px;margin:8px 0}
th,td{border-bottom:1px solid #eee;padding:5px 8px;text-align:left;vertical-align:top}
th{background:#f6f6f7;font-weight:600}td.n{text-align:right;font-variant-numeric:tabular-nums}
.kpis{display:flex;flex-wrap:wrap;gap:12px}.kpi{border:1px solid #e3e3e6;border-radius:8px;
padding:10px 14px;min-width:150px}.kpi b{display:block;font-size:20px}
.ok{color:#1a7f37}.bad{color:#c62828}.warn{color:#a15c00}
.svg{overflow:auto;border:1px solid #eee;border-radius:8px}.svg svg{max-width:100%;height:auto}
.note{color:#666;font-size:12px}
"""


def _table(rows: list[dict], cols: list[str], num: set[str] | None = None) -> str:
    if not rows:
        return '<p class="ok">None.</p>'
    num = num or set()
    h = "".join(f"<th>{escape(c)}</th>" for c in cols)
    body = []
    for r in rows:
        cells = []
        for c in cols:
            v = r.get(c, "")
            v = "" if v is None else v
            cls = ' class="n"' if c in num or isinstance(v, (int, float)) and not isinstance(v, bool) else ""
            cells.append(f"<td{cls}>{escape(str(v))}</td>")
        body.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><tr>{h}</tr>{''.join(body)}</table>"


def _kpi(label: str, value, cls: str = "") -> str:
    return f'<div class="kpi"><span>{escape(label)}</span><b class="{cls}">{escape(str(value))}</b></div>'


def build(model: vsm.Model, price_per_kwh: float | None = None, limits: dict | None = None,
          title: str | None = None, limit: int = 25) -> tuple[str, dict]:
    """HTML text and a short summary dict."""
    s = vsm.summary(model)
    fans = solver.fan_duty(model)
    mc = checks.check(model, limit)
    wb = None
    if any(model.num(r, "Calc Sensible") for r in model.rows()):
        wb = {model.value(r, "Unique No"): model.num(r, "wb air out") for r in model.rows()}
    comp = design.compliance(model, limits, wb, limit)
    en = design.energy(model, price_per_kwh or 0.0, 8760.0, limit)
    intake = planning.intake(model)
    n_err = sum(len(v) if isinstance(v, list) else int(v or 0) for v in mc["errors"].values())
    n_warn = sum(len(v) if isinstance(v, list) else int(v or 0) for v in mc["warnings"].values())
    issues = {k: v for k, v in comp.items() if isinstance(v, list)}
    n_lim = sum(comp.get("counts", {}).values()) if isinstance(comp.get("counts"), dict) else \
        sum(len(v) for v in issues.values())
    bad_fans = [f for f in fans if f["status"] not in ("ok", "off", "fixed_flow")]
    try:
        svg, _n = render.svg(model, "plan", "Velocity m/s", None, 1100)
    except ValueError:
        svg = ""
    t = title or s["title"] or "Ventilation model"
    parts = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{escape(t)}</title>"
             f"<style>{CSS}</style></head><body>",
             f"<h1>{escape(t)}</h1><p class='sub'>{escape(s['file'])} &middot; Ventsim "
             f"{escape(s['ventsim_version'] or '?')} &middot; report "
             f"{datetime.date.today().isoformat()} &middot; ventsim-mcp</p>",
             "<div class='kpis'>",
             _kpi("Airways", s["airways_in_simulated_stage"]),
             _kpi("Length", f"{s['total_length_m'] / 1000:.1f} km"),
             _kpi("Fans", s["fans"]),
             _kpi("Surface intake", f"{intake:.1f} m³/s"),
             _kpi("Fan power", f"{en['fan_power_kW']} kW"),
             _kpi("Model errors", n_err, "bad" if n_err else "ok"),
             _kpi("Model warnings", n_warn, "warn" if n_warn else "ok"),
             _kpi("Limit issues", n_lim, "bad" if n_lim else "ok"),
             _kpi("Fans off-design", len(bad_fans), "warn" if bad_fans else "ok"),
             "</div>"]
    if not s["has_simulation_results"]:
        parts.append("<p class='bad'>The file has no saved simulation results: airflow figures are empty. "
                     "Simulate in Ventsim and save first.</p>")
    parts.append("<h2>Fans</h2>")
    parts.append(_table(fans, ["Unique No", "Branch Name", "Fan Name", "fans", "speed_pct",
                               "airflow_per_fan_m3s", "fan_pressure_pa", "power_kw",
                               "static_efficiency_pct", "stall_margin", "status"]))
    parts.append("<h2>Model checks (Ventsim warnings and errors)</h2>")
    rows = []
    for kind, grp in (("error", mc["errors"]), ("warning", mc["warnings"])):
        for k, v in grp.items():
            rows.append({"severity": kind, "check": k, "count": len(v) if isinstance(v, list) else v})
    parts.append(_table(rows, ["severity", "check", "count"]))
    parts.append("<h2>Limit checks</h2>")
    lim_rows = comp.get("limits") or {}
    if lim_rows:
        parts.append("<p class='note'>Limits: " + escape(", ".join(f"{k} = {v}" for k, v in lim_rows.items()))
                     + "</p>")
    for k, v in issues.items():
        if k == "limits":
            continue
        parts.append(f"<h3>{escape(k.replace('_', ' '))} ({len(v)})</h3>")
        cols = list(v[0]) if v else ["Unique No"]
        parts.append(_table(v[:limit], cols))
    parts.append("<h2>Energy</h2>")
    erow = {k: v for k, v in en.items() if not isinstance(v, (list, dict))}
    if not price_per_kwh:
        erow = {k: v for k, v in erow.items() if "cost" not in k and k != "price_per_kwh"}
    parts.append(_table([erow], list(erow)))
    for k, v in en.items():
        if isinstance(v, list) and v and isinstance(v[0], dict):
            parts.append(f"<h3>{escape(k.replace('_', ' '))}</h3>" + _table(v[:limit], list(v[0])))
    if svg:
        parts.append("<h2>Plan (colour = air velocity, width = airflow)</h2>")
        parts.append(f"<div class='svg'>{svg}</div>")
    parts.append("<p class='note'>Figures are the results saved in the file by Ventsim and checks made "
                 "by ventsim-mcp from them. Limits are the values listed above, not a particular "
                 "regulation unless you set them so. Unofficial; not affiliated with Howden.</p>")
    parts.append("</body></html>")
    return "\n".join(parts), {"model_errors": n_err, "model_warnings": n_warn,
                              "limit_issues": n_lim, "fans_off_design": len(bad_fans),
                              "fan_power_kW": en["fan_power_kW"], "surface_intake_m3s": round(intake, 2)}

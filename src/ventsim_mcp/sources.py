"""Upstream source finding: which airways can explain measured gas concentrations.

The steady mixing model of ``thermo.concentrations`` is linear: a gas release G (m3/s) in
airway U raises the concentration leaving a measured airway X by G * s(X, U). All the
sensitivities s(X, .) come from one adjoint solve per measured airway (the transpose of
the mixing system), so they match contaminant_spread exactly. q_U * s(X, U) is the share
of X's air that passed through U.

A candidate must reach every airway with a positive reading and must not put more than the
detection limit into an airway read as clean. With several positive readings the release
each one implies is compared: a true source explains them all with one release.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.sparse.linalg import splu

from . import thermo, vsm

MIN_SHARE = 1e-3  # an airway passing less of X's air than this does not feed X


def sensitivities(model: vsm.Model, targets: list[str], flow: dict[str, float] | None = None):
    """{X: {U: d c_out(X) / d G_U}} (per m3/s of gas) and each airway's airflow."""
    net, N = thermo._network(model, flow)
    links, ways = [], {}
    for _r, uid, a, b, q in net:
        u, v = (a, b) if q >= 0 else (b, a)
        links.append((u, v, abs(q), 0.0))
        ways[uid] = (u, v, abs(q))
    missing = [t for t in targets if t not in ways]
    if missing:
        raise ValueError(f"no airway with Unique No {missing} in the simulated stage")
    A, _ = thermo._mix_system(N, links, {}, 0.0)
    lu = splu(A.T.tocsc())
    out = {}
    for x in targets:
        sx, _vx, qx = ways[x]
        if qx <= 1e-6:
            raise ValueError(f"airway {x} carries no air; a reading there says nothing")
        e = np.zeros(N)
        e[sx] = 1.0
        y = lu.solve(e)
        s = {u: float(y[v]) for u, (_a, v, q) in ways.items() if q > 1e-6}
        s[x] = s.get(x, 0.0) + 1.0 / qx
        out[x] = s
    return out, {u: q for u, (_a, _v, q) in ways.items()}


def find(model: vsm.Model, measurements: dict, detection_ppm: float = 0.0,
         flow: dict[str, float] | None = None, top: int = 20) -> dict:
    """Candidate source airways for ``measurements`` ({Unique No: ppm})."""
    meas = {str(k): float(v) for k, v in measurements.items()}
    if not meas:
        raise ValueError("give at least one measurement {Unique No: ppm}")
    if any(v < 0 for v in meas.values()):
        raise ValueError("concentrations must be >= 0 ppm")
    pos = {k: v for k, v in meas.items() if v > detection_ppm}
    clean = {k: v for k, v in meas.items() if v <= detection_ppm}
    if not pos:
        raise ValueError("no reading above detection_ppm: nothing to trace")
    sens, q = sensitivities(model, list(meas), flow)
    rows = {model.value(r, "Unique No"): r for r in model.rows()}
    floor = max(detection_ppm, 1e-3 * max(pos.values()))  # clean = under 0.1 % of the top

    cands, excluded = [], 0
    for u, qu in q.items():
        if qu <= 1e-6:
            continue
        share = {x: qu * sens[x].get(u, 0.0) for x in pos}
        if min(share.values()) < MIN_SHARE:
            continue
        rel = {x: pos[x] / 1e6 / sens[x][u] for x in pos}  # m3/s implied by each reading
        g = math.exp(sum(math.log(v) for v in rel.values()) / len(rel))
        if any(g * sens[x].get(u, 0.0) * 1e6 > floor for x in clean):
            excluded += 1
            continue
        pred = {x: g * sens[x].get(u, 0.0) * 1e6 for x in meas}
        misfit = max(rel.values()) / min(rel.values())
        cands.append({"Unique No": u, "Branch Name": model.value(rows[u], "Branch Name"),
                      "airflow_m3s": round(qu, 3),
                      "air_share_pct": {x: round(100 * share[x], 2) for x in pos},
                      "release_m3s": g, "release_l_min": round(g * 60000, 4),
                      "release_by_reading_l_min": {x: round(v * 60000, 4) for x, v in rel.items()},
                      "misfit_ratio": round(misfit, 4),
                      "predicted_ppm": {x: round(v, 4) for x, v in pred.items()}})
    cands.sort(key=lambda c: (round(math.log(c["misfit_ratio"]), 3),
                              -min(c["air_share_pct"].values())))
    for c in cands:
        c["release_m3s"] = float(f"{c['release_m3s']:.6g}")
    return {"measurements_ppm": meas, "positive": sorted(pos), "clean": sorted(clean),
            "candidates": len(cands), "ruled_out_by_clean_readings": excluded,
            "equally_good": sum(1 for c in cands if c["misfit_ratio"] < 1.01),
            "items": cands[:top],
            "note": "steady state, full mixing at junctions; misfit_ratio = largest / smallest "
                    "release implied by the positive readings (1 = one release explains them "
                    "all); ranked by misfit, then by the share of the measured air that passed "
                    "through the airway. 'equally_good' candidates fit the readings alike: "
                    "only more readings (positive or clean) can tell them apart"}

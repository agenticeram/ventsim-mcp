"""Steady-state dust in the network: sources in mg/s, carried with the air, mixed at
junctions and settling to the floor along the way (Ventsim's dust simulation, steady form).

Experimental. Each particle size settles at its Stokes velocity v_s = rho_p g d^2 / (18 mu)
onto the floor of the airway (width x horizontal length); in a well-mixed airway the
fraction still airborne after it is exp(-v_s W L_h / Q). Vertical shafts have no floor.
Re-entrainment, coagulation and turbulent deposition are not modelled."""
from __future__ import annotations

import math

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from . import thermo, vsm

AIR_MU = 1.81e-5  # Pa s
G = 9.81


def settling_velocity(d_um: float, density: float = 2000.0) -> float:
    """Stokes settling velocity (m/s) of a particle of diameter d_um (micrometres)."""
    d = d_um * 1e-6
    return density * G * d * d / (18.0 * AIR_MU)


def _floor(model: vsm.Model, r: list[str]) -> float:
    """Floor area (m2) the dust can settle on: width x horizontal length."""
    dx = model.num(r, "X2") - model.num(r, "X1")
    dy = model.num(r, "Y2") - model.num(r, "Y1")
    lh = math.hypot(dx, dy)
    L = model.num(r, "Length")
    span = math.sqrt(dx * dx + dy * dy + (model.num(r, "Z2") - model.num(r, "Z1")) ** 2)
    if span > 0 and L > span:  # a curved airway: scale the horizontal part to its length
        lh *= L / span
    w = model.num(r, "Width") or math.sqrt(max(model.num(r, "Area"), 0.0))
    return w * lh


def concentrations(model: vsm.Model, sources_mg_s: dict[str, float],
                   sizes: dict[float, float] | None = None, density: float = 2000.0,
                   flow: dict[str, float] | None = None) -> dict:
    """Dust leaving each airway (mg/m3) per size class and in total, and what settles.
    ``sizes`` = {diameter um: mass fraction} (default 3.5 um only)."""
    sizes = sizes or {3.5: 1.0}
    tot = sum(sizes.values())
    if tot <= 0:
        raise ValueError("size fractions must add up to more than 0")
    net, N = thermo._network(model, flow)
    floor = {uid: _floor(model, r) for r, uid, *_ in net}
    W = np.zeros(N)
    for _r, _uid, a, b, q in net:
        W[b if q >= 0 else a] += abs(q)
    per = {}
    for d_um, frac in sizes.items():
        vs = settling_velocity(float(d_um), density)
        rows, cols, vals = [], [], []
        rhs = np.zeros(N)
        info = []
        for k in range(N):
            rows.append(k); cols.append(k); vals.append(W[k] if W[k] > 0 else 1.0)
        for _r, uid, a, b, q in net:
            u, v = (a, b) if q >= 0 else (b, a)
            aq = abs(q)
            s = sources_mg_s.get(uid, 0.0) * frac / tot
            if aq < 1e-9:
                info.append((uid, u, aq, 0.0, 0.0, s))
                continue
            k_ = vs * floor[uid] / aq
            f = math.exp(-k_)
            # source spread along the airway: what of it is still airborne at the end
            gain = s / aq * ((1 - f) / k_ if k_ > 1e-12 else 1.0)
            rows.append(v); cols.append(u); vals.append(-aq * f)
            rhs[v] += aq * gain
            info.append((uid, u, aq, f, gain, s))
        C = spsolve(sparse.coo_matrix((vals, (rows, cols)), shape=(N, N)).tocsc(), rhs)
        per[d_um] = {uid: (float(C[u]) * f + gain, float(C[u]), aq, s)
                     for uid, u, aq, f, gain, s in info}
    out = {}
    for _r, uid, *_ in net:
        c_out = sum(per[d][uid][0] for d in per)
        c_in = sum(per[d][uid][1] for d in per)
        aq = per[next(iter(per))][uid][2]
        src = sum(per[d][uid][3] for d in per)
        settled = max(aq * c_in + src - aq * c_out, 0.0) if aq > 1e-9 else src
        out[uid] = {"c_in": c_in, "c_out": c_out, "airflow": aq, "settled_mg_s": settled,
                    "by_size": {d: per[d][uid][0] for d in per}}
    return out

"""Fit airway resistances to measured airflows (ventilation survey calibration)."""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from . import solver, vsm

REGULARISATION = 1e-3


def calibrate(model: vsm.Model, measured: dict[str, float] | None = None,
              adjustable: list[str] | None = None, max_factor: float = 20.0,
              use_simulate: bool = False,
              measured_pressure: dict[str, float] | None = None) -> dict:
    """Resistance factors for the ``adjustable`` airways (default: the measured ones) that
    bring the solved airflow closest to ``measured`` ({Unique No: m3/s}) and the frictional
    pressure drop closest to ``measured_pressure`` ({Unique No: Pa}, e.g. from a gauge-and-
    tube or barometer survey), in relative terms. A pressure reading pins an airway's
    resistance even where airflow alone cannot (airways in series). Factors are limited to
    1/max_factor .. max_factor. Solves with the what_if solver (saved state) or, with
    ``use_simulate``, from inputs only."""
    meas = {str(k): float(v) for k, v in (measured or {}).items()}
    pmeas = {str(k): float(v) for k, v in (measured_pressure or {}).items()}
    if not meas and not pmeas:
        raise ValueError("give at least one measured airflow or pressure drop")
    adj = [str(u) for u in (adjustable or list(dict.fromkeys(list(meas) + list(pmeas))))]
    run = solver.simulate if use_simulate else solver.solve

    def solve(logs):
        # tight tolerance: a small resistance step must move the node pressures, or the
        # pressure drop R*Q^2 looks insensitive to it (the flow alone adjusts)
        s = run(model, resistance_scale={u: float(np.exp(x)) for u, x in zip(adj, logs)}, tol=1e-6)
        q = dict(zip(s["uid"], map(float, s["Q"])))
        dp = {b[5]: b[2] * abs(qq) * qq for b, qq in zip(s["branches"], s["Q"])}
        return q, dp

    base, base_dp = solve(np.zeros(len(adj)))
    missing = [u for u in list(meas) + list(pmeas) + adj if u not in base]
    if missing:
        raise ValueError(f"airways not in the simulated stage: {missing[:10]}")
    keys, pkeys = list(meas), list(pmeas)
    scale = np.array([max(abs(meas[u]), 0.05 * max(abs(v) for v in meas.values()), 1e-3)
                      for u in keys])
    pscale = np.array([max(abs(pmeas[u]), 0.05 * max(abs(v) for v in pmeas.values()), 1.0)
                       for u in pkeys])

    def misfit(q, dp):
        r = np.array([abs(q[u]) - abs(meas[u]) for u in keys]) / scale if keys else np.zeros(0)
        rp = (np.array([abs(dp[u]) - abs(pmeas[u]) for u in pkeys]) / pscale
              if pkeys else np.zeros(0))
        return np.concatenate([r, rp])

    def resid(logs):
        # a light pull towards the model's own resistances picks the smallest change when
        # the measurements cannot tell airways apart (e.g. airways in series)
        return np.concatenate([misfit(*solve(logs)), REGULARISATION * np.asarray(logs)])

    lim = float(np.log(max_factor))
    r0 = misfit(base, base_dp)
    fit = least_squares(resid, np.zeros(len(adj)), bounds=(-lim, lim), diff_step=1e-4,
                        xtol=1e-6, ftol=1e-10, max_nfev=60)
    q, dp = solve(fit.x)
    n = len(keys) + len(pkeys)
    return {
        "factors": {u: float(np.exp(x)) for u, x in zip(adj, fit.x)},
        "before": {u: float(base[u]) for u in keys},
        "after": {u: float(q[u]) for u in keys},
        "pressure_before": {u: float(abs(base_dp[u])) for u in pkeys},
        "pressure_after": {u: float(abs(dp[u])) for u in pkeys},
        "rms_rel_error_before": float(np.sqrt(np.mean(r0 ** 2))),
        "rms_rel_error_after": float(np.sqrt(np.mean(fit.fun[:n] ** 2))),
        "at_limit": [u for u, x in zip(adj, fit.x) if abs(abs(x) - lim) < 1e-3],
        "flows": q,
    }

"""Synthetic-network benchmark: an n x n grid of airways fed by one fan, written as a .vsm
and solved with the what_if solver. Used in CI as a speed and convergence check; no
Ventsim files needed.  python bench/synthetic.py [n] [max_seconds]"""
from __future__ import annotations

import gzip
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))

from test_vsm import COLS, _row  # noqa: E402

from ventsim_mcp import solver, vsm  # noqa: E402


def grid_model(n: int, path: str) -> int:
    rows, uid = [], 0

    def add(p1, p2, q, fan="0"):
        nonlocal uid
        uid += 1
        rows.append(_row(uid, f"A{uid}", tuple(map(str, p1)), tuple(map(str, p2)), q, fan))

    s = 100
    add((-s, 0, 0), (0, 0, 0), str(10.0 * n), fan="1")  # intake with the fan
    for i in range(n):
        for j in range(n):
            if j + 1 < n:
                add((i * s, j * s, 0), (i * s, (j + 1) * s, 0), "5")
            if i + 1 < n:
                add((i * s, j * s, 0), ((i + 1) * s, j * s, 0), "5")
    add(((n - 1) * s, (n - 1) * s, 0), ((n - 1) * s + s, (n - 1) * s, 0), str(10.0 * n))
    lines = ["4.0\tGrid\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t 6.0.0.0", "PRESETS", "END\tPRESETS",
             "\t".join(COLS), *rows, "FANS", "1\tGrid Fan\t2.8", f"0\t{1500 + 50 * n}\t0",
             "END\tFANS", "ROLLBACK\tx", "ENDFILE"]
    Path(path).write_bytes(gzip.compress("\r\n".join(lines).encode("latin-1")))
    return uid


def run(n: int = 12) -> dict:
    with tempfile.TemporaryDirectory() as d:
        p = str(Path(d) / "grid.vsm")
        count = grid_model(n, p)
        m = vsm.parse(p)
        t0 = time.perf_counter()
        s = solver.solve(m)
        t1 = time.perf_counter()
        solver.solve(m, resistance_scale={"2": 5.0})
        t2 = time.perf_counter()
    q = [abs(float(x)) for x in s["Q"]]
    return {"grid": n, "airways": count, "fan_m3s": round(q[0], 3),
            "exhaust_m3s": round(q[-1], 3), "solve_s": round(t1 - t0, 3),
            "what_if_s": round(t2 - t1, 3)}


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    limit = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    r = run(n)
    print(r)
    assert abs(r["fan_m3s"] - r["exhaust_m3s"]) < 1e-3 * max(r["fan_m3s"], 1), "mass balance"
    if limit and r["solve_s"] + r["what_if_s"] > limit:
        sys.exit(f"too slow: {r['solve_s'] + r['what_if_s']:.2f} s > {limit} s")

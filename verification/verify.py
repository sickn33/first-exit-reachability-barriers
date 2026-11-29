"""Recheck case 319 from the supplied witness, using C++17 outward-rounded Taylor intervals."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

if not __debug__:
    raise RuntimeError("Run the certificate verifier with Python assertions enabled.")


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DIGEST = "b477380bf3f6a5aff8314a96da1a3a2fcffc636a4c9617f8f20ed1f56693e408"
MU = Q("398600.44")
R0 = Q("6578.137")
RSOI = R0 * Q("140.56362666731277")
TARGET_BOUND_MM_S = 1736935


def lagrange(v):
    return [(v - 1) * (2 * v - 1), 4 * v * (1 - v), v * (2 * v - 1)]


def evaluate(mat, i, j, a, t):
    return sum(
        mat[2 * i + k][2 * j + l] * wa * wz
        for k, wa in enumerate(lagrange(a))
        for l, wz in enumerate(lagrange(t))
    )


def bernstein_from_three(values):
    left, middle, right = values
    return left, 2 * middle - (left + right) / 2, right


def terminal_upper(mat, x, z):
    i = len(x) - 2
    lo, hi = Q(".999999"), Q("1.000001")
    assert x[i] < lo < hi < x[-1]
    us = [(lo + k * (hi - lo) / 2 - x[i]) / (x[i + 1] - x[i]) for k in range(3)]
    high = None
    for j in range(len(z) - 1):
        for sub in range(16):
            vs = [(Q(sub) + Q(k, 2)) / 16 for k in range(3)]
            grid = [bernstein_from_three([evaluate(mat, i, j, u, v) for v in vs]) for u in us]
            upper = max(b for column in zip(*grid) for b in bernstein_from_three(column))
            high = upper if high is None else max(high, upper)
    return high


def verify():
    started = time.monotonic()
    p = HERE / "repaired_12_14.json"
    assert hashlib.sha256(p.read_bytes()).hexdigest() == DIGEST
    w = json.loads(p.read_text())
    x, z = [list(map(Q.from_float, w[k])) for k in ("x", "z")]
    n, m = len(x) - 1, len(z) - 1
    assert (z[0], z[-1]) == (-1, 1) and x[0] < Q("6378.137") / RSOI < R0 / RSOI < 1 < x[-1]
    assert all(b > a for arr in (x, z) for a, b in zip(arr, arr[1:]))
    mats = [[[Q.from_float(v) for v in row] for row in w[k]] for k in ("U", "H")]
    assert all(len(mat) == 2 * n + 1 and all(len(row) == 2 * m + 1 for row in mat) for mat in mats)
    span = Q.from_float(w["span"])
    assert span > 0 and Q(3228, 2028) > 1 + span
    i = next(i for i in range(n) if x[i] <= R0 / RSOI <= x[i + 1])
    j = next(j for j in range(m) if z[j] <= 0 <= z[j + 1])
    init = evaluate(mats[1], i, j, (R0 / RSOI - x[i]) / (x[i + 1] - x[i]), -z[j] / (z[j + 1] - z[j]))
    assert init > -RSOI / R0
    bound = max(terminal_upper(mat, x, z) for mat in mats)
    upper_mm_s = Q(TARGET_BOUND_MM_S, 1000000)
    assert bound * MU / RSOI < upper_mm_s ** 2
    b = Q("1.888") * RSOI ** 2 / (1000 * 2028 * MU)
    c2 = (Q("9.80665") * 4190 / 1000) ** 2 * RSOI / MU
    bc = float(b)
    cc = math.sqrt(float(c2))
    blo, bhi = bc * (1 - 1e-7), bc * (1 + 1e-7)
    clo, chi = cc * (1 - 1e-7), cc * (1 + 1e-7)
    assert Q.from_float(blo) < b < Q.from_float(bhi) and Q.from_float(clo) ** 2 < c2 < Q.from_float(chi) ** 2
    wire = " ".join(
        map(
            str,
            [n, m, w["span"], blo, bhi, clo, chi, *w["x"], *w["z"], *[v for key in ("U", "H") for row in w[key] for v in row]],
        )
    )
    compiler = os.environ.get("CXX") or shutil.which("clang++") or shutil.which("g++")
    if not compiler:
        raise RuntimeError("C++17 compiler required")
    with tempfile.TemporaryDirectory() as temp:
        exe = str(Path(temp) / "interval_check")
        subprocess.run(
            [compiler, "-std=c++17", "-O3", "-fno-fast-math", "-ffp-contract=off", str(HERE / "mass_taylor.cpp"), "-o", exe],
            check=True,
        )

        def row(k):
            proc = subprocess.run([exe, str(k), str(k + 1)], input=wire, capture_output=True, text=True, check=True)
            tag, start, end, boxes, bad = proc.stdout.strip().split()
            if (tag, int(start), int(end), int(bad)) != ("TOTAL", k, k + 1, 0) or int(boxes) <= 0:
                raise ArithmeticError(proc.stdout)
            return int(boxes)

        with ThreadPoolExecutor(min(4, os.cpu_count() or 1)) as pool:
            counts = list(pool.map(row, range(n)))
    (ROOT / "results").mkdir(exist_ok=True)
    result = dict(
        witness_sha256=DIGEST,
        radial_cells=n,
        direction_cells=m,
        checked_boxes=sum(counts),
        per_radial_row=counts,
        normalized_energy_upper_exact=str(bound),
        speed_upper_mm_s=TARGET_BOUND_MM_S,
        initial_margin=float(init + RSOI / R0),
        compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
        seconds=round(time.monotonic() - started, 3),
    )
    (ROOT / "results/reference_proof.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


if __name__ == "__main__":
    res = verify()
    print(res["checked_boxes"], "boxes;", res["speed_upper_mm_s"], "mm/s")

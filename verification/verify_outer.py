"""Recheck eight mass-independent envelopes with exact rational Bernstein bounds."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import csv
import json
import math

from flint import fmpq, fmpq_mpoly_ctx

if not __debug__:
    raise RuntimeError("Run the certificate verifier with Python assertions enabled.")


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ctx = fmpq_mpoly_ctx.get(("a", "t"))
a, t = ctx.gens()
MU = Q("398600.44")
L = Q("6578.137")
R = Q("140.56362666731277")
SHELL = (Q(".999999"), Q("1.000001"))


def num(x):
    x = Q(x)
    return fmpq(x.numerator, x.denominator)


def basis(poly):
    if not poly:
        return ((0,),)
    n, m = map(int, poly.degrees())
    terms = poly.to_dict()
    values = [
        [
            sum(
                (
                    v * math.comb(i, k) * math.comb(j, l) / math.comb(n, k) / math.comb(m, l)
                    for (k, l), v in terms.items()
                    if k <= i and l <= j
                ),
                fmpq(0),
            )
            for j in range(m + 1)
        ]
        for i in range(n + 1)
    ]
    den = math.lcm(*(int(v.q) for row in values for v in row))
    return tuple(tuple(int(v * den) for v in row) for row in values)


def split_row(values):
    n = len(values) - 1
    lo = []
    hi = []
    for d in range(n + 1):
        lo.append(values[0] << (n - d))
        hi.append(values[-1] << (n - d))
        values = tuple(x + y for x, y in zip(values, values[1:]))
    return tuple(lo), tuple(reversed(hi))


def split(matrix, transpose):
    if transpose:
        matrix = tuple(zip(*matrix))
    halves = tuple(zip(*(split_row(row) for row in matrix)))
    return tuple(tuple(zip(*h)) for h in halves) if transpose else halves


def cover(polys):
    work = [(list(map(basis, polys)), 0)]
    total = 0
    while work:
        cs, level = work.pop()
        total += 1
        signs = [all(max(row) < 0 for row in mat) for mat in cs]
        if signs[0] or all(signs[1:]):
            continue
        if level >= 52:
            raise ArithmeticError("sign undetermined at subdivision limit")
        children = [split(mat, level > 4 and level % 2 == 1) for mat in cs]
        work.extend((list(child), level + 1) for child in zip(*children))
    return total


def check(case):
    with (ROOT / "data/campaign.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if int(r["case_index"]) == case)
    herm = row["engine"] == "HERMeS"
    units = int(row["N"])
    thrust = units * (Q(".600") if herm else Q(".236"))
    dry = 800 + units * (Q("217.5") if herm else Q("153.5"))
    assert dry == Q(row["dry_kg"])
    accel = num(thrust * (R * L) ** 2 / (1000 * dry * MU) * Q(1000001, 1000000))
    cap_mm = math.ceil(Q(row["barrier_upper_km_s"]) * 1000000)
    terminal = num(Q(cap_mm, 1000000) ** 2 * R * L / MU)
    directional = case not in (256, 278)
    path = HERE / "envelopes" / (f"direction_{case}_40_41.json" if directional else f"aniso_{case}.json")
    w = json.loads(path.read_text())
    X = list(map(Q.from_float, w["x"]))
    assert all(x < y for x, y in zip(X, X[1:])) and X[0] < Q("6378.137") / (R * L) and X[-2] < SHELL[0] < 1 < SHELL[1] < X[-1]
    i0 = next(i for i in range(len(X) - 1) if X[i] <= 1 / R <= X[i + 1])
    count = 0
    if directional:
        Z = list(map(Q.from_float, w["z"]))
        U = [list(map(Q.from_float, row_v)) for row_v in w["U"]]
        assert (Z[0], Z[-1]) == (-1, 1) and all(l < r for l, r in zip(Z, Z[1:]))
        assert len(U) == len(X) and all(len(row_v) == len(Z) for row_v in U)
        assert min(U[i0] + U[i0 + 1]) > -R
        endpoint = max(
            U[-2][j] + (x - X[-2]) / (X[-1] - X[-2]) * (U[-1][j] - U[-2][j])
            for x in SHELL
            for j in range(len(Z))
        )
        assert num(endpoint) < terminal
        for i, (lo, hi) in enumerate(zip(X, X[1:])):
            dx = num(hi - lo)
            x = num(lo) + dx * a
            for j, (left, right) in enumerate(zip(Z, Z[1:])):
                dz = num(right - left)
                z = num(left) + dz * t
                A, B, C, D = [num(v) for v in [U[i][j], U[i][j + 1], U[i + 1][j], U[i + 1][j + 1]]]
                cross = D - C - B + A
                u = A + a * (C - A) + t * (B - A) + a * t * cross
                ux = (C - A + t * cross) / dx
                uz = (B - A + a * cross) / dz
                p = x * u + 2
                den = x * p
                sn = 1 - z * z
                count += cover([ctx.constant(1), -p])
                drift = -ux * z * den - uz * sn * (p - 1)
                force2 = accel ** 2 * (4 * den ** 2 + uz ** 2 * sn * x ** 4)
                count += cover([ctx.constant(1), drift, force2 - drift ** 2])
    else:
        F, G, H = [list(map(Q.from_float, w[key])) for key in ("f", "g", "h")]
        assert all(len(v) == len(X) for v in (F, G, H)) and min(H) > -1
        assert -R + max(H[i0 : i0 + 2]) * R < min(F[i0 : i0 + 2])
        gmax = max(map(abs, G))
        assert gmax < 80 and (40 - gmax / 2) ** 2 > max(F) + 2 / X[0] + gmax ** 2 / 4
        for i, (left, right) in enumerate(zip(X, X[1:])):
            for at_exit in ((False, True) if i == len(X) - 2 else (False,)):
                lo, hi = SHELL if at_exit else (left, right)
                x = num(lo) + num(hi - lo) * a
                s = -40 + 80 * t

                def line(v):
                    slope = (v[i + 1] - v[i]) / (right - left)
                    return num(slope) * x + num(v[i] - slope * left), num(slope)

                f, fx = line(F)
                g, gx = line(G)
                h, hx = line(H)
                u = x * (f + g * s - s * s) + 2
                den = x * x * (1 + h)
                if at_exit:
                    count += cover([u, (s * s - terminal) * x * (1 + h) + u - 2 * (1 + h)])
                else:
                    drift = (-fx * s - gx * s * s) * den + g * (1 + h) + (-g + (hx * x - 2 * h) * s) * u
                    force2 = accel ** 2 * (den ** 2 * (2 * s - g) ** 2 + 4 * x ** 3 * (1 + h) ** 3 * u)
                    count += cover([u, drift, force2 - drift ** 2])
    return {"case": case, "bound_mm_s": cap_mm, "cover_boxes": count, "type": "direction" if directional else "anisotropic"}


def verify_all_outer():
    with ProcessPoolExecutor(4) as pool:
        records = list(pool.map(check, [167, 244, 256, 267, 278, 288, 299, 309]))
    (ROOT / "results").mkdir(exist_ok=True)
    (ROOT / "results/outer_proofs.json").write_text(json.dumps(records, indent=2) + "\n")
    return records


if __name__ == "__main__":
    print(verify_all_outer())

"""Generate all publication figures for the certified reachability-barriers paper."""
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Circle, Patch
import numpy as np
from scipy.interpolate import CubicHermiteSpline

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
VERIF = ROOT / "verification"
RESULTS = ROOT / "results"
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

INK = "#152f41"
TEAL = "#066b70"
TEAL_LIGHT = "#6bb5b0"
ORANGE = "#b84e24"
SAND = "#e6ddcc"
GREY = "#5f707a"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.8,
    "pdf.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.labelcolor": INK,
    "axes.titlecolor": INK,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "xtick.color": INK,
    "ytick.color": INK,
    "legend.frameon": False,
})


def make_grid(rows):
    engines = ["LEROS 1b", "R-4D-15", "HERMeS", "NEXT-C"]
    targets = sorted({float(r["target_vinf_km_s"]) for r in rows})
    colors = [SAND, TEAL, TEAL_LIGHT, ORANGE]
    labels = [
        "Scalar propellant exclusion (160)",
        "Regular/positive-primer witness (118)",
        "Zero-orbital-primer witness (19)",
        "Barrier certificate exclusion (23)",
    ]
    fig, axs = plt.subplots(1, 4, figsize=(8.8, 2.85), sharey=True)
    for eng, ax in zip(engines, axs):
        grid = np.full((8, 10), -1)
        for r in rows:
            if r["engine"] != eng:
                continue
            cls = r["classification"]
            if cls == "excluded_delta_v":
                code = 0
            elif cls == "excluded_barrier":
                code = 3
            elif "zero_orbital_primer" in r["verification_class"]:
                code = 2
            else:
                code = 1
            grid[int(r["N"]) - 1, targets.index(float(r["target_vinf_km_s"]))] = code
        assert (grid >= 0).all()
        ax.pcolormesh(
            np.arange(11),
            np.arange(9),
            grid,
            cmap=ListedColormap(colors),
            norm=BoundaryNorm(np.arange(5) - 0.5, 4),
            edgecolors="white",
            linewidth=0.6,
        )
        ax.set(
            xlim=(0, 10),
            ylim=(8, 0),
            yticks=np.arange(8) + 0.5,
            yticklabels=range(1, 9),
            xticks=[0.5, 4.5, 9.5],
            xticklabels=["0", "0.8", "1.738"],
            aspect="equal",
        )
        ax.set_title(eng, fontweight="bold", color=INK, pad=6)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
    axs[0].set_ylabel("Installed thruster units, $N$")
    fig.subplots_adjust(left=0.06, right=0.99, wspace=0.18, top=0.86, bottom=0.30)
    fig.text(0.525, 0.17, r"Target hyperbolic excess speed $v_\infty$ (km/s)", ha="center")
    fig.legend(
        [Patch(facecolor=c, edgecolor="none") for c in colors],
        labels,
        loc="lower center",
        ncol=2,
        fontsize=8.2,
        bbox_to_anchor=(0.52, 0.01),
    )
    fig.savefig(OUT / "grid.pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def make_reachability(rows, bounds):
    cases = {int(r["case_index"]): r for r in rows}
    fig, ax = plt.subplots(figsize=(7.6, 3.35), layout="constrained")
    labels = []
    for i, (cid_str, group) in enumerate(bounds.items()):
        cid = int(cid_str)
        target = min(float(cases[k]["target_vinf_km_s"]) for k in group["excluded"])
        reached, upper = group["max_previous"], group["upper"]
        assert reached <= upper < target
        if cid in (256, 278):
            tier = "[A]"
        elif cid == 319:
            tier = "[M]"
        else:
            tier = "[D]"
        labels.append(f"{group['N']} x {group['engine']}  {tier}")
        ax.plot([reached, target], [i, i], color="#b9c6cc", lw=1.6, zorder=1)
        for val, marker, color, name in [
            (reached, "o", TEAL, "Highest verified grid target"),
            (upper, "|", INK, "Certified upper bound"),
            (target, "x", ORANGE, "First excluded grid target"),
        ]:
            ax.plot(
                val,
                i,
                marker=marker,
                color=color,
                markersize=10.5 if marker == "|" else 5.8,
                markeredgewidth=1.7,
                linestyle="none",
                label=name if i == 0 else None,
            )
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    ax.set_xlabel(r"Hyperbolic excess speed at first outward SOI exit $v_\infty$ (km/s)")
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", alpha=0.2)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=3, fontsize=8.2)
    fig.savefig(OUT / "reachability.pdf", bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)


def make_case318_319(bounds):
    nodes = np.load(DATA / "case318_plot_nodes.npz")
    x, y, vx, vy, *_ = nodes["state"]
    theta = nodes["theta"]
    R = float(nodes["R"])
    radius = np.hypot(x, y)
    slope = radius * (x * vx + y * vy) / (x * vy - y * vx)
    angles = np.linspace(theta[0], theta[-1], int(np.ceil(np.ptp(theta) / 0.045)))
    r = CubicHermiteSpline(theta, radius, slope)(angles) / R
    contact = int(np.where(radius[:-1] / R > 0.99999)[0][-1])

    fig, axes = plt.subplots(
        1, 2, figsize=(8.6, 3.25), gridspec_kw={"width_ratios": [1.0, 1.2]}, layout="constrained"
    )
    ax = axes[0]
    ax.add_patch(Circle((0, 0), 1.0, fill=False, lw=0.85, ls="--", edgecolor=GREY))
    ax.plot(r * np.cos(angles), r * np.sin(angles), color=TEAL, lw=0.38, alpha=0.85, rasterized=True)
    ax.plot(0, 0, "o", ms=3.0, color=INK)
    px_c, py_c = x[contact] / R, y[contact] / R
    ax.plot(px_c, py_c, "o", ms=4.5, color=INK, zorder=4)
    ax.annotate(
        "SOI tangency\n(18.7 d prior)",
        xy=(px_c, py_c),
        xytext=(-1.12, -1.03),
        textcoords="data",
        ha="left",
        va="top",
        fontsize=7.8,
        color=INK,
        arrowprops={"arrowstyle": "->", "color": INK, "lw": 0.9},
    )
    px_e, py_e = x[-1] / R, y[-1] / R
    ax.plot(px_e, py_e, "o", ms=4.5, color=ORANGE, zorder=4)
    ax.annotate("First exit\n(Case 318)", (px_e, py_e), xytext=(7, 5), textcoords="offset points", fontsize=7.8, color=ORANGE)
    ax.set(
        xlim=(-1.20, 1.24),
        ylim=(-1.28, 1.16),
        aspect="equal",
        xlabel=r"$x / R_{\mathrm{SOI}}$",
        ylabel=r"$y / R_{\mathrm{SOI}}$",
        xticks=[-1, 0, 1],
        yticks=[-1, 0, 1],
    )
    ax.set_title("A   Case 318 (8 x NEXT-C, 1.600 km/s)", loc="left")

    ax2 = axes[1]
    upper_ms = math.ceil(bounds["319"]["upper"] * 1_000_000) / 1000.0
    target_ms = 1738.0
    ax2.set(xlim=(1736.3, 1738.5), ylim=(0, 1))
    ax2.axvspan(upper_ms, 1738.5, color="#fae9df", label="Certified unreachable region (Case 319)")
    ax2.axvline(upper_ms, color=TEAL, lw=2.2)
    ax2.axvline(target_ms, color=ORANGE, lw=2.2)
    ax2.annotate("", (target_ms, 0.56), (upper_ms, 0.56), arrowprops={"arrowstyle": "<->", "color": INK, "lw": 1.3})
    ax2.text((upper_ms + target_ms) / 2.0, 0.63, "1.065 m/s\ncertified gap", ha="center", va="bottom", fontweight="bold", color=INK, fontsize=8.4)
    ax2.text(upper_ms - 0.04, 0.16, f"Upper bound\n{upper_ms:,.3f} m/s", ha="right", fontsize=8.3, color=TEAL, fontweight="bold")
    ax2.text(target_ms + 0.04, 0.16, "Target\n1,738.000 m/s", ha="left", fontsize=8.3, color=ORANGE, fontweight="bold")
    ax2.set(
        yticks=[],
        xticks=[1736.5, 1737.0, 1737.5, 1738.0, 1738.5],
        xticklabels=["1736.5", "1737.0", "1737.5", "1738.0", "1738.5"],
        xlabel=r"Terminal hyperbolic excess speed $v_\infty$ (m/s)",
    )
    ax2.spines["left"].set_visible(False)
    ax2.set_title("B   Case 319 certified exclusion gap", loc="left")
    fig.savefig(OUT / "case318_319.pdf", dpi=270)
    plt.close(fig)


def make_mass_barrier():
    witness = json.loads((VERIF / "repaired_12_14.json").read_text())
    proof = json.loads((RESULTS / "reference_proof.json").read_text())
    x = np.array(witness["x"])
    z = np.array(witness["z"])
    U = np.array(witness["U"])
    H = np.array(witness["H"])
    xx = np.sort(np.r_[x, 0.5 * (x[:-1] + x[1:])])
    zz = np.sort(np.r_[z, 0.5 * (z[:-1] + z[1:])])
    delta = U - H  # positive gap gained over the mass layer [1, 1+span]

    fig, axes = plt.subplots(
        1, 2, figsize=(9.0, 3.3), gridspec_kw={"width_ratios": [1.2, 1.0]}, layout="constrained"
    )
    fig.set_constrained_layout_pads(w_pad=0.06, wspace=0.14)
    ax = axes[0]
    XX, ZZ = np.meshgrid(xx, zz, indexing="ij")
    pcm = ax.pcolormesh(XX, ZZ, delta, shading="auto", cmap="YlGnBu")
    cbar = fig.colorbar(pcm, ax=ax, pad=0.02)
    cbar.set_label(r"Mass-layer drop $U - H$ (dim.)", fontsize=8.2)
    ax.axvline(1.0, color=ORANGE, ls="--", lw=1.0, label=r"SOI ($x=1$)")
    ax.set(
        xscale="log",
        xlim=(xx[0], xx[-1]),
        ylim=(-1.0, 1.0),
        xlabel=r"Normalized radius $x = r / R_{\mathrm{SOI}}$",
        ylabel=r"Flight-direction cosine $z = v_r / v$",
    )
    ax.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.85, edgecolor="none")
    ax.set_title("A   4D mass-layer tightening across $(x, z)$", loc="left")

    ax2 = axes[1]
    counts = np.array(proof["per_radial_row"], dtype=float)
    row_ids = np.arange(1, len(counts) + 1)
    bar_colors = [TEAL] * (len(counts) - 1) + [ORANGE]
    ax2.bar(row_ids, counts, color=bar_colors, width=0.72, edgecolor="none")
    ax2.set_yscale("log")
    ax2.set_ylim(2e2, 4e5)
    ax2.set_xticks(row_ids)
    ax2.set_xlabel("Radial partition cell index (LEO to SOI)")
    ax2.set_ylabel("Verified Taylor boxes")
    ax2.grid(axis="y", alpha=0.22)
    ax2.annotate(
        f"Cell 12 (SOI)\n{int(counts[-1]):,} boxes\n(61.1%)",
        xy=(12, counts[-1]),
        xytext=(8.6, 1.35e5),
        ha="center",
        fontsize=7.8,
        color=ORANGE,
        fontweight="bold",
        arrowprops={"arrowstyle": "->", "color": ORANGE, "lw": 1.0},
    )
    ax2.set_title("B   Taylor boxes per radial cell", loc="left")
    fig.savefig(OUT / "mass_barrier_319.pdf", dpi=270)
    plt.close(fig)


def make_replay_errors():
    replay = json.loads((DATA / "fresh_replay_.002.json").read_text())
    ordered = sorted(replay, key=lambda d: d["case"])
    ids = np.array([d["case"] for d in ordered])
    err = np.array([abs(d["radius_km"]) * 1000.0 for d in ordered])

    fig, ax = plt.subplots(figsize=(8.6, 2.25), layout="constrained")
    ax.axvspan(159.5, 239.5, color="#e7f3ef", label="HERMeS (77 verified)")
    ax.axvspan(239.5, 319.5, color="#e9f1f6", label="NEXT-C (60 verified)")
    ax.axhline(100.0, color=ORANGE, lw=1.1, ls="--", label="100 m gate")
    ax.scatter(ids, err, s=11, color=TEAL, zorder=3)
    imax = int(err.argmax())
    ax.annotate(
        f"Case {ids[imax]} ({err[imax]:.2f} m)",
        (ids[imax], err[imax]),
        xytext=(-10, 5),
        ha="right",
        textcoords="offset points",
        fontsize=8.0,
        color=INK,
        fontweight="bold",
    )
    ax.set(
        xlim=(159.5, 319.5),
        ylim=(-4, 112),
        xlabel="Campaign case index",
        ylabel="Absolute terminal\nradius error (m)",
        yticks=[0, 25, 50, 75, 100],
        xticks=[160, 180, 200, 220, 240, 260, 280, 300, 319],
    )
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.02), ncol=3, fontsize=8.0)
    fig.savefig(OUT / "replay_errors.pdf", dpi=270)
    plt.close(fig)


def main():
    with (DATA / "campaign.csv").open() as f:
        rows = list(csv.DictReader(f))
    bounds = json.loads((DATA / "barriers.json").read_text())
    make_grid(rows)
    make_reachability(rows, bounds)
    make_case318_319(bounds)
    make_mass_barrier()
    make_replay_errors()
    print("Generated 5 figures in", OUT)


if __name__ == "__main__":
    main()

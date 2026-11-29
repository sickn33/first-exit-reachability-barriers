"""Independent end-to-end verification of all 320 first-exit reachability classifications."""
import csv
from decimal import Decimal as D, ROUND_CEILING
import json
import math
from pathlib import Path

from verify_outer import verify_all_outer
from verify import verify as verify_case319

if not __debug__:
    raise RuntimeError("Run with Python assertions enabled.")

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"

MU = 398600.44
RE = 6378.137
R0 = 6578.137
G0 = 9.80665


def check_scalar_energy_propellant(rows):
    chemical_shortfalls = []
    electric_all_slacks = []
    electric_barrier_slacks = []
    for row in rows:
        vinf = float(row["target_vinf_km_s"])
        m0 = float(row["m0_kg"])
        md = float(row["dry_kg"])
        isp = float(row["Isp_s"])
        ce = isp * G0 / 1000.0
        dmin = math.sqrt(vinf ** 2 + 2.0 * MU / RE) - math.sqrt(2.0 * MU / RE - MU / R0)
        dmax = ce * math.log(m0 / md)
        assert abs(dmin - float(row["required_dv_lower_bound_km_s"])) < 1e-12
        assert abs(dmax - float(row["available_dv_upper_bound_km_s"])) < 1e-12
        cls = row["classification"]
        tag = (int(row["case_index"]), row["engine"], int(row["N"]), vinf)
        if cls == "excluded_delta_v":
            assert dmax < dmin
            chemical_shortfalls.append((dmin - dmax, *tag))
        elif cls == "excluded_barrier":
            assert dmax >= dmin
            electric_barrier_slacks.append((dmax - dmin, *tag))
            electric_all_slacks.append((dmax - dmin, *tag))
        elif cls == "verified_PMP":
            assert dmax >= dmin
            electric_all_slacks.append((dmax - dmin, *tag))
        else:
            raise ValueError(f"Unknown classification: {cls}")
    assert len(chemical_shortfalls) == 160
    assert len(electric_all_slacks) == 160
    assert len(electric_barrier_slacks) == 23
    min_chem = min(chemical_shortfalls, key=lambda x: x[0])
    min_elec_all = min(electric_all_slacks, key=lambda x: x[0])
    min_elec_bar = min(electric_barrier_slacks, key=lambda x: x[0])
    return {
        "chemical_exclusions": len(chemical_shortfalls),
        "min_chemical_shortfall_km_s": min_chem[0],
        "min_chemical_shortfall_case": {"case": min_chem[1], "engine": min_chem[2], "N": min_chem[3], "vinf_km_s": min_chem[4]},
        "electric_all_passing_scalar": len(electric_all_slacks),
        "min_all_electric_scalar_margin_km_s": min_elec_all[0],
        "min_all_electric_scalar_margin_case": {"case": min_elec_all[1], "engine": min_elec_all[2], "N": min_elec_all[3], "vinf_km_s": min_elec_all[4]},
        "electric_barrier_passing_scalar": len(electric_barrier_slacks),
        "min_barrier_excluded_scalar_margin_km_s": min_elec_bar[0],
        "min_barrier_excluded_scalar_margin_case": {"case": min_elec_bar[1], "engine": min_elec_bar[2], "N": min_elec_bar[3], "vinf_km_s": min_elec_bar[4]},
    }


def check_replays(rows):
    verified_rows = {int(r["case_index"]): r for r in rows if r["classification"] == "verified_PMP"}
    assert len(verified_rows) == 137
    regular = sum(1 for r in verified_rows.values() if "zero_orbital_primer" not in r["verification_class"])
    zero_primer = sum(1 for r in verified_rows.values() if "zero_orbital_primer" in r["verification_class"])
    assert regular == 118 and zero_primer == 19

    replay_summary = {}
    for tag, fname in (("step_005", "fresh_replay_.005.json"), ("step_002", "fresh_replay_.002.json")):
        recs = json.loads((DATA / fname).read_text())
        assert len(recs) == 137
        assert {r["case"] for r in recs} == set(verified_rows.keys())
        assert all(r["within_physical_replay_gates"] for r in recs)
        max_r_rec = max(recs, key=lambda r: abs(r["radius_km"]))
        max_t_rec = max(recs, key=lambda r: abs(r["time_s"]))
        replay_summary[tag] = {
            "count": len(recs),
            "all_pass": True,
            "max_abs_radius_m": abs(max_r_rec["radius_km"]) * 1000.0,
            "max_abs_radius_case": max_r_rec["case"],
            "max_abs_time_s": abs(max_t_rec["time_s"]),
            "max_abs_time_case": max_t_rec["case"],
            "max_abs_c3_km2_s2": max(abs(r["C3"]) for r in recs),
        }
    return {
        "verified_total": len(verified_rows),
        "regular_or_positive_primer": regular,
        "zero_orbital_primer": zero_primer,
        "hermes_verified": sum(1 for r in verified_rows.values() if r["engine"] == "HERMeS"),
        "nextc_verified": sum(1 for r in verified_rows.values() if r["engine"] == "NEXT-C"),
        "equinoctial_replays": replay_summary,
    }


def main():
    RESULTS.mkdir(exist_ok=True)
    with (DATA / "campaign.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 320

    scalar = check_scalar_energy_propellant(rows)
    replays = check_replays(rows)
    outer = verify_all_outer()
    mass319 = verify_case319()

    barriers = json.loads((DATA / "barriers.json").read_text())
    bounds_mm = {r["case"]: r["bound_mm_s"] for r in outer}
    bounds_mm[319] = mass319["speed_upper_mm_s"]
    assert len(bounds_mm) == 9
    for cid_str, info in barriers.items():
        cid = int(cid_str)
        expected_mm = int((D(str(info["upper"])) * 1000000).to_integral_value(rounding=ROUND_CEILING))
        assert bounds_mm[cid] == expected_mm

    cert319 = json.loads((DATA / "certificates/mass_319_certificate.json").read_text())
    assert cert319["proof_box_counts"]["mass_checks"] == mass319["checked_boxes"]
    natural_boxes = cert319["proof_box_counts"]["mass_checks_natural"]
    hist_margins = [h["minimum_margin"] for h in cert319["historical"]]
    assert all(a > b > 0 for a, b in zip(hist_margins, hist_margins[1:]))

    summary = {
        "total_cases": len(rows),
        "scalar_bounds": scalar,
        "replays": replays,
        "outer_barriers": outer,
        "outer_total_boxes": sum(r["cover_boxes"] for r in outer),
        "case319_barrier": mass319,
        "case319_natural_boxes": natural_boxes,
        "case319_taylor_reduction_factor": natural_boxes / mass319["checked_boxes"],
        "case319_historical_witnesses": cert319["historical"],
    }
    (RESULTS / "verification_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"Verified 320 cases: {replays['verified_total']} trajectories, "
        f"{scalar['chemical_exclusions']} chemical exclusions, "
        f"{len(outer) + 1} barrier groups ({summary['outer_total_boxes']} Bernstein + "
        f"{mass319['checked_boxes']} Taylor boxes; reduction {summary['case319_taylor_reduction_factor']:.1f}x)."
    )


if __name__ == "__main__":
    main()

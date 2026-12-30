#!/usr/bin/env python3
"""
Stage 7b: Multi-objective candidate ranking & Pareto frontier analysis.
Combines available outputs from Stages 2-7 without penalizing missing metrics:
- Consensus docking z-score (docking_protocol_comparison.csv, incl. sign-aligned GNINA CNN)
- GNINA CNN pose score (docking_protocol_comparison.csv)
- ADMET/CNS heuristic profile + RDKit Morgan ECFP4 Tanimoto similarity vs. reference (admet_filtered.csv)
- Post-MD mean backbone RMSD stability (multi_ligand_trajectory.csv)
- MM/GBSA binding free energy ΔG (mmpbsa_summary.csv)
Exports results/candidate_ranking_composite.csv.
"""

from __future__ import annotations

import csv
from pathlib import Path
import yaml

WEIGHTS = {
    "docking_z": 0.25,
    "gnina_cnn": 0.15,
    "mmgbsa": 0.25,
    "md_rmsd": 0.15,
    "admet": 0.15,
    "similarity": 0.05,
}


def read_csv_rows(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def to_float(val: object) -> float | None:
    try:
        if val is None or str(val).strip() == "":
            return None
        return float(val)
    except ValueError:
        return None


def norm_linear(values: list[float | None], lower_is_better: bool) -> list[float | None]:
    valid = [v for v in values if v is not None]
    if not valid:
        return [None for _ in values]
    lo, hi = min(valid), max(valid)
    span = hi - lo
    if span < 1e-9:
        return [100.0 if v is not None else None for v in values]
    out: list[float | None] = []
    for v in values:
        if v is None:
            out.append(None)
        else:
            frac = (hi - v) / span if lower_is_better else (v - lo) / span
            out.append(round(max(0.0, min(100.0, frac * 100.0)), 1))
    return out


def admet_score_from_row(row: dict | None) -> float | None:
    if not row:
        return None
    score = 100.0
    if str(row.get("lipinski_pass", "")).lower() != "true":
        score -= 30.0
    if str(row.get("veber_pass", "")).lower() != "true":
        score -= 20.0
    if str(row.get("bbb_pass", "")).lower() != "true":
        score -= 15.0
    pains = int(to_float(row.get("pains_alerts")) or 0)
    if pains > 0:
        score -= min(40.0, pains * 25.0)
    return max(0.0, score)


def main() -> None:
    cfg = yaml.safe_load(Path("config/config.yaml").read_text(encoding="utf-8"))
    out_dir = Path(cfg["project"]["output_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)

    admet_map = {r["ligand"]: r for r in read_csv_rows(out_dir / "admet_filtered.csv") if r.get("ligand")}
    proto_map = {
        r["ligand"]: r
        for r in read_csv_rows(out_dir / "docking_protocol_comparison.csv")
        if r.get("ligand")
    }
    mmgbsa_map = {
        r["ligand"]: r
        for r in read_csv_rows(out_dir / "mmpbsa_summary.csv")
        if r.get("ligand")
    }
    traj_rmsd: dict[str, list[float]] = {}
    for r in read_csv_rows(out_dir / "multi_ligand_trajectory.csv"):
        lig = r.get("ligand")
        val = to_float(r.get("rmsd_mean"))
        if lig and val is not None:
            traj_rmsd.setdefault(lig, []).append(val)

    names = sorted(set(admet_map) | set(proto_map) | set(mmgbsa_map) | set(traj_rmsd))
    if not names:
        print("[Stage 7b] No result CSVs found to rank.")
        return

    raw = []
    for lig in names:
        a = admet_map.get(lig)
        p = proto_map.get(lig)
        m = mmgbsa_map.get(lig)
        rmsds = traj_rmsd.get(lig, [])
        raw.append(
            {
                "ligand": lig,
                "is_reference": (
                    str((a or {}).get("is_reference", "")).lower() == "true"
                    or str((p or {}).get("is_reference", "")).lower() == "true"
                ),
                "docking_z": to_float((p or {}).get("consensus_z")),
                "gnina_cnn": to_float((p or {}).get("gnina_cnn_score")),
                "mmgbsa": to_float((m or {}).get("delta_g_total") or (m or {}).get("deltaGTotal")),
                "md_rmsd": (sum(rmsds) / len(rmsds)) if rmsds else None,
                "admet": admet_score_from_row(a),
                "similarity": to_float((a or {}).get("ref_tanimoto_ecfp4")),
                "pains_alerts": int(to_float((a or {}).get("pains_alerts")) or 0),
            }
        )

    n_dock = norm_linear([r["docking_z"] for r in raw], True)
    n_cnn = norm_linear([r["gnina_cnn"] for r in raw], False)
    n_mm = norm_linear([r["mmgbsa"] for r in raw], True)
    n_rmsd = norm_linear([r["md_rmsd"] for r in raw], True)

    scored = []
    for idx, r in enumerate(raw):
        subs = {
            "docking_z": n_dock[idx],
            "gnina_cnn": n_cnn[idx],
            "mmgbsa": n_mm[idx],
            "md_rmsd": n_rmsd[idx],
            "admet": r["admet"],
            "similarity": (r["similarity"] * 100.0) if r["similarity"] is not None else None,
        }
        w_sum = 0.0
        val_sum = 0.0
        avail = 0
        for k, w in WEIGHTS.items():
            v = subs.get(k)
            if v is not None:
                avail += 1
                w_sum += w
                val_sum += v * w
        composite = round(val_sum / w_sum, 1) if w_sum > 0 else 0.0
        scored.append((r, subs, avail, composite))

    pareto_dims = ("mmgbsa", "docking_z", "admet", "md_rmsd")
    out_rows = []
    for i, (r, subs_a, avail, composite) in enumerate(scored):
        dominated = False
        if r["pains_alerts"] == 0:
            for j, (rj, subs_b, _, _) in enumerate(scored):
                if i == j or rj["pains_alerts"] > 0:
                    continue
                shared = [d for d in pareto_dims if subs_a[d] is not None and subs_b[d] is not None]
                if len(shared) >= 2 and all(subs_b[d] >= subs_a[d] for d in shared) and any(subs_b[d] > subs_a[d] for d in shared):
                    dominated = True
                    break
        out_rows.append(
            {
                "ligand": r["ligand"],
                "is_reference": r["is_reference"],
                "composite_score_0_100": f"{composite:.1f}",
                "metrics_available": f"{avail}/6",
                "consensus_z": f"{r['docking_z']:.3f}" if r["docking_z"] is not None else "",
                "gnina_cnn_score": f"{r['gnina_cnn']:.3f}" if r["gnina_cnn"] is not None else "",
                "mmgbsa_dg_kcal_mol": f"{r['mmgbsa']:.2f}" if r["mmgbsa"] is not None else "",
                "mean_rmsd_nm": f"{r['md_rmsd']:.3f}" if r["md_rmsd"] is not None else "",
                "admet_score": f"{r['admet']:.0f}" if r["admet"] is not None else "",
                "ref_tanimoto_ecfp4": f"{r['similarity']:.3f}" if r["similarity"] is not None else "",
                "pains_alerts": r["pains_alerts"],
                "pareto_optimal": (r["pains_alerts"] == 0 and not dominated and avail >= 2),
            }
        )

    out_rows.sort(key=lambda x: -float(x["composite_score_0_100"]))
    for rank, row in enumerate(out_rows, start=1):
        row["rank"] = rank

    fields = [
        "rank", "ligand", "is_reference", "composite_score_0_100", "metrics_available",
        "consensus_z", "gnina_cnn_score", "mmgbsa_dg_kcal_mol", "mean_rmsd_nm",
        "admet_score", "ref_tanimoto_ecfp4", "pains_alerts", "pareto_optimal",
    ]
    out_path = out_dir / "candidate_ranking_composite.csv"
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        writer.writerows(out_rows)
    print(f"[Stage 7b] Project sample1: ranked {len(out_rows)} candidates -> {out_path}")


if __name__ == "__main__":
    main()

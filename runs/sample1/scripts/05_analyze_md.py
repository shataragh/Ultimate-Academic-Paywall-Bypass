#!/usr/bin/env python3
"""
Stage 5: Post-simulation biophysical trajectory & energy analysis for GROMACS runs.
Computes PBC-corrected trajectories and extracts:
- RMSD (backbone) -> rmsd.xvg
- RMSF (per residue C-alpha) -> rmsf.xvg
- Radius of Gyration (Rg) -> gyrate.xvg
- Solvent Accessible Surface Area (SASA) -> sasa.xvg
- Hydrogen bonds (protein-protein & protein-ligand when holo) -> hbond.xvg, hbond_lig.xvg
- Secondary structure composition -> dssp_num.xvg
- Thermodynamics (Temperature, Potential, Total Energy) -> temp.xvg, tot_energy.xvg
- Convergence diagnostics (final 20% RMSD slope/SD & temperature drift) -> results/md_convergence.csv
- Protein-ligand contact & H-bond occupancy % (via MDAnalysis) -> results/contact_occupancy.csv
Mirrors canonical files into results/ (and results/md/) for direct web visualizer pulling.
"""

from __future__ import annotations

import csv
import math
import re
import shutil
import subprocess
from pathlib import Path

import yaml


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_xvg(path: Path) -> list[tuple[float, float]]:
    if not path.exists():
        return []
    points: list[tuple[float, float]] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            s = line.strip()
            if not s or s.startswith(("#", "@")):
                continue
            cols = s.split()
            if len(cols) >= 2:
                points.append((float(cols[0]), float(cols[1])))
    return points


def detect_ligand_group(idx_path: Path) -> str | None:
    if not idx_path.exists():
        return None
    for line in idx_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        m = re.match(r"^\s*\[\s*([^\]]+?)\s*\]", line)
        if m:
            grp = m.group(1).strip()
            if grp.lower() in {"lig", "unk", "mol", "ligand"}:
                return grp
    return None


def compute_convergence(
    ligand: str,
    replicate: str,
    rmsd_pts: list[tuple[float, float]],
    temp_pts: list[tuple[float, float]],
    target_temp_k: float,
) -> dict:
    n = len(rmsd_pts)
    if n == 0:
        return {
            "ligand": ligand,
            "replicate": replicate,
            "frames": 0,
            "final_rmsd_nm": "0.000",
            "tail_rmsd_sd_nm": "0.000",
            "tail_rmsd_slope_nm_per_ns": "0.0000",
            "mean_temp_k": f"{target_temp_k:.2f}",
            "temp_drift_k": "0.00",
            "status": "NO_DATA",
        }

    tail_n = max(3, int(math.ceil(n * 0.2)))
    tail = rmsd_pts[-tail_n:]
    xs = [p[0] for p in tail]
    ys = [p[1] for p in tail]
    mean_x = sum(xs) / len(xs)
    mean_y = sum(ys) / len(ys)
    var_y = sum((y - mean_y) ** 2 for y in ys) / len(ys)
    sd_y = math.sqrt(var_y)
    denom = sum((x - mean_x) ** 2 for x in xs)
    slope = (sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys)) / denom) if denom > 1e-12 else 0.0

    mean_temp = target_temp_k
    temp_drift = 0.0
    if temp_pts:
        t_tail = temp_pts[-max(3, int(math.ceil(len(temp_pts) * 0.2))):]
        mean_temp = sum(v for _, v in t_tail) / len(t_tail)
        temp_drift = mean_temp - target_temp_k

    if n < 5:
        status = "CHECK_EXTEND"
    elif abs(slope) <= 0.02 and sd_y <= 0.08 and (not temp_pts or abs(temp_drift) <= 5.0):
        status = "CONVERGED"
    else:
        status = "CHECK_EXTEND"

    return {
        "ligand": ligand,
        "replicate": replicate,
        "frames": n,
        "final_rmsd_nm": f"{rmsd_pts[-1][1]:.3f}",
        "tail_rmsd_sd_nm": f"{sd_y:.3f}",
        "tail_rmsd_slope_nm_per_ns": f"{slope:.4f}",
        "mean_temp_k": f"{mean_temp:.2f}",
        "temp_drift_k": f"{temp_drift:.2f}",
        "status": status,
    }


def run_gmx(args: list[str], stdin_text: str, cwd: Path) -> None:
    gmx_bin = shutil.which("gmx") or shutil.which("gmx_mpi") or "gmx"
    subprocess.run([gmx_bin, *args], input=stdin_text, text=True, check=True, cwd=cwd)


def analyze_replicate(
    rep_dir: Path,
    summary_rows: list[dict],
    conv_rows: list[dict],
    target_temp_k: float,
) -> None:
    if not (rep_dir / "md.xtc").exists() or not (rep_dir / "md.tpr").exists():
        print(f"  [skip] No md.xtc / md.tpr found in {rep_dir}")
        return

    run_gmx(
        ["trjconv", "-s", "md.tpr", "-f", "md.xtc", "-o", "md_noPBC.xtc", "-pbc", "mol", "-center"],
        stdin_text="Protein\nSystem\n",
        cwd=rep_dir,
    )
    run_gmx(
        ["rms", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "rmsd.xvg", "-tu", "ns"],
        stdin_text="Backbone\nBackbone\n",
        cwd=rep_dir,
    )
    run_gmx(
        ["rmsf", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "rmsf.xvg", "-res"],
        stdin_text="C-alpha\n",
        cwd=rep_dir,
    )
    run_gmx(
        ["gyrate", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "gyrate.xvg"],
        stdin_text="Protein\n",
        cwd=rep_dir,
    )
    run_gmx(
        ["sasa", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "sasa.xvg"],
        stdin_text="Protein\n",
        cwd=rep_dir,
    )
    run_gmx(
        ["hbond", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-num", "hbond.xvg"],
        stdin_text="Protein\nProtein\n",
        cwd=rep_dir,
    )

    lig_group = detect_ligand_group(rep_dir / "index.ndx")
    if lig_group:
        try:
            run_gmx(
                ["hbond", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-n", "index.ndx", "-num", "hbond_lig.xvg"],
                stdin_text=f"Protein\n{lig_group}\n",
                cwd=rep_dir,
            )
        except subprocess.CalledProcessError:
            print(f"  [note] Protein-ligand hbond skipped for {rep_dir}")

    if (rep_dir / "md.edr").exists():
        try:
            run_gmx(["energy", "-f", "md.edr", "-o", "temp.xvg"], stdin_text="Temperature\n0\n", cwd=rep_dir)
            run_gmx(["energy", "-f", "md.edr", "-o", "tot_energy.xvg"], stdin_text="Total-Energy\n0\n", cwd=rep_dir)
        except subprocess.CalledProcessError:
            print(f"  [note] gmx energy extraction skipped for {rep_dir}")
    # Optional GROMACS 2023+ secondary structure analysis (gmx dssp)
    try:
        run_gmx(
            ["dssp", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "dssp.dat", "-num", "dssp_num.xvg"],
            stdin_text="Protein\n",
            cwd=rep_dir,
        )
    except subprocess.CalledProcessError:
        print(f"  [note] gmx dssp skipped for {rep_dir}")

    # Export representative equilibrated MD snapshot via GROMOS clustering (centroid of top cluster)
    # Falls back safely to equilibrated final-frame dump or md.gro when trajectory is too short.
    if (rep_dir / "md.tpr").exists() and (rep_dir / "md_noPBC.xtc").exists():
        rmsd_all = parse_xvg(rep_dir / "rmsd.xvg")
        eq_end_ps = int(round((rmsd_all[-1][0] if rmsd_all else float(load_config().get("gromacs_md", {}).get("duration_ns", 10.0))) * 1000.0))
        eq_start_ps = max(0, int(round(eq_end_ps * 0.5)))
        clustered_ok = False
        try:
            run_gmx(
                [
                    "cluster",
                    "-s", "md.tpr",
                    "-f", "md_noPBC.xtc",
                    "-method", "gromos",
                    "-cutoff", "0.2",
                    "-b", str(eq_start_ps),
                    "-cl", "md_rep_complex.pdb",
                    "-g", "cluster.log",
                    "-clid", "cluster_id.xvg",
                ],
                stdin_text="Backbone\nSystem\n",
                cwd=rep_dir,
            )
            clustered_ok = (rep_dir / "md_rep_complex.pdb").exists() and (rep_dir / "md_rep_complex.pdb").stat().st_size > 100
            if clustered_ok:
                print(f"  [cluster] Exported GROMOS top-cluster centroid -> {rep_dir / 'md_rep_complex.pdb'}")
        except subprocess.CalledProcessError:
            clustered_ok = False
        if not clustered_ok:
            try:
                run_gmx(
                    ["trjconv", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "md_rep_complex.pdb", "-dump", str(eq_end_ps)],
                    stdin_text="System\n",
                    cwd=rep_dir,
                )
            except subprocess.CalledProcessError:
                try:
                    run_gmx(
                        ["trjconv", "-s", "md.tpr", "-f", "md.gro", "-o", "md_rep_complex.pdb"],
                        stdin_text="System\n",
                        cwd=rep_dir,
                    )
                except subprocess.CalledProcessError:
                    print(f"  [note] Representative PDB export skipped for {rep_dir}")

    rmsd = parse_xvg(rep_dir / "rmsd.xvg")
    rg = parse_xvg(rep_dir / "gyrate.xvg")
    sasa = parse_xvg(rep_dir / "sasa.xvg")
    hb = parse_xvg(rep_dir / "hbond.xvg")
    temp_pts = parse_xvg(rep_dir / "temp.xvg")
    mean = lambda arr: (sum(v for _, v in arr) / len(arr)) if arr else 0.0

    summary_rows.append(
        {
            "ligand": rep_dir.parent.name,
            "replicate": rep_dir.name,
            "mean_rmsd_nm": f"{mean(rmsd):.3f}",
            "mean_rg_nm": f"{mean(rg):.3f}",
            "mean_sasa_nm2": f"{mean(sasa):.2f}",
            "mean_hbonds": f"{mean(hb):.2f}",
        }
    )
    conv_rows.append(compute_convergence(rep_dir.parent.name, rep_dir.name, rmsd, temp_pts, target_temp_k))


def main() -> None:
    if not (shutil.which("gmx") or shutil.which("gmx_mpi")):
        raise RuntimeError("GROMACS ('gmx' / 'gmx_mpi') is required on PATH for trajectory analysis.")

    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    target_temp_k = float(cfg.get("gromacs_md", {}).get("temperature_k", 300.0))
    md_root = out_dir / "md"
    summary_rows: list[dict] = []
    conv_rows: list[dict] = []

    if not md_root.exists():
        print("[Stage 5] No results/md directory found yet.")
        return

    ref_names = {
        str(entry["name"])
        for entry in cfg.get("ligands", [])
        if entry.get("is_reference", False)
    }

    cand_xvg_copied = False
    ref_xvg_copied = False
    cand_rmsf_copied = False
    ref_rmsf_copied = False
    cand_extra_copied = False
    ref_extra_copied = False
    for rep_dir in sorted(md_root.glob("*/rep_*")):
        analyze_replicate(rep_dir, summary_rows, conv_rows, target_temp_k)
        rmsd_src = rep_dir / "rmsd.xvg"
        rmsf_src = rep_dir / "rmsf.xvg"
        lig_name = rep_dir.parent.name
        if rep_dir.name == "rep_1":
            if rmsd_src.exists():
                if lig_name in ref_names and not ref_xvg_copied:
                    shutil.copy2(rmsd_src, md_root / "rmsd_ref.xvg")
                    ref_xvg_copied = True
                elif lig_name not in ref_names and not cand_xvg_copied:
                    shutil.copy2(rmsd_src, out_dir / "gromacs_rmsd.xvg")
                    shutil.copy2(rmsd_src, out_dir / "md_rmsd.xvg")
                    shutil.copy2(rmsd_src, md_root / "rmsd.xvg")
                    cand_xvg_copied = True
            if rmsf_src.exists():
                if lig_name in ref_names and not ref_rmsf_copied:
                    shutil.copy2(rmsf_src, md_root / "rmsf_ref.xvg")
                    ref_rmsf_copied = True
                elif lig_name not in ref_names and not cand_rmsf_copied:
                    shutil.copy2(rmsf_src, out_dir / "gromacs_rmsf.xvg")
                    shutil.copy2(rmsf_src, out_dir / "md_rmsf.xvg")
                    shutil.copy2(rmsf_src, md_root / "rmsf.xvg")
                    cand_rmsf_copied = True
            if lig_name in ref_names and not ref_extra_copied:
                for fname, dst_name in [
                    ("gyrate.xvg", "gyrate_ref.xvg"),
                    ("sasa.xvg", "sasa_ref.xvg"),
                    ("hbond.xvg", "hbond_ref.xvg"),
                    ("hbond_lig.xvg", "hbond_lig_ref.xvg"),
                ]:
                    src_f = rep_dir / fname
                    if src_f.exists():
                        shutil.copy2(src_f, md_root / dst_name)
                ref_extra_copied = True
            elif lig_name not in ref_names and not cand_extra_copied:
                for fname, dst_name in [
                    ("gyrate.xvg", "gromacs_gyrate.xvg"),
                    ("sasa.xvg", "gromacs_sasa.xvg"),
                    ("hbond.xvg", "gromacs_hbond.xvg"),
                    ("hbond_lig.xvg", "gromacs_hbond_lig.xvg"),
                    ("dssp_num.xvg", "gromacs_dssp.xvg"),
                    ("cluster.log", "cluster.log"),
                ]:
                    src_f = rep_dir / fname
                    if src_f.exists():
                        shutil.copy2(src_f, out_dir / dst_name)
                cand_extra_copied = True

    out_csv = out_dir / "md_metrics_summary.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["ligand", "replicate", "mean_rmsd_nm", "mean_rg_nm", "mean_sasa_nm2", "mean_hbonds"],
        )
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"[Stage 5] Wrote {len(summary_rows)} replicate summaries -> {out_csv}")

    conv_csv = out_dir / "md_convergence.csv"
    with conv_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "ligand",
                "replicate",
                "frames",
                "final_rmsd_nm",
                "tail_rmsd_sd_nm",
                "tail_rmsd_slope_nm_per_ns",
                "mean_temp_k",
                "temp_drift_k",
                "status",
            ],
        )
        writer.writeheader()
        writer.writerows(conv_rows)
    print(f"[Stage 5] Wrote {len(conv_rows)} convergence checks -> {conv_csv}")

    # Multi-ligand replicate-averaged time-series (mean ± SD) & RMSF for interactive switcher
    try:
        import math
        import numpy as np

        def agg_series(series_list: list[list[tuple[float, float]]], max_pts: int = 80):
            valid = [s for s in series_list if len(s) >= 2]
            if not valid:
                return None, None, None
            base_x = np.array([p[0] for p in valid[0]], dtype=float)
            if len(base_x) > max_pts:
                idx = np.linspace(0, len(base_x) - 1, max_pts, dtype=int)
                base_x = base_x[idx]
            ys = [np.interp(base_x, [p[0] for p in s], [p[1] for p in s]) for s in valid]
            mat = np.vstack(ys)
            return base_x, mat.mean(axis=0), mat.std(axis=0, ddof=0)

        traj_all_rows: list[dict] = []
        rmsf_all_rows: list[dict] = []
        primary_rep_dir: Path | None = None
        for lig_dir in sorted(d for d in md_root.iterdir() if d.is_dir()):
            lig_name = lig_dir.name
            is_ref = lig_name in ref_names
            reps = sorted(d for d in lig_dir.glob("rep_*") if d.is_dir())
            if not reps:
                continue
            if primary_rep_dir is None and not is_ref:
                primary_rep_dir = reps[0]
            rmsd_l = [parse_xvg(r / "rmsd.xvg") for r in reps]
            rg_l = [parse_xvg(r / "gyrate.xvg") for r in reps]
            sasa_l = [parse_xvg(r / "sasa.xvg") for r in reps]
            hb_l = [parse_xvg(r / "hbond.xvg") for r in reps]
            rmsf_l = [parse_xvg(r / "rmsf.xvg") for r in reps]

            tx, rmsd_m, rmsd_s = agg_series(rmsd_l)
            if tx is not None:
                rg_x, rg_m, rg_s = agg_series(rg_l)
                sa_x, sa_m, sa_s = agg_series(sasa_l)
                hb_x, hb_m, hb_s = agg_series(hb_l)
                n_reps = len([s for s in rmsd_l if len(s) >= 2])
                for i, tval in enumerate(tx):
                    rg_val = float(np.interp(tval, rg_x, rg_m)) if rg_x is not None else 0.0
                    rg_sd = float(np.interp(tval, rg_x, rg_s)) if rg_x is not None else 0.0
                    sa_val = float(np.interp(tval, sa_x, sa_m)) if sa_x is not None else 0.0
                    sa_sd = float(np.interp(tval, sa_x, sa_s)) if sa_x is not None else 0.0
                    hb_val = float(np.interp(tval, hb_x, hb_m)) if hb_x is not None else 0.0
                    hb_sd = float(np.interp(tval, hb_x, hb_s)) if hb_x is not None else 0.0
                    traj_all_rows.append({
                        "ligand": lig_name,
                        "is_reference": "true" if is_ref else "false",
                        "time_ns": f"{tval:.4f}",
                        "rmsd_mean": f"{rmsd_m[i]:.4f}",
                        "rmsd_sd": f"{rmsd_s[i]:.4f}",
                        "rg_mean": f"{rg_val:.4f}",
                        "rg_sd": f"{rg_sd:.4f}",
                        "sasa_mean": f"{sa_val:.2f}",
                        "sasa_sd": f"{sa_sd:.2f}",
                        "hbonds_mean": f"{hb_val:.2f}",
                        "hbonds_sd": f"{hb_sd:.2f}",
                        "replicates": n_reps,
                    })

            rx, rfm_m, rfm_s = agg_series(rmsf_l, max_pts=400)
            if rx is not None:
                n_rf = len([s for s in rmsf_l if len(s) >= 2])
                for i, res_no in enumerate(rx):
                    rmsf_all_rows.append({
                        "ligand": lig_name,
                        "is_reference": "true" if is_ref else "false",
                        "residue": int(round(res_no)),
                        "rmsf_mean": f"{rfm_m[i]:.4f}",
                        "rmsf_sd": f"{rfm_s[i]:.4f}",
                        "replicates": n_rf,
                    })

        if traj_all_rows:
            with (out_dir / "md_trajectories_all.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(
                    fh,
                    fieldnames=[
                        "ligand", "is_reference", "time_ns",
                        "rmsd_mean", "rmsd_sd", "rg_mean", "rg_sd",
                        "sasa_mean", "sasa_sd", "hbonds_mean", "hbonds_sd", "replicates",
                    ],
                )
                w.writeheader()
                w.writerows(traj_all_rows)
            print(f"[Stage 5] Wrote multi-ligand MD trajectories ({len(traj_all_rows)} rows)")

        if rmsf_all_rows:
            with (out_dir / "md_rmsf_all.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(
                    fh,
                    fieldnames=["ligand", "is_reference", "residue", "rmsf_mean", "rmsf_sd", "replicates"],
                )
                w.writeheader()
                w.writerows(rmsf_all_rows)
            print(f"[Stage 5] Wrote multi-ligand RMSF profiles ({len(rmsf_all_rows)} rows)")

        # Essential Dynamics PCA (gmx covar / gmx anaeig) & 2D Free-Energy Landscape (gmx sham / RMSD-Rg fallback)
        if primary_rep_dir and (primary_rep_dir / "md.tpr").exists() and (primary_rep_dir / "md_noPBC.xtc").exists():
            fel_rows: list[dict] = []
            try:
                run_gmx(["covar", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-o", "eigenval.xvg", "-v", "eigenvec.trr"], stdin_text="Backbone\nBackbone\n", cwd=primary_rep_dir)
                run_gmx(["anaeig", "-s", "md.tpr", "-f", "md_noPBC.xtc", "-v", "eigenvec.trr", "-first", "1", "-last", "2", "-2d", "pca_2d.xvg"], stdin_text="Backbone\nBackbone\n", cwd=primary_rep_dir)
                pca_pts = parse_xvg(primary_rep_dir / "pca_2d.xvg")
                if len(pca_pts) >= 20:
                    xs = np.array([p[0] for p in pca_pts])
                    ys = np.array([p[1] for p in pca_pts])
                    hist, xedges, yedges = np.histogram2d(xs, ys, bins=18)
                    max_c = float(hist.max())
                    kbt = 0.00831446 * target_temp_k
                    if max_c > 0:
                        for ix in range(hist.shape[0]):
                            for iy in range(hist.shape[1]):
                                cnt = float(hist[ix, iy])
                                fe = -kbt * math.log(cnt / max_c) if cnt > 0 else 18.0
                                fel_rows.append({
                                    "pc1": f"{0.5 * (xedges[ix] + xedges[ix + 1]):.3f}",
                                    "pc2": f"{0.5 * (yedges[iy] + yedges[iy + 1]):.3f}",
                                    "free_energy_kj": f"{fe:.3f}",
                                    "method": "PCA",
                                })
            except Exception as exc:
                print(f"  [note] PCA covar/anaeig skipped ({exc}); using RMSD-Rg 2D FEL fallback.")

            if not fel_rows:
                rmsd_p = parse_xvg(primary_rep_dir / "rmsd.xvg")
                rg_p = parse_xvg(primary_rep_dir / "gyrate.xvg")
                n_min = min(len(rmsd_p), len(rg_p))
                if n_min >= 10:
                    xs = np.array([rmsd_p[i][1] for i in range(n_min)])
                    ys = np.array([rg_p[i][1] for i in range(n_min)])
                    hist, xedges, yedges = np.histogram2d(xs, ys, bins=16)
                    max_c = float(hist.max())
                    kbt = 0.00831446 * target_temp_k
                    if max_c > 0:
                        for ix in range(hist.shape[0]):
                            for iy in range(hist.shape[1]):
                                cnt = float(hist[ix, iy])
                                fe = -kbt * math.log(cnt / max_c) if cnt > 0 else 16.0
                                fel_rows.append({
                                    "pc1": f"{0.5 * (xedges[ix] + xedges[ix + 1]):.4f}",
                                    "pc2": f"{0.5 * (yedges[iy] + yedges[iy + 1]):.4f}",
                                    "free_energy_kj": f"{fe:.3f}",
                                    "method": "RMSD-Rg",
                                })

            if fel_rows:
                with (out_dir / "fel_2d.csv").open("w", newline="", encoding="utf-8") as fh:
                    w = csv.DictWriter(fh, fieldnames=["pc1", "pc2", "free_energy_kj", "method"])
                    w.writeheader()
                    w.writerows(fel_rows)
                print(f"[Stage 5] Wrote 2D Free-Energy Landscape ({len(fel_rows)} bins)")
    except Exception as exc:
        print(f"  [note] Multi-ligand / FEL export skipped ({exc})")

    # MDAnalysis cross-check & protein-ligand contact / H-bond occupancy %
    try:
        import numpy as np
        import MDAnalysis as mda
        from MDAnalysis.analysis import distances, rms

        mda_rows: list[dict] = []
        occ_rows: list[dict] = []
        for rep_dir in sorted(md_root.glob("*/rep_*")):
            tpr = rep_dir / "md.tpr"
            xtc = rep_dir / "md_noPBC.xtc"
            if not (tpr.exists() and xtc.exists()):
                continue
            u = mda.Universe(str(tpr), str(xtc))
            if cfg.get("accessories", {}).get("mdanalysis", False):
                r = rms.RMSD(u, select="backbone").run()
                mean_rmsd_a = float(r.results.rmsd[:, 2].mean())
                mda_rows.append({
                    "ligand": rep_dir.parent.name,
                    "replicate": rep_dir.name,
                    "frames": len(u.trajectory),
                    "mda_mean_rmsd_A": f"{mean_rmsd_a:.3f}",
                })

            lig = u.select_atoms("resname LIG UNK MOL")
            prot = u.select_atoms("protein and not name H*")
            if len(lig) == 0 or len(prot) == 0:
                continue
            lig_heavy = lig.select_atoms("not name H*")
            if len(lig_heavy) == 0:
                lig_heavy = lig
            lig_polar = lig_heavy.select_atoms("name N* O* S* F*")
            residues = list(prot.residues)
            contact_hits = {res.ix: 0 for res in residues}
            hbond_hits = {res.ix: 0 for res in residues}
            min_dist_sum = {res.ix: 0.0 for res in residues}
            n_frames = 0
            for _ts in u.trajectory:
                n_frames += 1
                lig_pos = lig_heavy.positions
                lig_ppos = lig_polar.positions if len(lig_polar) > 0 else None
                for res in residues:
                    r_heavy = res.atoms.select_atoms("not name H*")
                    if len(r_heavy) == 0:
                        continue
                    dmat = distances.distance_array(r_heavy.positions, lig_pos, box=u.dimensions)
                    mdist = float(dmat.min())
                    min_dist_sum[res.ix] += mdist
                    if mdist <= 4.0:
                        contact_hits[res.ix] += 1
                    if lig_ppos is not None:
                        r_polar = r_heavy.select_atoms("name N* O* S* F*")
                        if len(r_polar) > 0:
                            pdmat = distances.distance_array(r_polar.positions, lig_ppos, box=u.dimensions)
                            if float(pdmat.min()) <= 3.5:
                                hbond_hits[res.ix] += 1

            if n_frames > 0:
                rep_occ = []
                for res in residues:
                    c_pct = 100.0 * contact_hits[res.ix] / n_frames
                    h_pct = 100.0 * hbond_hits[res.ix] / n_frames
                    if c_pct >= 5.0 or h_pct >= 2.0:
                        if h_pct >= 15.0:
                            itype = "H-bond"
                            occ_val = h_pct
                        elif res.resname.upper() in {"ASP", "GLU", "LYS", "ARG", "HIS", "HID", "HIE", "HIP"} and c_pct >= 20.0:
                            itype = "Polar/Salt-bridge"
                            occ_val = c_pct
                        else:
                            itype = "Hydrophobic"
                            occ_val = c_pct
                        rep_occ.append({
                            "ligand": rep_dir.parent.name,
                            "replicate": rep_dir.name,
                            "residue": f"{res.resname}{res.resid}",
                            "interaction_type": itype,
                            "occupancy_pct": f"{occ_val:.1f}",
                            "frames": n_frames,
                            "mean_min_dist_a": f"{min_dist_sum[res.ix] / n_frames:.2f}",
                            "_sort": occ_val,
                        })
                rep_occ.sort(key=lambda item: item["_sort"], reverse=True)
                for item in rep_occ[:15]:
                    item.pop("_sort", None)
                    occ_rows.append(item)

        if mda_rows:
            mda_csv = out_dir / "mda_summary.csv"
            with mda_csv.open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=["ligand", "replicate", "frames", "mda_mean_rmsd_A"])
                w.writeheader()
                w.writerows(mda_rows)
            print(f"[Accessory] MDAnalysis summary -> {mda_csv}")

        if occ_rows:
            occ_csv = out_dir / "contact_occupancy.csv"
            with occ_csv.open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(
                    fh,
                    fieldnames=[
                        "ligand",
                        "replicate",
                        "residue",
                        "interaction_type",
                        "occupancy_pct",
                        "frames",
                        "mean_min_dist_a",
                    ],
                )
                w.writeheader()
                w.writerows(occ_rows)
            print(f"[Stage 5] Wrote {len(occ_rows)} contact/H-bond occupancy rows -> {occ_csv}")
    except Exception as exc:
        print(f"[Stage 5] MDAnalysis occupancy/cross-check skipped ({exc})")


if __name__ == "__main__":
    main()

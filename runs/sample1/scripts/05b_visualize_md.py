#!/usr/bin/env python3
"""
Stage 5b: Automated, publication-grade post-MD dynamics & interaction visualization.
Project: sample1 (MOLECULAR BASIS FOR AMYLOID FIBRIL FORMATION AND STABILITY (PDB: 2BFI))

Generates 300 DPI Matplotlib figures in results/figures/md/:
1. fig_md_rmsd.png            — Backbone RMSD across all replicates (mean ± SD + reference + final-20% window)
2. fig_md_rmsf.png            — Per-residue C-alpha RMSF (candidate vs reference, mean ± SD, highlights binding-pocket residues)
3. fig_md_global_metrics.png  — Synchronized 3-panel Rg, SASA, and H-bond count time series
4. fig_md_contact_occupancy.png — Persistent MD H-bond/contact occupancy % (with 50% threshold line)
5. fig_md_mmgbsa_hotspots.png — Per-residue MM/GBSA decomposition hotspot chart (when available)
6. fig_md_prolif_barcode.png  — Optional ProLIF trajectory interaction barcode + HTML report (when prolif is installed)
7. Automated VMD (.vmd Tcl — safest default for massive MD trajectories, GPU GLSL & smoothing),
   plus PyMOL (.pml) & UCSF ChimeraX (.cxc) 3D scripts for:
   - Representative MD complex & full .gro/.xtc trajectory with binding-pocket H-bonds
   - RMSF B-factor putty / Beta-spectrum flexibility visualization mapped from real rmsf.xvg values
8. Writes results/figures/md/manifest.json recording software provenance.
"""

from __future__ import annotations

import csv
import datetime
import json
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

# Okabe-Ito colorblind-safe palette
CANDIDATE_COLOR = "#0072B2"
REFERENCE_COLOR = "#475569"
OCC_COLORS = {
    "H-bond": "#0072B2",
    "Hydrophobic": "#E69F00",
    "Polar/Salt-bridge": "#009E73",
}


def load_config(path: str = "config/config.yaml") -> dict:
    try:
        import yaml
        return yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def parse_xvg(path: Path) -> list[tuple[float, float]]:
    if not path.exists():
        return []
    pts: list[tuple[float, float]] = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("@"):
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        try:
            pts.append((float(parts[0]), float(parts[1])))
        except ValueError:
            continue
    return pts


def extract_res_num(res_label: str) -> int | None:
    m = re.search(r"(\d+)", res_label)
    return int(m.group(1)) if m else None


def aggregate_replicates(series_list: list[list[tuple[float, float]]]):
    import numpy as np
    non_empty = [s for s in series_list if len(s) >= 2]
    if not non_empty:
        return None, None, None
    xs = np.array([p[0] for p in non_empty[0]], dtype=float)
    ys_all = []
    for s in non_empty:
        sx = np.array([p[0] for p in s], dtype=float)
        sy = np.array([p[1] for p in s], dtype=float)
        ys_all.append(np.interp(xs, sx, sy))
    arr = np.vstack(ys_all)
    return xs, arr.mean(axis=0), arr.std(axis=0, ddof=0)


def write_rmsf_bfactor_pdb(src_pdb: Path, rmsf_pts: list[tuple[float, float]], dst_pdb: Path) -> bool:
    if not src_pdb.exists() or not rmsf_pts:
        return False
    # Map residue number -> RMSF (scaled to Angstrom x 10 or raw nm*10 for crisp B-factor visibility)
    rmsf_map = {int(round(res)): val * 10.0 for res, val in rmsf_pts}
    out_lines: list[str] = []
    for line in src_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 66:
            try:
                resnum = int(line[22:26].strip())
            except ValueError:
                resnum = -1
            bfac = rmsf_map.get(resnum, 0.0) if line.startswith("ATOM  ") else 0.0
            out_lines.append(f"{line[:60]}{bfac:6.2f}{line[66:]}")
        else:
            out_lines.append(line)
    dst_pdb.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return True


def write_md_3d_scripts(
    rep_pdb: Path,
    rmsf_bfactor_pdb: Path | None,
    ligand_name: str,
    contact_residues: list[str],
    out_dir: Path,
    render_png: bool,
    rep_dir: Path | None = None,
) -> tuple[list[str], list[str]]:
    scripts: list[str] = []
    rendered: list[str] = []
    safe = "".join(ch if ch.isalnum() or ch in "_-" else "_" for ch in ligand_name)
    res_ids = sorted({str(extract_res_num(r)) for r in contact_residues if extract_res_num(r) is not None}, key=int)
    resi_expr = "+".join(res_ids) if res_ids else ""

    # 1. MD representative complex interaction script
    pml_int = out_dir / f"{safe}_md_interactions.pml"
    cxc_int = out_dir / f"{safe}_md_interactions.cxc"
    png_int = out_dir / f"{safe}_md_interactions_3d.png"
    pml_lines = [
        f"# Auto-generated PyMOL MD representative snapshot for {ligand_name}",
        f"load {rep_pdb.resolve()}, md_complex",
        "bg_color white",
        "set ray_opaque_background, on",
        "set antialias, 2",
        "set ray_trace_mode, 1",
        "set cartoon_transparency, 0.25",
        "set cartoon_color, gray80",
        "hide everything",
        "show cartoon, polymer.protein",
        "select lig, organic or resn UNL+LIG+MOL+INH",
        "show sticks, lig",
        "color marine, lig and elem C",
        "util.cnc lig",
    ]
    if resi_expr:
        pml_lines += [
            f"select pocket, polymer.protein and resi {resi_expr}",
            "show sticks, pocket and sidechain",
            "color wheat, pocket and elem C",
            "util.cnc pocket",
            "distance hbonds, lig and (elem N or elem O), pocket and (elem N or elem O), 3.6, mode=2",
            "set dash_color, marine, hbonds",
            "set dash_width, 2.5, hbonds",
            "hide labels, hbonds",
            "label pocket and name CA, '%s%s' % (resn, resi)",
            "set label_size, 14",
            "set label_color, black",
            "set label_outline_color, white",
        ]
    else:
        pml_lines += [
            "select pocket, byres (polymer.protein within 4.5 of lig)",
            "show sticks, pocket and sidechain",
            "color wheat, pocket and elem C",
            "util.cnc pocket",
        ]
    pml_lines += ["orient lig or pocket", "zoom lig or pocket, 4.5"]
    if render_png:
        pml_lines += [f"png {png_int.resolve()}, width=1800, height=1200, dpi=300, ray=1", "quit"]
    pml_int.write_text("\n".join(pml_lines) + "\n", encoding="utf-8")
    scripts.append(str(pml_int))

    cxc_lines = [
        f"# Auto-generated UCSF ChimeraX MD representative snapshot for {ligand_name}",
        f"open {rep_pdb.resolve()}",
        "set bgColor white",
        "lighting soft",
        "graphics silhouettes true width 1.5",
        "hide atoms",
        "cartoon protein",
        "color protein #cbd5e1",
        "select ligand",
        "show sel atoms",
        "style sel stick",
        "color sel & C #0072b2",
        "color sel byhetero",
    ]
    if res_ids:
        cxc_lines += [
            f"select :{','.join(res_ids)} & protein",
            "show sel atoms",
            "style sel stick",
            "hbonds sel restrict cross color #0072b2 radius 0.06 dashes 6",
            "label sel & @CA text '{0.name}{0.number}' color black height 0.9",
        ]
    cxc_lines += ["view ligand", "zoom 0.85"]
    cxc_int.write_text("\n".join(cxc_lines) + "\n", encoding="utf-8")
    scripts.append(str(cxc_int))

    # VMD Tcl trajectory script (default MD visualizer: handles large XTC/GRO/LAMMPSTRJ trajectories & GPU GLSL)
    vmd_traj = out_dir / f"{safe}_md_trajectory.vmd"
    gro_path = (rep_dir / "md.gro") if rep_dir else None
    xtc_path = (rep_dir / "md_noPBC.xtc") if rep_dir else None
    has_full_traj = bool(gro_path and gro_path.exists() and xtc_path and xtc_path.exists())
    vmd_res_list = " ".join(res_ids)
    vmd_lines = [
        f"# VMD Tcl Trajectory Script (Default MD Viewer) for {ligand_name}",
        f"# Launch GUI: vmd -e {vmd_traj.name}",
        f"# Batch check: vmd -dispdev text -eofexit -e {vmd_traj.name}",
        "display rendermode GLSL",
        "display projection Orthographic",
        "display depthcue off",
        "display antialias on",
        "color Display Background white",
        "axes location Off",
    ]
    if has_full_traj and gro_path and xtc_path:
        vmd_lines += [
            f"mol new {{{gro_path.resolve()}}} type gro waitfor all",
            f"mol addfile {{{xtc_path.resolve()}}} type xtc waitfor all",
        ]
    else:
        vmd_lines += [f"mol new {{{rep_pdb.resolve()}}} type pdb waitfor all"]
    vmd_lines += [
        "mol delrep 0 top",
        "mol representation NewCartoon 0.300000 14.000000 4.100000 0",
        "mol color ColorID 2",
        "mol selection {protein}",
        "mol material AOChalky",
        "mol addrep top",
        "mol representation Licorice 0.300000 14.000000 14.000000",
        "mol color Name",
        "mol selection {resname UNL LIG MOL INH or (not protein and not water and not ions)}",
        "mol material AOShiny",
        "mol addrep top",
        "mol representation Licorice 0.200000 12.000000 12.000000",
        "mol color Name",
        f"mol selection {{protein and resid {vmd_res_list} and not hydrogen}}" if vmd_res_list else "mol selection {same residue as (protein and within 4.5 of (resname UNL LIG MOL INH)) and not hydrogen}",
        "mol material Opaque",
        "mol addrep top",
        "mol representation HBonds 3.500000 30.000000 5.000000",
        "mol color ColorID 0",
        f"mol selection {{resname UNL LIG MOL INH or (protein and resid {vmd_res_list})}}" if vmd_res_list else "mol selection {protein or resname UNL LIG MOL INH}",
        "mol material Opaque",
        "mol addrep top",
    ]
    if has_full_traj:
        vmd_lines += [
            "mol smoothrep top 0 3",
            "mol smoothrep top 1 3",
            "mol smoothrep top 2 3",
        ]
    vmd_lines += [
        "display resetview",
        "scale by 1.35",
        f"# render Tachyon {out_dir.resolve()}/{safe}_vmd_scene.dat \"tachyon -aasamples 12 -res 2400 1600 %s -format TARGA -o {out_dir.resolve()}/{safe}_vmd_3d.tga\"",
    ]
    vmd_traj.write_text("\n".join(vmd_lines) + "\n", encoding="utf-8")
    scripts.append(str(vmd_traj))

    if render_png and shutil.which("pymol"):
        try:
            subprocess.run(["pymol", "-cq", str(pml_int)], check=True, timeout=180)
            if png_int.exists():
                rendered.append(str(png_int))
        except Exception as exc:
            print(f"  [warn] PyMOL MD render failed for {ligand_name}: {exc}")

    # 2. RMSF B-factor putty / spectrum view
    if rmsf_bfactor_pdb and rmsf_bfactor_pdb.exists():
        pml_putty = out_dir / f"{safe}_rmsf_putty.pml"
        cxc_putty = out_dir / f"{safe}_rmsf_putty.cxc"
        png_putty = out_dir / f"{safe}_rmsf_putty_3d.png"
        putty_lines = [
            f"# RMSF B-factor putty map (B = RMSF_nm * 10 = Angstrom) for {ligand_name}",
            f"load {rmsf_bfactor_pdb.resolve()}, rmsf_map",
            "bg_color white",
            "set ray_opaque_background, on",
            "set antialias, 2",
            "hide everything",
            "cartoon putty, polymer.protein",
            "show cartoon, polymer.protein",
            "spectrum b, blue_white_red, polymer.protein",
            "select lig, organic or resn UNL+LIG+MOL+INH",
            "show sticks, lig",
            "color black, lig and elem C",
            "util.cnc lig",
            "orient polymer.protein",
            "zoom polymer.protein, 2.0",
        ]
        if render_png:
            putty_lines += [f"png {png_putty.resolve()}, width=1800, height=1200, dpi=300, ray=1", "quit"]
        pml_putty.write_text("\n".join(putty_lines) + "\n", encoding="utf-8")
        scripts.append(str(pml_putty))

        cxc_putty_lines = [
            f"# ChimeraX RMSF B-factor coloring (B = RMSF in Angstrom) for {ligand_name}",
            f"open {rmsf_bfactor_pdb.resolve()}",
            "set bgColor white",
            "lighting soft",
            "cartoon protein",
            "color byattribute bfactor protein palette blue:white:red",
            "key blue:white:red pos 0.05,0.08 size 0.3,0.03 showTool false",
            "view",
        ]
        cxc_putty.write_text("\n".join(cxc_putty_lines) + "\n", encoding="utf-8")
        scripts.append(str(cxc_putty))

        vmd_beta = out_dir / f"{safe}_vmd_rmsf_beta.vmd"
        vmd_beta_lines = [
            f"# VMD Tcl RMSF Beta Flexibility Map (Beta = RMSF in Angstrom) for {ligand_name}",
            "display rendermode GLSL",
            "display projection Orthographic",
            "display depthcue off",
            "color Display Background white",
            "axes location Off",
            f"mol new {{{rmsf_bfactor_pdb.resolve()}}} type pdb waitfor all",
            "mol delrep 0 top",
            "color scale method BWR",
            "mol representation Tube 0.700000 12.000000",
            "mol color Beta",
            "mol selection {protein}",
            "mol material AOShiny",
            "mol addrep top",
            "mol scaleminmax top 0 0.40 5.00",
            "mol representation Licorice 0.300000 14.000000 14.000000",
            "mol color Name",
            "mol selection {resname UNL LIG MOL INH or (not protein and not water and not ions)}",
            "mol material AOShiny",
            "mol addrep top",
            "display resetview",
        ]
        vmd_beta.write_text("\n".join(vmd_beta_lines) + "\n", encoding="utf-8")
        scripts.append(str(vmd_beta))

        if render_png and shutil.which("pymol"):
            try:
                subprocess.run(["pymol", "-cq", str(pml_putty)], check=True, timeout=180)
                if png_putty.exists():
                    rendered.append(str(png_putty))
            except Exception as exc:
                print(f"  [warn] PyMOL RMSF putty render failed for {ligand_name}: {exc}")

    return scripts, rendered


def try_prolif_visualization(rep_dir: Path, fig_dir: Path) -> list[str]:
    outs: list[str] = []
    tpr = rep_dir / "md.tpr"
    xtc = rep_dir / "md_noPBC.xtc"
    if not (tpr.exists() and xtc.exists()):
        return outs
    try:
        import MDAnalysis as mda
        import prolif as plf
    except ImportError:
        return outs
    try:
        u = mda.Universe(str(tpr), str(xtc))
        lig = u.select_atoms("resname UNL LIG MOL INH")
        prot = u.select_atoms("protein")
        if len(lig) == 0 or len(prot) == 0:
            return outs
        fp = plf.Fingerprint()
        step = max(1, len(u.trajectory) // 200)
        fp.run(u.trajectory[::step], lig, prot)
        df = fp.to_dataframe()
        html_out = fig_dir / "prolif_interactions.html"
        try:
            net = fp.plot_lignetwork(plf.Molecule.from_mda(lig))
            net.save(str(html_out))
            outs.append(str(html_out))
        except Exception:
            pass
        try:
            barcode_ax = fp.plot_barcode(figsize=(10, 5))
            barcode_path = fig_dir / "fig_md_prolif_barcode.png"
            barcode_ax.figure.savefig(barcode_path, dpi=300, bbox_inches="tight")
            outs.append(str(barcode_path))
        except Exception:
            pass
        if len(df) > 0:
            df.to_csv(fig_dir / "prolif_fingerprint.csv")
            outs.append(str(fig_dir / "prolif_fingerprint.csv"))
        print(f"  [ProLIF] Exported {len(outs)} interaction artifact(s) from {rep_dir}")
    except Exception as exc:
        print(f"  [note] ProLIF visualization skipped for {rep_dir}: {exc}")
    return outs


def main() -> None:
    cfg = load_config()
    out_dir = Path("results")
    md_root = out_dir / "md"
    fig_dir = out_dir / "figures" / "md"
    scenes_dir = fig_dir / "scenes_3d"
    fig_dir.mkdir(parents=True, exist_ok=True)
    scenes_dir.mkdir(parents=True, exist_ok=True)

    print("[Stage 5b] Building automated post-MD RMSD, RMSF & interaction visualizations...")
    ref_names = {
        str(entry["name"])
        for entry in cfg.get("ligands", [])
        if entry.get("is_reference", False)
    }

    cand_rmsd_reps: list[list[tuple[float, float]]] = []
    ref_rmsd_reps: list[list[tuple[float, float]]] = []
    cand_rmsf_reps: list[list[tuple[float, float]]] = []
    ref_rmsf_reps: list[list[tuple[float, float]]] = []
    cand_rg_reps: list[list[tuple[float, float]]] = []
    cand_sasa_reps: list[list[tuple[float, float]]] = []
    cand_hb_reps: list[list[tuple[float, float]]] = []
    cand_hblig_reps: list[list[tuple[float, float]]] = []

    primary_cand_name = None
    primary_rep_dir: Path | None = None

    if md_root.exists():
        for rep_dir in sorted(md_root.glob("*/rep_*")):
            lig = rep_dir.parent.name
            is_ref = lig in ref_names
            rmsd = parse_xvg(rep_dir / "rmsd.xvg")
            rmsf = parse_xvg(rep_dir / "rmsf.xvg")
            if is_ref:
                if rmsd: ref_rmsd_reps.append(rmsd)
                if rmsf: ref_rmsf_reps.append(rmsf)
            else:
                if primary_cand_name is None:
                    primary_cand_name = lig
                    primary_rep_dir = rep_dir
                if rmsd: cand_rmsd_reps.append(rmsd)
                if rmsf: cand_rmsf_reps.append(rmsf)
                rg = parse_xvg(rep_dir / "gyrate.xvg")
                sasa = parse_xvg(rep_dir / "sasa.xvg")
                hb = parse_xvg(rep_dir / "hbond.xvg")
                hblig = parse_xvg(rep_dir / "hbond_lig.xvg")
                if rg: cand_rg_reps.append(rg)
                if sasa: cand_sasa_reps.append(sasa)
                if hb: cand_hb_reps.append(hb)
                if hblig: cand_hblig_reps.append(hblig)

    # Read contact occupancy for highlighting binding-pocket residues on RMSF plot
    occ_rows: list[dict] = []
    occ_csv = out_dir / "contact_occupancy.csv"
    if occ_csv.exists():
        occ_rows = list(csv.DictReader(occ_csv.open("r", encoding="utf-8")))
    pocket_res_nums = sorted({
        extract_res_num(r.get("residue", ""))
        for r in occ_rows
        if float(r.get("occupancy_pct") or 0) >= 25.0 and extract_res_num(r.get("residue", "")) is not None
    })

    figures: list[str] = []
    notes: list[str] = []
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np

        plt.rcParams.update({
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#CBD5E1",
            "axes.linewidth": 0.9,
            "savefig.dpi": 300,
        })

        # 1. RMSD multi-replicate figure (NEVER skipped when rmsd.xvg exists)
        cx, cm, cs = aggregate_replicates(cand_rmsd_reps)
        rx, rm, rs = aggregate_replicates(ref_rmsd_reps)
        if cx is not None or rx is not None:
            fig, ax = plt.subplots(figsize=(9.2, 5.0))
            if cx is not None:
                for rep in cand_rmsd_reps:
                    ax.plot([p[0] for p in rep], [p[1] for p in rep], color=CANDIDATE_COLOR, alpha=0.22, linewidth=0.9)
                ax.plot(cx, cm, color=CANDIDATE_COLOR, linewidth=2.2, label=f"Candidate mean (n={len(cand_rmsd_reps)})")
                if len(cand_rmsd_reps) > 1:
                    ax.fill_between(cx, cm - cs, cm + cs, color=CANDIDATE_COLOR, alpha=0.16, label="Candidate ±1 SD")
                tail_start = cx[int(len(cx) * 0.8)]
                ax.axvspan(tail_start, cx[-1], color="#E2E8F0", alpha=0.45, label="Final 20% convergence window")
            if rx is not None:
                ax.plot(rx, rm, color=REFERENCE_COLOR, linewidth=1.9, linestyle="--", label=f"Reference mean (n={len(ref_rmsd_reps)})")
                if len(ref_rmsd_reps) > 1:
                    ax.fill_between(rx, rm - rs, rm + rs, color=REFERENCE_COLOR, alpha=0.12)
            ax.set_xlabel("Simulation time (ns)")
            ax.set_ylabel("Backbone RMSD (nm)")
            ax.set_title("MD Backbone RMSD Stability & Replicate Convergence", fontsize=12, fontweight="bold", pad=12)
            ax.grid(linestyle="--", alpha=0.35, color="#CBD5E1")
            ax.legend(frameon=False, loc="best")
            fig.tight_layout()
            out_rmsd = fig_dir / "fig_md_rmsd.png"
            fig.savefig(out_rmsd, bbox_inches="tight")
            plt.close(fig)
            figures.append(str(out_rmsd))

        # 2. RMSF per-residue figure (with binding-pocket contact residues highlighted!)
        fx, fm, fs = aggregate_replicates(cand_rmsf_reps)
        frx, frm, frs = aggregate_replicates(ref_rmsf_reps)
        if fx is not None or frx is not None:
            fig, ax = plt.subplots(figsize=(10.2, 5.0))
            for rn in pocket_res_nums:
                ax.axvspan(rn - 0.6, rn + 0.6, color="#FDE68A", alpha=0.45, zorder=0)
            if pocket_res_nums:
                ax.axvspan(pocket_res_nums[0] - 0.6, pocket_res_nums[0] + 0.6, color="#FDE68A", alpha=0.45, label="Pocket contacts (≥25% occ.)")
            if fx is not None:
                for rep in cand_rmsf_reps:
                    ax.plot([p[0] for p in rep], [p[1] for p in rep], color=CANDIDATE_COLOR, alpha=0.2, linewidth=0.9)
                ax.plot(fx, fm, color=CANDIDATE_COLOR, linewidth=2.0, label=f"Candidate Cα RMSF (n={len(cand_rmsf_reps)})")
                if len(cand_rmsf_reps) > 1:
                    ax.fill_between(fx, fm - fs, fm + fs, color=CANDIDATE_COLOR, alpha=0.16)
                peak_idx = np.argsort(fm)[-3:]
                for pi in peak_idx:
                    ax.annotate(f"Res {int(round(fx[pi]))}", (fx[pi], fm[pi]), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=8, color="#334155")
            if frx is not None:
                ax.plot(frx, frm, color=REFERENCE_COLOR, linewidth=1.7, linestyle="--", label=f"Reference Cα RMSF (n={len(ref_rmsf_reps)})")
            ax.set_xlabel("Residue number")
            ax.set_ylabel("Cα RMSF (nm)")
            ax.set_title("Per-residue Cα RMSF Flexibility Profile", fontsize=12, fontweight="bold", pad=12)
            ax.grid(linestyle="--", alpha=0.35, color="#CBD5E1")
            ax.legend(frameon=False, loc="best")
            fig.tight_layout()
            out_rmsf = fig_dir / "fig_md_rmsf.png"
            fig.savefig(out_rmsf, bbox_inches="tight")
            plt.close(fig)
            figures.append(str(out_rmsf))

        # 3. Global metrics 3-panel (Rg, SASA, H-bonds)
        gx, gm, gs = aggregate_replicates(cand_rg_reps)
        sx, sm, ss = aggregate_replicates(cand_sasa_reps)
        hx, hm, hs = aggregate_replicates(cand_hb_reps)
        hlx, hlm, _ = aggregate_replicates(cand_hblig_reps)
        if gx is not None or sx is not None or hx is not None:
            fig, axes = plt.subplots(3, 1, figsize=(9.2, 8.6), sharex=False)
            if gx is not None:
                axes[0].plot(gx, gm, color="#009E73", linewidth=1.9)
                if len(cand_rg_reps) > 1:
                    axes[0].fill_between(gx, gm - gs, gm + gs, color="#009E73", alpha=0.15)
            axes[0].set_ylabel("Rg (nm)")
            axes[0].set_title("Global MD Structural Metrics (Radius of Gyration, SASA & H-bonds)", fontsize=12, fontweight="bold", pad=10)
            axes[0].grid(linestyle="--", alpha=0.35, color="#CBD5E1")

            if sx is not None:
                axes[1].plot(sx, sm, color="#0072B2", linewidth=1.9)
                if len(cand_sasa_reps) > 1:
                    axes[1].fill_between(sx, sm - ss, sm + ss, color="#0072B2", alpha=0.15)
            axes[1].set_ylabel("SASA (nm²)")
            axes[1].grid(linestyle="--", alpha=0.35, color="#CBD5E1")

            if hx is not None:
                axes[2].plot(hx, hm, color="#475569", linewidth=1.6, label="Protein–protein H-bonds")
            if hlx is not None:
                axes[2].plot(hlx, hlm, color="#D55E00", linewidth=1.9, label="Protein–ligand H-bonds")
            if hx is not None or hlx is not None:
                axes[2].legend(frameon=False, loc="best")
            axes[2].set_ylabel("H-bonds")
            axes[2].set_xlabel("Simulation time (ns)")
            axes[2].grid(linestyle="--", alpha=0.35, color="#CBD5E1")

            fig.tight_layout()
            out_glob = fig_dir / "fig_md_global_metrics.png"
            fig.savefig(out_glob, bbox_inches="tight")
            plt.close(fig)
            figures.append(str(out_glob))

        # 4. Contact & H-bond occupancy % bar chart
        if occ_rows:
            sorted_occ = sorted(occ_rows, key=lambda r: float(r.get("occupancy_pct") or 0), reverse=True)[:18]
            sorted_occ.reverse()
            labels = [f"{r.get('residue', '?')} ({r.get('interaction_type', '')})" for r in sorted_occ]
            vals = [float(r.get("occupancy_pct") or 0) for r in sorted_occ]
            cols = [OCC_COLORS.get(r.get("interaction_type", ""), "#94A3B8") for r in sorted_occ]
            fig, ax = plt.subplots(figsize=(9.2, max(4.2, 0.36 * len(sorted_occ) + 1.6)))
            ax.barh(np.arange(len(labels)), vals, color=cols, height=0.65)
            ax.axvline(50.0, color="#334155", linestyle="--", linewidth=1.0, label="50% persistence")
            for i, v in enumerate(vals):
                ax.text(v + 1.0, i, f"{v:.1f}%", va="center", fontsize=8, color="#334155")
            ax.set_yticks(np.arange(len(labels)))
            ax.set_yticklabels(labels, fontsize=8.5)
            ax.set_xlim(0, 108)
            ax.set_xlabel("Trajectory occupancy (%)")
            ax.set_title("Persistent MD Protein–Ligand Contact & H-bond Occupancy", fontsize=12, fontweight="bold", pad=12)
            ax.grid(axis="x", linestyle="--", alpha=0.35, color="#CBD5E1")
            ax.legend(frameon=False, loc="lower right")
            fig.tight_layout()
            out_occ = fig_dir / "fig_md_contact_occupancy.png"
            fig.savefig(out_occ, bbox_inches="tight")
            plt.close(fig)
            figures.append(str(out_occ))

        # 5. Per-residue MM/GBSA hotspot chart
        decomp_csv = out_dir / "mmgbsa_decomp.csv"
        if decomp_csv.exists():
            drows = list(csv.DictReader(decomp_csv.open("r", encoding="utf-8")))
            if drows:
                top_d = sorted(drows, key=lambda r: float(r.get("total_kcal_mol") or r.get("total") or 0))[:14]
                labels = [r.get("residue", "?") for r in top_d]
                totals = [float(r.get("total_kcal_mol") or r.get("total") or 0) for r in top_d]
                vdw = [float(r.get("vdw") or 0) for r in top_d]
                elec = [float(r.get("elec") or 0) for r in top_d]
                x = np.arange(len(labels))
                fig, ax = plt.subplots(figsize=(9.8, 5.0))
                ax.bar(x - 0.25, totals, width=0.25, color="#0072B2", label="Total ΔG")
                ax.bar(x, vdw, width=0.25, color="#009E73", label="vdW")
                ax.bar(x + 0.25, elec, width=0.25, color="#E69F00", label="Electrostatic")
                ax.axhline(0, color="#334155", linewidth=0.9)
                ax.set_xticks(x)
                ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=8.5)
                ax.set_ylabel("Energy contribution (kcal/mol)")
                ax.set_title("Per-residue MM/GBSA Binding Hotspots", fontsize=12, fontweight="bold", pad=12)
                ax.grid(axis="y", linestyle="--", alpha=0.35, color="#CBD5E1")
                ax.legend(frameon=False, loc="best")
                fig.tight_layout()
                out_mm = fig_dir / "fig_md_mmgbsa_hotspots.png"
                fig.savefig(out_mm, bbox_inches="tight")
                plt.close(fig)
                figures.append(str(out_mm))

        # 6. 2D Free-Energy Landscape (PCA or RMSD vs Rg)
        fel_csv = out_dir / "fel_2d.csv"
        if fel_csv.exists():
            frows = list(csv.DictReader(fel_csv.open("r", encoding="utf-8")))
            if frows:
                method = frows[0].get("method", "PCA")
                xs = np.array([float(r["pc1"]) for r in frows])
                ys = np.array([float(r["pc2"]) for r in frows])
                zs = np.array([float(r["free_energy_kj"]) for r in frows])
                ux = np.unique(xs)
                uy = np.unique(ys)
                if len(ux) >= 4 and len(uy) >= 4 and len(ux) * len(uy) == len(zs):
                    Z = zs.reshape(len(ux), len(uy)).T
                    fig, ax = plt.subplots(figsize=(7.6, 5.8))
                    cf = ax.contourf(ux, uy, Z, levels=16, cmap="viridis")
                    cbar = fig.colorbar(cf, ax=ax)
                    cbar.set_label("Relative Free Energy ΔG (kJ/mol)")
                    ax.set_xlabel("PC1 (nm)" if method == "PCA" else "Backbone RMSD (nm)")
                    ax.set_ylabel("PC2 (nm)" if method == "PCA" else "Radius of Gyration Rg (nm)")
                    ax.set_title(f"2D Free-Energy Landscape ({method})", fontsize=12, fontweight="bold", pad=12)
                    fig.tight_layout()
                    out_fel = fig_dir / "fig_md_fel_pca.png"
                    fig.savefig(out_fel, bbox_inches="tight")
                    plt.close(fig)
                    figures.append(str(out_fel))
    except ImportError:
        notes.append("Matplotlib not installed; install via environment.yml to render 300 DPI MD figures.")
        print("  [note] Matplotlib not installed; skipping PNG MD figures.")

    # 3D scripts + VMD MD default + RMSF B-factor putty + optional ProLIF
    vmd_installed = bool(shutil.which("vmd"))
    pymol_installed = bool(shutil.which("pymol"))
    chimerax_installed = bool(shutil.which("chimerax") or shutil.which("ChimeraX"))
    scene_scripts: list[str] = []
    rendered_3d: list[str] = []
    prolif_outs: list[str] = []

    if primary_rep_dir is not None:
        rep_pdb = primary_rep_dir / "md_rep_complex.pdb"
        if not rep_pdb.exists():
            rep_pdb = primary_rep_dir / "receptor_clean.pdb"
        if rep_pdb.exists():
            bfac_pdb = primary_rep_dir / "md_rmsf_bfactor.pdb"
            rmsf_pts = parse_xvg(primary_rep_dir / "rmsf.xvg")
            has_bfac = write_rmsf_bfactor_pdb(rep_pdb, rmsf_pts, bfac_pdb)
            contact_res = [r.get("residue", "") for r in occ_rows if float(r.get("occupancy_pct") or 0) >= 25.0]
            sc, rn = write_md_3d_scripts(
                rep_pdb,
                bfac_pdb if has_bfac else None,
                primary_cand_name or "candidate",
                contact_res,
                scenes_dir,
                render_png=pymol_installed,
                rep_dir=primary_rep_dir,
            )
            scene_scripts.extend(sc)
            rendered_3d.extend(rn)
        prolif_outs = try_prolif_visualization(primary_rep_dir, fig_dir)

    manifest = {
        "stage": "md",
        "generatedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "software": {
            "matplotlib": len(figures) > 0,
            "vmd": vmd_installed,
            "vmd_default_md": True,
            "pymol": pymol_installed,
            "chimerax": chimerax_installed,
            "prolif": len(prolif_outs) > 0,
        },
        "figures": figures + [p for p in prolif_outs if p.endswith(".png")],
        "scripts": scene_scripts,
        "rendered3d": rendered_3d,
        "notes": notes,
    }
    (fig_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[Stage 5b] Generated {len(figures)} figure(s), {len(scene_scripts)} 3D script(s), {len(rendered_3d)} ray-traced PNG(s).")


if __name__ == "__main__":
    main()

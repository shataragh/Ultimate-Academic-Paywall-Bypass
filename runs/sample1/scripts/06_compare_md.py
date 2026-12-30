#!/usr/bin/env python3
"""
Stage 6: Cross-engine MD comparison analyzer (GROMACS vs LAMMPS).
- Reads real GROMACS rmsd.xvg / gyrate.xvg / temp.xvg / tot_energy.xvg from results/md/<ligand>/rep_1/.
- Extracts LAMMPS RMSD & Rg from traj.lammpstrj via MDAnalysis when lammps_rmsd.dat / lammps_rg.dat are absent.
- Reads LAMMPS log.lammps thermo table and mirrors it to results/lammps/log.lammps for Colab results archive export.
- Outputs results/md_engine_comparison.csv ready to import into the web visualizer.
"""

from __future__ import annotations

import csv
import math
import shutil
from pathlib import Path

import yaml


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_xvg(path: Path) -> list[tuple[float, float]]:
    if not path.exists():
        return []
    out: list[tuple[float, float]] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith(("#", "@")):
            continue
        cols = s.split()
        if len(cols) >= 2:
            out.append((float(cols[0]), float(cols[1])))
    return out


def extract_lammps_metrics(lmp_rep: Path, save_interval_ps: float) -> tuple[list[tuple[float, float]], list[tuple[float, float]]]:
    rmsd_path = lmp_rep / "lammps_rmsd.dat"
    rg_path = lmp_rep / "lammps_rg.dat"
    if not (rmsd_path.exists() and rg_path.exists()):
        data_file = lmp_rep / "system.data"
        traj_file = lmp_rep / "traj.lammpstrj"
        if data_file.exists() and traj_file.exists():
            try:
                import MDAnalysis as mda
                from MDAnalysis.analysis import rms
                u = mda.Universe(str(data_file), str(traj_file), format="LAMMPSDUMP")
                sel = u.select_atoms("all")
                rmsd_run = rms.RMSD(u, select="all").run()
                dt_ns = save_interval_ps / 1000.0
                rmsd_lines = [
                    f"{i * dt_ns:.4f} {row[2] / 10.0:.4f}"
                    for i, row in enumerate(rmsd_run.results.rmsd)
                ]
                rmsd_path.write_text("\n".join(rmsd_lines) + "\n", encoding="utf-8")
                rg_lines = []
                for i, _ts in enumerate(u.trajectory):
                    rg_nm = float(sel.radius_of_gyration()) / 10.0
                    rg_lines.append(f"{i * dt_ns:.4f} {rg_nm:.4f}")
                rg_path.write_text("\n".join(rg_lines) + "\n", encoding="utf-8")
                print(f"[Stage 6] Extracted {len(rg_lines)} LAMMPS frames via MDAnalysis.")
            except Exception as exc:
                print(f"[Stage 6] MDAnalysis LAMMPS extraction skipped ({exc})")
    return parse_xvg(rmsd_path), parse_xvg(rg_path)


def parse_lammps_log(path: Path, dt_fs: float) -> list[dict]:
    if not path.exists():
        return []
    rows: list[dict] = []
    cols: list[str] | None = None
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if line.startswith("Step ") and ("Temp" in line or "PotEng" in line):
            cols = line.split()
            continue
        if cols and line.startswith("Loop time"):
            cols = None
            continue
        if cols:
            parts = line.split()
            if len(parts) < len(cols):
                continue
            try:
                rec = dict(zip(cols, parts))
                step = float(rec["Step"])
                rows.append({
                    "time_ns": (step * dt_fs) / 1_000_000.0,
                    "temp": float(rec.get("Temp", 0.0)),
                    "toteng_kj": float(rec.get("TotEng", 0.0)) * 4.184,  # kcal/mol -> kJ/mol
                })
            except ValueError:
                continue
    return rows


def pearson(xs: list[float], ys: list[float]) -> float:
    if len(xs) < 2 or len(xs) != len(ys):
        return 0.0
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    dx = math.sqrt(sum((a - mx) ** 2 for a in xs))
    dy = math.sqrt(sum((b - my) ** 2 for b in ys))
    return num / (dx * dy) if dx > 0 and dy > 0 else 0.0


def main() -> None:
    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    dt_fs = float(cfg["gromacs_md"]["timestep_fs"])
    save_ps = float(cfg["gromacs_md"]["save_interval_ps"])
    gmx_root = out_dir / "md"
    lmp_root = out_dir / "md_lammps"

    if not gmx_root.exists():
        print("[Stage 6] No GROMACS results/md directory found yet.")
        return

    first_lig = next(iter(sorted(p for p in gmx_root.iterdir() if p.is_dir())), None)
    if first_lig is None:
        print("[Stage 6] No simulated ligand folders found.")
        return

    gmx_rep = first_lig / "rep_1"
    lmp_rep = lmp_root / first_lig.name / "rep_1"

    gmx_rmsd = parse_xvg(gmx_rep / "rmsd.xvg")
    gmx_rg = parse_xvg(gmx_rep / "gyrate.xvg")
    gmx_temp = parse_xvg(gmx_rep / "temp.xvg")
    gmx_energy = parse_xvg(gmx_rep / "tot_energy.xvg")
    lmp_rmsd, lmp_rg = extract_lammps_metrics(lmp_rep, save_ps) if lmp_rep.exists() else ([], [])
    lmp_log = lmp_rep / "log.lammps"
    lmp_thermo = parse_lammps_log(lmp_log, dt_fs)

    if lmp_log.exists():
        lmp_mirror = Path("lammps")
        lmp_mirror.mkdir(exist_ok=True)
        shutil.copy2(lmp_log, lmp_mirror / "log.lammps")

    n = max(len(gmx_rmsd), len(lmp_thermo), len(gmx_temp))
    if n == 0:
        print("[Stage 6] No comparable RMSD/log files found yet for sample1.")
        return

    rows = []
    for i in range(n):
        t = gmx_rmsd[i][0] if i < len(gmx_rmsd) else (lmp_thermo[i]["time_ns"] if i < len(lmp_thermo) else i * (save_ps / 1000.0))
        rows.append({
            "time_ns": f"{t:.3f}",
            "gmx_rmsd_nm": f"{gmx_rmsd[i][1]:.4f}" if i < len(gmx_rmsd) else "0.0",
            "lammps_rmsd_nm": f"{lmp_rmsd[i][1]:.4f}" if i < len(lmp_rmsd) else "0.0",
            "gmx_rg_nm": f"{gmx_rg[i][1]:.4f}" if i < len(gmx_rg) else "0.0",
            "lammps_rg_nm": f"{lmp_rg[i][1]:.4f}" if i < len(lmp_rg) else "0.0",
            "gmx_temp_k": f"{gmx_temp[i][1]:.2f}" if i < len(gmx_temp) else f"{cfg['gromacs_md']['temperature_k']:.2f}",
            "lammps_temp_k": f"{lmp_thermo[i]['temp']:.2f}" if i < len(lmp_thermo) else "0.0",
            "gmx_energy_kj": f"{gmx_energy[i][1]:.0f}" if i < len(gmx_energy) else "0",
            "lammps_energy_kj": f"{lmp_thermo[i]['toteng_kj']:.0f}" if i < len(lmp_thermo) else "0",
        })

    out_csv = out_dir / "md_engine_comparison.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    if gmx_rmsd and lmp_rmsd:
        m = min(len(gmx_rmsd), len(lmp_rmsd))
        r = pearson([p[1] for p in gmx_rmsd[:m]], [p[1] for p in lmp_rmsd[:m]])
        print(f"[Stage 6] GROMACS vs LAMMPS RMSD Pearson r = {r:.3f}")
    print(f"[Stage 6] Wrote {len(rows)} comparison frames -> {out_csv}")


if __name__ == "__main__":
    main()

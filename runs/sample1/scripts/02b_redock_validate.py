#!/usr/bin/env python3
"""
Stage 2b: Co-crystallized ligand redocking validation.
- Redocks the isolated bound ligand (results/prepared/isolated_<RESNAME>.pdb)
  into the prepared receptor pocket with the exact configured grid box & seed.
- Computes heavy-atom RMSD (Å) between the top docked pose and the crystal pose.
- Reports PASS when RMSD <= 2.0 Å (standard structural biology benchmark).
- Writes results/redocking_validation.csv.
"""

from __future__ import annotations

import csv
import math
import shutil
import subprocess
from pathlib import Path

import yaml


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_heavy_coords(path: Path) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("MODEL ") and coords:
                break
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
                elem = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
                if elem == "H":
                    continue
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return coords


def calc_rmsd(ref: list[tuple[float, float, float]], pred: list[tuple[float, float, float]]) -> float:
    n = min(len(ref), len(pred))
    if n == 0:
        return -1.0
    total = 0.0
    for (x1, y1, z1), (x2, y2, z2) in zip(ref[:n], pred[:n]):
        dx, dy, dz = x1 - x2, y1 - y2, z1 - z2
        total += dx * dx + dy * dy + dz * dz
    return math.sqrt(total / n)


def main() -> None:
    cfg = load_config()
    if not cfg.get("validation", {}).get("run_redock_validation", True):
        print("[Stage 2b] Redocking validation disabled in config/config.yaml.")
        return

    out_dir = Path(cfg["project"]["output_dir"])
    prep_dir = out_dir / "prepared"
    resname = str(cfg["project"].get("isolated_ligand_resname", "")).strip().upper()
    if not resname:
        print("[Stage 2b] No isolated_ligand_resname configured; skip redocking check.")
        return

    iso_pdb = prep_dir / f"isolated_{resname}.pdb"
    if not iso_pdb.exists():
        print(f"[Stage 2b] {iso_pdb} not found yet; isolate a co-crystallized ligand first.")
        return

    if not shutil.which("obabel") or not shutil.which("vina"):
        print("[Stage 2b] OpenBabel and AutoDock Vina are required for redocking validation.")
        return

    val_dir = out_dir / "validation"
    val_dir.mkdir(parents=True, exist_ok=True)
    iso_pdbqt = val_dir / f"{resname}_crystal.pdbqt"
    redock_out = val_dir / f"{resname}_redocked.pdbqt"

    subprocess.run(
        ["obabel", str(iso_pdb), "-O", str(iso_pdbqt), "-p", str(cfg["project"]["physiological_ph"]), "--partialcharge", "gasteiger"],
        check=True,
    )

    center = cfg["docking"]["grid_box"]["center"]
    size = cfg["docking"]["grid_box"]["size"]
    cmd = [
        "vina",
        "--receptor", str(prep_dir / "receptor.pdbqt"),
        "--ligand", str(iso_pdbqt),
        "--center_x", str(center["x"]),
        "--center_y", str(center["y"]),
        "--center_z", str(center["z"]),
        "--size_x", str(size["x"]),
        "--size_y", str(size["y"]),
        "--size_z", str(size["z"]),
        "--exhaustiveness", str(cfg["docking"]["exhaustiveness"]),
        "--num_modes", str(cfg["docking"]["num_modes"]),
        "--seed", str(cfg["project"]["random_seed"]),
        "--out", str(redock_out),
    ]
    subprocess.run(cmd, check=True)

    ref_coords = parse_heavy_coords(iso_pdb)
    pred_coords = parse_heavy_coords(redock_out)
    rmsd = calc_rmsd(ref_coords, pred_coords)
    passed = 0.0 <= rmsd <= 2.0

    csv_path = out_dir / "redocking_validation.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand_resname", "rmsd_A", "threshold_A", "status", "redocked_pose"])
        w.writeheader()
        w.writerow({
            "ligand_resname": resname,
            "rmsd_A": f"{rmsd:.3f}",
            "threshold_A": "2.000",
            "status": "PASS" if passed else "CHECK",
            "redocked_pose": str(redock_out),
        })
    print(f"[Stage 2b] Redocking {resname}: RMSD = {rmsd:.3f} A [{'PASS' if passed else 'CHECK'}]")


if __name__ == "__main__":
    main()

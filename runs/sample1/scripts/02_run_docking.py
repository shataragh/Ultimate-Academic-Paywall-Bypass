#!/usr/bin/env python3
"""
Stage 2: Multi-protocol deterministic molecular docking & consensus ranking.
Enabled protocols: vina, smina, qvina2, gnina
Primary protocol:  vina
- Supports distinct engines:
  1. vina      : Standard deterministic rigid-receptor AutoDock Vina
  2. smina     : Custom scoring function (vinardo) docking via Smina
  3. qvina2    : Accelerated search (supports wide-box blind docking)
  4. gnina     : Deep-learning CNN pose scoring (rescore)
  5. vina-flex : Flexible side-chain induced-fit docking (PHE19,PHE20)
- Exports per-protocol CSVs, consensus table results/docking_protocol_comparison.csv,
  and primary results/docking_summary.csv + results/contacts_detail.csv.
"""

from __future__ import annotations

import csv
import math
import re
import shutil
import statistics
import subprocess
from pathlib import Path

import yaml


AROMATIC_RESNAMES = {"PHE", "TYR", "TRP", "HIS"}
POLAR_ELEMENTS = {"N", "O", "F"}


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def parse_pdb_coords(path: Path, is_receptor: bool) -> list[dict]:
    atoms: list[dict] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            if not is_receptor and line.startswith("MODEL ") and atoms:
                break
            if line.startswith(("ATOM  ", "HETATM")):
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                resname = line[17:20].strip()
                resseq = line[22:26].strip()
                atom_name = line[12:16].strip()
                elem = (line[76:78].strip() or atom_name[0]).upper()
                atoms.append(
                    {
                        "res": f"{resname}{resseq}",
                        "resname": resname,
                        "atom": atom_name,
                        "elem": elem,
                        "x": x,
                        "y": y,
                        "z": z,
                    }
                )
    return atoms


def parse_top_affinity(pdbqt_path: Path, stdout_text: str) -> float:
    if pdbqt_path.exists():
        with pdbqt_path.open("r", encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("REMARK VINA RESULT:") or line.startswith("REMARK minimizedAffinity"):
                    parts = line.split()
                    for tok in parts[2:]:
                        try:
                            return float(tok)
                        except ValueError:
                            continue
    match = re.search(r"^\s*1\s+(-?\d+\.\d+)", stdout_text, flags=re.MULTILINE)
    if match:
        return float(match.group(1))
    raise RuntimeError(f"Could not parse binding affinity for {pdbqt_path}")


def parse_gnina_cnn(pdbqt_path: Path, stdout_text: str) -> tuple[float | None, float | None]:
    cnn_score = None
    cnn_aff = None
    if pdbqt_path.exists():
        text = pdbqt_path.read_text(encoding="utf-8", errors="ignore")
        m_s = re.search(r"REMARK\s+CNNscore\s+(-?\d+\.\d+)", text)
        m_a = re.search(r"REMARK\s+CNNaffinity\s+(-?\d+\.\d+)", text)
        if m_s:
            cnn_score = float(m_s.group(1))
        if m_a:
            cnn_aff = float(m_a.group(1))
    if cnn_score is None:
        m = re.search(r"^\s*1\s+-?\d+\.\d+\s+(\d+\.\d+)\s+(-?\d+\.\d+)", stdout_text, flags=re.MULTILINE)
        if m:
            cnn_score = float(m.group(1))
            cnn_aff = float(m.group(2))
    return cnn_score, cnn_aff


def classify_contacts(
    receptor_atoms: list[dict], ligand_atoms: list[dict], cutoff: float
) -> tuple[list[str], list[dict]]:
    residues: dict[str, set[str]] = {}
    detail: list[dict] = []
    cutoff_sq = cutoff * cutoff
    for lig in ligand_atoms:
        if lig["elem"] == "H":
            continue
        for rec in receptor_atoms:
            if rec["elem"] == "H":
                continue
            dx = lig["x"] - rec["x"]
            dy = lig["y"] - rec["y"]
            dz = lig["z"] - rec["z"]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 > cutoff_sq:
                continue
            dist = math.sqrt(d2)
            if lig["elem"] in POLAR_ELEMENTS and rec["elem"] in POLAR_ELEMENTS and dist <= 3.5:
                kind = "hbond"
            elif rec["resname"] in AROMATIC_RESNAMES and lig["elem"] == "C" and rec["elem"] == "C":
                kind = "pi_pi_or_aromatic"
            else:
                kind = "hydrophobic"
            residues.setdefault(rec["res"], set()).add(kind)
            detail.append({"residue": rec["res"], "type": kind, "distance_A": f"{dist:.2f}"})
    return sorted(residues.keys()), detail


def build_protocol_cmd(
    protocol: str,
    receptor_pdbqt: Path,
    lig_pdbqt: Path,
    pose_out: Path,
    center: dict,
    size: dict,
    exhaust: int,
    num_modes: int,
    energy_range: float,
    seed: int,
    proto_cfg: dict,
    flex_pdbqt: Path,
) -> tuple[list[str] | None, str]:
    sx, sy, sz = float(size["x"]), float(size["y"]), float(size["z"])
    if proto_cfg.get("blind_docking", False) and protocol == "qvina2":
        sx, sy, sz = max(sx, 40.0), max(sy, 40.0), max(sz, 40.0)

    common = [
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--center_x", str(center["x"]),
        "--center_y", str(center["y"]),
        "--center_z", str(center["z"]),
        "--size_x", str(sx),
        "--size_y", str(sy),
        "--size_z", str(sz),
        "--exhaustiveness", str(exhaust),
        "--num_modes", str(num_modes),
        "--energy_range", str(energy_range),
        "--seed", str(seed),
        "--out", str(pose_out),
    ]

    if protocol == "vina":
        return (["vina", *common] if shutil.which("vina") else None), "vina"
    if protocol == "smina":
        scoring = proto_cfg.get("smina_scoring", "vinardo")
        return (["smina", *common, "--scoring", str(scoring)] if shutil.which("smina") else None), "smina"
    if protocol == "qvina2":
        bin_name = "qvina2" if shutil.which("qvina2") else ("qvina-w" if shutil.which("qvina-w") else "")
        return ([bin_name, *common] if bin_name else None), (bin_name or "qvina2")
    if protocol == "gnina":
        cnn_mode = proto_cfg.get("gnina_cnn_mode", "rescore")
        return (["gnina", *common, "--cnn_scoring", str(cnn_mode)] if shutil.which("gnina") else None), "gnina"
    if protocol == "vina-flex":
        if not shutil.which("vina") or not flex_pdbqt.exists():
            return None, "vina (--flex receptor_flex.pdbqt)"
        return ["vina", *common, "--flex", str(flex_pdbqt)], "vina-flex"
    return None, protocol


def main() -> None:
    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    prep_dir = out_dir / "prepared"
    dock_dir = out_dir / "docking"
    dock_dir.mkdir(parents=True, exist_ok=True)

    receptor_pdbqt = prep_dir / "receptor.pdbqt"
    flex_pdbqt = prep_dir / "receptor_flex.pdbqt"
    receptor_atoms = parse_pdb_coords(prep_dir / "receptor_clean.pdb", is_receptor=True)

    center = cfg["docking"]["grid_box"]["center"]
    size = cfg["docking"]["grid_box"]["size"]
    exhaust = int(cfg["docking"]["exhaustiveness"])
    num_modes = int(cfg["docking"]["num_modes"])
    energy_range = float(cfg["docking"]["energy_range_kcal"])
    seed = int(cfg["project"]["random_seed"])
    cutoff = float(cfg["docking"]["contact_cutoff_angstrom"])

    proto_cfg = cfg.get("docking_protocols", {})
    enabled = list(proto_cfg.get("enabled_protocols", ["vina"]))
    primary = str(proto_cfg.get("primary_protocol", enabled[0] if enabled else "vina"))

    prep_rows = {}
    with (out_dir / "prep_report.csv").open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            prep_rows[row["ligand"]] = row

    comparison_map: dict[str, dict] = {}
    for entry in cfg["ligands"]:
        name = entry["name"]
        comparison_map[name] = {
            "ligand": name,
            "is_reference": entry.get("is_reference", False),
            "vina_dg": "",
            "smina_dg": "",
            "qvina2_dg": "",
            "gnina_affinity": "",
            "gnina_cnn_score": "",
            "vina_flex_dg": "",
            "consensus_rank": "",
            "consensus_z": "",
        }

    primary_summary: list[dict] = []
    contact_rows: list[dict] = []

    for proto in enabled:
        proto_dir = dock_dir / proto
        proto_dir.mkdir(parents=True, exist_ok=True)
        proto_rows: list[dict] = []

        for entry in cfg["ligands"]:
            name = entry["name"]
            lig_pdbqt = prep_dir / "ligands" / f"{name}.pdbqt"
            pose_out = proto_dir / f"{name}_out.pdbqt"
            log_out = proto_dir / f"{name}.log"
            cmd, label = build_protocol_cmd(
                proto, receptor_pdbqt, lig_pdbqt, pose_out,
                center, size, exhaust, num_modes, energy_range,
                seed, proto_cfg, flex_pdbqt,
            )
            if cmd is None:
                print(f"[Stage 2:{proto}] Skipped {name} (missing binary/input: {label})")
                continue

            proc = subprocess.run(cmd, check=True, capture_output=True, text=True)
            log_out.write_text(proc.stdout + proc.stderr, encoding="utf-8")
            affinity = parse_top_affinity(pose_out, proc.stdout)
            heavy_atoms = max(1, int(prep_rows[name]["heavy_atoms"]))
            le = -affinity / heavy_atoms
            lig_atoms = parse_pdb_coords(pose_out, is_receptor=False)
            res_list, detail = classify_contacts(receptor_atoms, lig_atoms, cutoff=cutoff)

            row = {
                "ligand": name,
                "is_reference": entry.get("is_reference", False),
                "affinity_kcal_mol": f"{affinity:.2f}",
                "heavy_atoms": heavy_atoms,
                "ligand_efficiency": f"{le:.3f}",
                "contacts": ", ".join(res_list[:10]),
                "pose_pdbqt": str(pose_out),
            }
            proto_rows.append(row)

            if proto == "vina":
                comparison_map[name]["vina_dg"] = f"{affinity:.2f}"
            elif proto == "smina":
                comparison_map[name]["smina_dg"] = f"{affinity:.2f}"
            elif proto == "qvina2":
                comparison_map[name]["qvina2_dg"] = f"{affinity:.2f}"
            elif proto == "gnina":
                cnn_s, cnn_a = parse_gnina_cnn(pose_out, proc.stdout)
                comparison_map[name]["gnina_affinity"] = f"{(cnn_a if cnn_a is not None else affinity):.2f}"
                if cnn_s is not None:
                    comparison_map[name]["gnina_cnn_score"] = f"{cnn_s:.3f}"
            elif proto == "vina-flex":
                comparison_map[name]["vina_flex_dg"] = f"{affinity:.2f}"

            if proto == primary:
                primary_summary.append(row)
                for item in detail:
                    contact_rows.append({"ligand": name, **item})

            print(f"[Stage 2:{proto}] {name}: dG={affinity:.2f} kcal/mol | LE={le:.3f}")

        if proto_rows:
            proto_rows.sort(key=lambda r: float(r["affinity_kcal_mol"]))
            with (proto_dir / "summary.csv").open("w", newline="", encoding="utf-8") as fh:
                w = csv.DictWriter(fh, fieldnames=list(proto_rows[0].keys()))
                w.writeheader()
                w.writerows(proto_rows)

    # Compute sign-aligned consensus z-score across available docking & CNN columns
    # Lower kcal/mol is better (+z), whereas higher gnina_cnn_score is better (-z).
    score_cols = [
        ("vina_dg", 1.0),
        ("smina_dg", 1.0),
        ("qvina2_dg", 1.0),
        ("gnina_affinity", 1.0),
        ("gnina_cnn_score", -1.0),
        ("vina_flex_dg", 1.0),
    ]
    col_stats: dict[str, tuple[float, float, float]] = {}
    for col, sign in score_cols:
        vals = [float(r[col]) for r in comparison_map.values() if r[col] != ""]
        if len(vals) >= 2:
            sd = statistics.pstdev(vals) or 1.0
            col_stats[col] = (statistics.mean(vals), sd, sign)

    comp_rows = list(comparison_map.values())
    for row in comp_rows:
        zs = []
        for col, (mu, sd, sign) in col_stats.items():
            if row[col] != "":
                zs.append(sign * (float(row[col]) - mu) / sd)
        row["consensus_z"] = f"{(sum(zs) / len(zs)):.3f}" if zs else "0.000"
    comp_rows.sort(key=lambda r: float(r["consensus_z"]))
    for rank, row in enumerate(comp_rows, start=1):
        row["consensus_rank"] = rank

    with (out_dir / "docking_protocol_comparison.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=[
                "ligand", "is_reference", "vina_dg", "smina_dg", "qvina2_dg",
                "gnina_affinity", "gnina_cnn_score", "vina_flex_dg", "consensus_rank", "consensus_z",
            ],
        )
        w.writeheader()
        w.writerows(comp_rows)

    if primary_summary:
        primary_summary.sort(key=lambda r: float(r["affinity_kcal_mol"]))
        with (out_dir / "docking_summary.csv").open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(primary_summary[0].keys()))
            w.writeheader()
            w.writerows(primary_summary)

    with (out_dir / "contacts_detail.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["ligand", "residue", "type", "distance_A"])
        w.writeheader()
        w.writerows(contact_rows)

    # Optional PLIP protein-ligand interaction profiling on primary docked complexes
    if cfg.get("accessories", {}).get("plip", False) and shutil.which("plip"):
        plip_dir = dock_dir / "plip"
        plip_dir.mkdir(exist_ok=True)
        for row in primary_summary:
            name = row["ligand"]
            pose_pdbqt = Path(row["pose_pdbqt"])
            if shutil.which("obabel") and pose_pdbqt.exists():
                complex_pdb = plip_dir / f"{name}_complex.pdb"
                lig_pdb = plip_dir / f"{name}_top.pdb"
                try:
                    subprocess.run(["obabel", str(pose_pdbqt), "-O", str(lig_pdb), "-f", "1", "-l", "1"], check=True)
                    rec_text = (prep_dir / "receptor_clean.pdb").read_text(encoding="utf-8")
                    lig_text = lig_pdb.read_text(encoding="utf-8")
                    complex_pdb.write_text(rec_text + "\n" + lig_text, encoding="utf-8")
                    subprocess.run(["plip", "-f", str(complex_pdb), "-o", str(plip_dir / name), "-tx"], check=True)
                except Exception as exc:
                    print(f"[Accessory] PLIP skipped for {name} ({exc})")


if __name__ == "__main__":
    main()

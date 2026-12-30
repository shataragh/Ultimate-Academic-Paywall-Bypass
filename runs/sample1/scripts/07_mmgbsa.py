#!/usr/bin/env python3
"""
Stage 7: Post-MD MM/GBSA binding free energy estimation via gmx_MMPBSA.
- Matches AmberTools leaprc forcefields to configured protein FF (amber99sb-ildn) & water (tip3p).
- Auto-detects Protein & Ligand group indices from index.ndx (instead of hardcoded -cg 1 13).
- Parses vdW, elec, polar (EGB), nonpolar (ESURF), DELTA TOTAL & SD into results/mmpbsa_summary.csv.
"""

from __future__ import annotations

import csv
import re
import shutil
import subprocess
from pathlib import Path

import yaml


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def write_mmpbsa_in(
    path: Path,
    ion_conc_m: float,
    temp_k: float,
    protein_leaprc: str,
    ligand_leaprc: str,
    water_leaprc: str,
    enable_decomp: bool,
) -> None:
    ff_list = f"{protein_leaprc},{water_leaprc},{ligand_leaprc}"
    decomp_block = (
        """&decomp
idecomp=1,
dec_verbose=1,
/
"""
        if enable_decomp
        else ""
    )
    content = f"""&general
sys_name="StructuralScreening_MMGBSA",
startframe=1,
endframe=999999,
interval=5,
forcefields="{ff_list}",
temperature={temp_k:.2f},
/
&gb
igb=5,
saltcon={ion_conc_m:.3f},
/
{decomp_block}"""
    path.write_text(content, encoding="utf-8")


def detect_groups(idx_path: Path) -> tuple[str, str]:
    """Return (receptor_grp_id, ligand_grp_id) by scanning GROMACS index.ndx headers."""
    if not idx_path.exists():
        return "1", "13"
    groups: list[str] = []
    for line in idx_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        m = re.match(r"^\s*\[\s*([^\]]+?)\s*\]", line)
        if m:
            groups.append(m.group(1).strip())
    rec_idx = next((str(i) for i, g in enumerate(groups) if g.lower() == "protein"), "1")
    lig_idx = next((str(i) for i, g in enumerate(groups) if g.lower() in {"lig", "unk", "mol", "ligand"}), "13")
    return rec_idx, lig_idx


def parse_mmpbsa_components(dat_path: Path) -> dict[str, float]:
    out = {"vdw": 0.0, "elec": 0.0, "polar": 0.0, "nonpolar": 0.0, "delta_g_total": 0.0, "sd": 0.0}
    if not dat_path.exists():
        return out
    text = dat_path.read_text(encoding="utf-8", errors="ignore")
    # Focus on Differences (Complex - Receptor - Ligand) section when present
    parts = re.split(r"Differences\s*\(Complex", text, maxsplit=1)
    block = parts[1] if len(parts) > 1 else text
    patterns = {
        "vdw": r"VDWAALS\s+(-?\d+\.\d+)",
        "elec": r"EEL\s+(-?\d+\.\d+)",
        "polar": r"EGB\s+(-?\d+\.\d+)",
        "nonpolar": r"ESURF\s+(-?\d+\.\d+)",
    }
    for key, pat in patterns.items():
        m = re.search(pat, block)
        if m:
            out[key] = float(m.group(1))
    m_tot = re.search(r"DELTA TOTAL\s+(-?\d+\.\d+)(?:\s+(-?\d+\.\d+))?", block)
    if m_tot:
        out["delta_g_total"] = float(m_tot.group(1))
        if m_tot.group(2):
            out["sd"] = float(m_tot.group(2))
    return out


def parse_decomp_hotspots(decomp_path: Path, ligand_name: str, top_n: int = 15) -> list[dict]:
    """Parse gmx_MMPBSA FINAL_DECOMP_MMPBSA.dat into per-residue hotspot rows."""
    if not decomp_path.exists():
        return []
    text = decomp_path.read_text(encoding="utf-8", errors="ignore")
    # Prefer the DELTAS / Total Energy Decomposition section
    delta_parts = re.split(r"DELTAS:|Differences\s*\(Complex", text, maxsplit=1)
    section = delta_parts[1] if len(delta_parts) > 1 else text
    rows: list[dict] = []
    for raw in section.splitlines():
        line = raw.strip()
        if not line or line.startswith(("#", "Residue", "DELTAS", "Total Energy", "Sidechain", "Backbone", "H-")):
            continue
        if "," in line:
            cols = [c.strip() for c in line.split(",")]
            if len(cols) >= 18 and re.match(r"^[A-Z]:[A-Z0-9]+:\d+", cols[0]):
                try:
                    # Standard gmx_MMPBSA CSV layout: res, loc, int(3), vdw(3), elec(3), polar(3), nonpolar(3), total(3)
                    vdw = float(cols[5])
                    elec = float(cols[8])
                    polar = float(cols[11])
                    nonpolar = float(cols[14])
                    total = float(cols[17])
                except ValueError:
                    continue
                res_parts = cols[0].split(":")
                res_label = f"{res_parts[1]}{res_parts[2]}" if len(res_parts) >= 3 else cols[0]
                if abs(total) >= 0.05:
                    rows.append({
                        "ligand": ligand_name,
                        "residue": res_label,
                        "vdw": f"{vdw:.2f}",
                        "elec": f"{elec:.2f}",
                        "polar": f"{polar:.2f}",
                        "nonpolar": f"{nonpolar:.2f}",
                        "total_kcal_mol": f"{total:.2f}",
                        "_sort": total,
                    })
    rows.sort(key=lambda r: r["_sort"])
    top_rows = rows[:top_n]
    for r in top_rows:
        r.pop("_sort", None)
    return top_rows


def main() -> None:
    cfg = load_config()
    eng = cfg.get("md_engines", {})
    if not eng.get("run_mmgbsa", True):
        print("[Stage 7] MM/GBSA disabled in config/config.yaml.")
        return
    if not True:
        print("[Stage 7] Note: gmx_MMPBSA natively targets AMBER force fields. Convert topology or use amber99sb-ildn/amber14sb/amber19sb for accurate ΔG.")
        return
    if not shutil.which("gmx_MMPBSA"):
        print("[Stage 7] gmx_MMPBSA not installed on PATH. Install via conda to run Stage 7.")
        return

    out_dir = Path(cfg["project"]["output_dir"])
    md_root = out_dir / "md"
    if not md_root.exists():
        print("[Stage 7] No results/md directory found yet.")
        return

    protein_leaprc = str(eng.get("mmpbsa_protein_leaprc", "oldff/leaprc.ff99SB"))
    water_leaprc = str(eng.get("mmpbsa_water_leaprc", "leaprc.water.tip3p"))
    ligand_leaprc = str(eng.get("mmpbsa_ligand_leaprc", "leaprc.gaff2"))
    enable_decomp = bool(eng.get("enable_mmgbsa_decomp", True))

    rows: list[dict] = []
    decomp_rows: list[dict] = []
    for rep_dir in sorted(md_root.glob("*/rep_*")):
        tpr = rep_dir / "md.tpr"
        xtc = rep_dir / "md_noPBC.xtc"
        top = rep_dir / "topol.top"
        idx = rep_dir / "index.ndx"
        if not (tpr.exists() and xtc.exists() and top.exists()):
            continue
        mmpbsa_in = rep_dir / "mmpbsa.in"
        write_mmpbsa_in(
            mmpbsa_in,
            float(cfg["gromacs_md"]["ion_concentration_m"]),
            float(cfg["gromacs_md"]["temperature_k"]),
            protein_leaprc,
            ligand_leaprc,
            water_leaprc,
            enable_decomp,
        )
        rec_g, lig_g = detect_groups(idx)
        cmd = [
            "gmx_MMPBSA", "-O",
            "-i", str(mmpbsa_in),
            "-cs", str(tpr),
            "-ct", str(xtc),
            "-cp", str(top),
            "-cg", rec_g, lig_g,
        ]
        if enable_decomp:
            cmd.extend(["-do", "FINAL_DECOMP_MMPBSA.dat"])
        if idx.exists():
            cmd.extend(["-ci", str(idx)])
        try:
            subprocess.run(cmd, check=True, cwd=rep_dir)
            comp = parse_mmpbsa_components(rep_dir / "FINAL_RESULTS_MMPBSA.dat")
            rows.append({
                "ligand": rep_dir.parent.name,
                "gb_model": "igb5",
                "vdw": f"{comp['vdw']:.2f}",
                "elec": f"{comp['elec']:.2f}",
                "polar": f"{comp['polar']:.2f}",
                "nonpolar": f"{comp['nonpolar']:.2f}",
                "delta_g_total": f"{comp['delta_g_total']:.2f}",
                "sd": f"{comp['sd']:.2f}",
            })
            if enable_decomp:
                decomp_rows.extend(parse_decomp_hotspots(rep_dir / "FINAL_DECOMP_MMPBSA.dat", rep_dir.parent.name))
        except Exception as exc:
            print(f"[Stage 7] gmx_MMPBSA skipped for {rep_dir} ({exc})")

    if rows:
        csv_path = out_dir / "mmpbsa_summary.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["ligand", "gb_model", "vdw", "elec", "polar", "nonpolar", "delta_g_total", "sd"])
            w.writeheader()
            w.writerows(rows)
        print(f"[Stage 7] Wrote {len(rows)} MM/GBSA summaries -> {csv_path}")

    if decomp_rows:
        decomp_csv = out_dir / "mmgbsa_decomp.csv"
        with decomp_csv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=["ligand", "residue", "vdw", "elec", "polar", "nonpolar", "total_kcal_mol"])
            w.writeheader()
            w.writerows(decomp_rows)
        print(f"[Stage 7] Wrote {len(decomp_rows)} MM/GBSA hotspot residues -> {decomp_csv}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stage 1: Receptor and ligand preparation for AutoDock Vina.
- Strips water molecules (HOH/WAT/SOL) and extraneous HETATM records from receptor PDB.
- Assigns physiological protonation states at pH 7.4 using OpenBabel.
- Converts SMILES / SDF ligands into 3D energy-minimized PDBQT files via RDKit + OpenBabel.
- Validates that each ligand bounding box fits inside the docking grid box.
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path

import yaml
from rdkit import Chem
from rdkit.Chem import AllChem


WATER_RESNAMES = {"HOH", "WAT", "SOL", "DOD", "TIP"}


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def clean_receptor_pdb(
    src_pdb: Path,
    dst_pdb: Path,
    chains_csv: str = "",
    first_model_only: bool = True,
    keep_cofactors_csv: str = "",
    isolated_ligand_out: Path | None = None,
    isolated_resname: str = "",
) -> int:
    """Keep selected chains/model, deduplicate altLoc, strip waters, and optionally isolate a bound ligand."""
    selected_chains = {c.strip().upper() for c in chains_csv.split(",") if c.strip()}
    keep_cofactors = {c.strip().upper() for c in keep_cofactors_csv.split(",") if c.strip()}
    target_lig = isolated_resname.strip().upper()
    kept = 0
    in_model = 1
    saw_model = False
    lig_lines: list[str] = []
    with src_pdb.open("r", encoding="utf-8") as fin, dst_pdb.open("w", encoding="utf-8") as fout:
        for line in fin:
            if line.startswith("MODEL "):
                saw_model = True
                try:
                    in_model = int(line[10:].strip())
                except ValueError:
                    in_model += 1
                continue
            if first_model_only and saw_model and in_model != 1:
                continue
            if line.startswith("ATOM  "):
                chain = (line[21:22].strip() or "_").upper()
                if selected_chains and chain not in selected_chains:
                    continue
                alt = line[16:17]
                if alt not in (" ", "A"):
                    continue
                if alt == "A":
                    line = line[:16] + " " + line[17:]
                fout.write(line)
                kept += 1
            elif line.startswith("HETATM"):
                resname = line[17:20].strip().upper()
                chain = (line[21:22].strip() or "_").upper()
                resseq = line[22:26].strip()
                het_key = f"{resname}:{chain}:{resseq}"
                if target_lig and resname == target_lig and (not selected_chains or chain in selected_chains):
                    lig_lines.append(line)
                    continue
                if resname in WATER_RESNAMES:
                    continue
                if het_key in keep_cofactors or resname in keep_cofactors:
                    fout.write(line)
                    kept += 1
            elif line.startswith(("TER", "END")):
                fout.write(line)
    if isolated_ligand_out and lig_lines:
        isolated_ligand_out.write_text("".join(lig_lines) + "END\n", encoding="utf-8")
        print(f"[Stage 1] Isolated co-crystallized ligand {target_lig} ({len(lig_lines)} atoms) -> {isolated_ligand_out}")
    return kept


def convert_to_pdbqt(input_path: Path, output_path: Path, ph: float, is_receptor: bool) -> None:
    if shutil.which("obabel") is None:
        raise RuntimeError("OpenBabel ('obabel') is required on PATH for PDBQT conversion.")
    cmd = ["obabel", str(input_path), "-O", str(output_path), "-p", str(ph)]
    if is_receptor:
        cmd.extend(["-xr", "--partialcharge", "gasteiger"])
    else:
        cmd.extend(["--partialcharge", "gasteiger"])
    subprocess.run(cmd, check=True)


def build_3d_ligand(entry: dict, seed: int) -> Chem.Mol:
    source_type = entry["source_type"]
    value = entry["value"]
    if source_type == "smiles":
        mol = Chem.MolFromSmiles(value)
        if mol is None:
            raise ValueError(f"Invalid SMILES for ligand {entry['name']}: {value}")
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = seed
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError(f"3D embedding failed for ligand {entry['name']}")
    elif source_type == "sdf":
        supplier = Chem.SDMolSupplier(value, removeHs=False)
        mol = next((m for m in supplier if m is not None), None)
        if mol is None:
            raise ValueError(f"No valid molecule found in SDF: {value}")
        mol = Chem.AddHs(mol, addCoords=True)
    else:
        raise ValueError(f"Unsupported source_type: {source_type}")

    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
    else:
        AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    return mol


def ligand_dimensions(mol: Chem.Mol) -> tuple[float, float, float]:
    conf = mol.GetConformer()
    coords = [conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms())]
    xs = [p.x for p in coords]
    ys = [p.y for p in coords]
    zs = [p.z for p in coords]
    return (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))


def main() -> None:
    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    prep_dir = out_dir / "prepared"
    lig_dir = prep_dir / "ligands"
    lig_dir.mkdir(parents=True, exist_ok=True)

    ph = float(cfg["project"]["physiological_ph"])
    seed = int(cfg["project"]["random_seed"])
    grid = cfg["docking"]["grid_box"]["size"]
    padding = float(cfg["docking"].get("box_padding_angstrom", 2.0))

    receptor_src = Path(cfg["project"]["receptor_pdb"])
    receptor_clean = prep_dir / "receptor_clean.pdb"
    receptor_pdbqt = prep_dir / "receptor.pdbqt"
    iso_lig_res = str(cfg["project"].get("isolated_ligand_resname", ""))
    iso_lig_out = (prep_dir / f"isolated_{iso_lig_res}.pdb") if iso_lig_res else None
    kept_atoms = clean_receptor_pdb(
        receptor_src,
        receptor_clean,
        chains_csv=str(cfg["project"].get("receptor_chains", "")),
        first_model_only=bool(cfg["project"].get("receptor_first_model_only", True)),
        keep_cofactors_csv=str(cfg["project"].get("receptor_keep_cofactors", "")),
        isolated_ligand_out=iso_lig_out,
        isolated_resname=iso_lig_res,
    )

    acc = cfg.get("accessories", {})
    # Optional PDBFixer receptor repair (missing heavy atoms, loops & pH protonation)
    if acc.get("pdbfixer", False):
        try:
            from pdbfixer import PDBFixer
            from openmm.app import PDBFile
            fixer = PDBFixer(filename=str(receptor_clean))
            fixer.findMissingResidues()
            fixer.findNonstandardResidues()
            fixer.replaceNonstandardResidues()
            fixer.findMissingAtoms()
            fixer.addMissingAtoms()
            fixer.addMissingHydrogens(ph)
            repaired_pdb = prep_dir / "receptor_fixed.pdb"
            with repaired_pdb.open("w", encoding="utf-8") as fout:
                PDBFile.writeFile(fixer.topology, fixer.positions, fout)
            receptor_clean = repaired_pdb
            print(f"[Accessory] PDBFixer repaired receptor -> {repaired_pdb}")
        except Exception as exc:
            print(f"[Accessory] PDBFixer skipped ({exc})")

    # Optional PROPKA structure-based pKa report
    if acc.get("propka", False) and shutil.which("propka3"):
        try:
            subprocess.run(["propka3", str(receptor_clean)], check=True, cwd=prep_dir)
            print("[Accessory] PROPKA 3 pKa report written in results/prepared/")
        except Exception as exc:
            print(f"[Accessory] PROPKA 3 skipped ({exc})")

    # Optional FPocket binding cavity & druggability detection
    if acc.get("fpocket", False) and shutil.which("fpocket"):
        try:
            subprocess.run(["fpocket", "-f", str(receptor_clean)], check=True)
            print("[Accessory] FPocket cavity report generated next to receptor_clean.pdb")
        except Exception as exc:
            print(f"[Accessory] FPocket skipped ({exc})")

    convert_to_pdbqt(receptor_clean, receptor_pdbqt, ph=ph, is_receptor=True)
    print(f"[Stage 1] Prepared receptor ({kept_atoms} ATOM lines) -> {receptor_pdbqt}")

    # Auto-detect binding pocket grid box from isolated co-crystal ligand or FPocket pocket1
    auto_box_source = None
    auto_box_path = None
    fpocket_p1 = receptor_clean.parent / f"{receptor_clean.stem}_out" / "pockets" / "pocket1_atm.pdb"
    if iso_lig_out and iso_lig_out.is_file() and iso_lig_out.stat().st_size > 0:
        auto_box_source = "co-crystal"
        auto_box_path = iso_lig_out
    elif fpocket_p1.is_file() and fpocket_p1.stat().st_size > 0:
        auto_box_source = "fpocket-pocket1"
        auto_box_path = fpocket_p1

    if auto_box_path is not None:
        coords_xyz = []
        for line in auto_box_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 54:
                try:
                    coords_xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                except ValueError:
                    continue
        if coords_xyz:
            xs = [c[0] for c in coords_xyz]
            ys = [c[1] for c in coords_xyz]
            zs = [c[2] for c in coords_xyz]
            pad_ang = max(6.0, padding + 6.0)
            auto_box = {
                "source": auto_box_source,
                "file": str(auto_box_path),
                "center_x": round(sum(xs) / len(xs), 2),
                "center_y": round(sum(ys) / len(ys), 2),
                "center_z": round(sum(zs) / len(zs), 2),
                "size_x": round(max(16.0, min(40.0, (max(xs) - min(xs)) + pad_ang)), 1),
                "size_y": round(max(16.0, min(40.0, (max(ys) - min(ys)) + pad_ang)), 1),
                "size_z": round(max(16.0, min(40.0, (max(zs) - min(zs)) + pad_ang)), 1),
            }
            (prep_dir / "auto_grid_box.json").write_text(json.dumps(auto_box, indent=2), encoding="utf-8")
            print(f"[Stage 1] Auto grid box ({auto_box_source}) -> {prep_dir / 'auto_grid_box.json'}")

    # Automatic rigid/flexible side-chain split for vina-flex induced-fit docking
    flex_spec = str(cfg.get("docking_protocols", {}).get("flex_residues", "")).strip()
    enabled_protos = cfg.get("docking_protocols", {}).get("enabled_protocols", [])
    if flex_spec and "vina-flex" in enabled_protos:
        flex_tokens = {t.strip().upper() for t in flex_spec.split(",") if t.strip()}
        rigid_pdb = prep_dir / "receptor_rigid.pdb"
        flex_pdb = prep_dir / "receptor_flex.pdb"
        rigid_lines: list[str] = []
        flex_lines: list[str] = []
        for line in receptor_clean.read_text(encoding="utf-8").splitlines(True):
            if line.startswith("ATOM  "):
                rname = line[17:20].strip().upper()
                rseq = line[22:26].strip()
                tag = f"{rname}{rseq}"
                aname = line[12:16].strip().upper()
                # Keep backbone (N, CA, C, O, OXT) rigid; move side-chain atoms of chosen residues to flex
                if tag in flex_tokens and aname not in {"N", "CA", "C", "O", "OXT"}:
                    flex_lines.append(line)
                else:
                    rigid_lines.append(line)
            else:
                rigid_lines.append(line)
        if flex_lines:
            rigid_pdb.write_text("".join(rigid_lines), encoding="utf-8")
            flex_pdb.write_text("".join(flex_lines) + "END\n", encoding="utf-8")
            convert_to_pdbqt(rigid_pdb, prep_dir / "receptor_rigid.pdbqt", ph=ph, is_receptor=True)
            subprocess.run(
                ["obabel", str(flex_pdb), "-O", str(prep_dir / "receptor_flex.pdbqt"), "-p", str(ph), "--partialcharge", "gasteiger"],
                check=True,
            )
            print(f"[Stage 1] Split {len(flex_lines)} flexible side-chain atoms ({flex_spec}) -> receptor_flex.pdbqt")
        else:
            print(f"[Stage 1] Note: configured flex_residues ({flex_spec}) matched 0 atoms in receptor.")

    # Optional Dimorphite-DL physiological pH ionization/tautomer standardization helper
    std_ph = bool(cfg.get("validation", {}).get("standardize_ph_states", True))
    dimorphite_fn = None
    if std_ph:
        try:
            from dimorphite_dl import protonate_smiles
            dimorphite_fn = protonate_smiles
            print(f"[Stage 1] Dimorphite-DL enabled for pH {ph:.1f} ligand microspecies.")
        except Exception:
            print("[Stage 1] Dimorphite-DL not installed; using RDKit/OpenBabel pH protonation.")

    report_path = out_dir / "prep_report.csv"
    with report_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "ligand",
                "is_reference",
                "heavy_atoms",
                "dim_x_A",
                "dim_y_A",
                "dim_z_A",
                "fits_grid_box",
                "pdbqt_path",
            ],
        )
        writer.writeheader()
        for idx, entry in enumerate(cfg["ligands"]):
            name = entry["name"]
            work_entry = dict(entry)
            if dimorphite_fn and work_entry.get("source_type") == "smiles":
                try:
                    states = dimorphite_fn(work_entry["value"], ph_min=ph - 0.5, ph_max=ph + 0.5, max_variants=1)
                    if states:
                        work_entry["value"] = states[0]
                except Exception:
                    pass
            mol = build_3d_ligand(work_entry, seed=seed + idx)
            dx, dy, dz = ligand_dimensions(mol)
            fits = (
                dx + padding <= float(grid["x"])
                and dy + padding <= float(grid["y"])
                and dz + padding <= float(grid["z"])
            )
            sdf_out = lig_dir / f"{name}.sdf"
            pdbqt_out = lig_dir / f"{name}.pdbqt"
            with Chem.SDWriter(str(sdf_out)) as w:
                w.write(mol)

            # Prefer Meeko for modern AutoDock Vina PDBQT ligand prep when enabled
            used_meeko = False
            if acc.get("meeko", False) and shutil.which("mk_prepare_ligand.py"):
                try:
                    subprocess.run(
                        ["mk_prepare_ligand.py", "-i", str(sdf_out), "-o", str(pdbqt_out)],
                        check=True,
                    )
                    used_meeko = True
                except Exception as exc:
                    print(f"  [note] Meeko fallback to OpenBabel for {name} ({exc})")
            if not used_meeko:
                convert_to_pdbqt(sdf_out, pdbqt_out, ph=ph, is_receptor=False)

            status = "PASS" if fits else "WARN_EXCEEDS_BOX"
            prep_tool = "meeko" if used_meeko else "obabel"
            print(f"  - {name}: {dx:.1f}x{dy:.1f}x{dz:.1f} A [{status}] via {prep_tool}")
            writer.writerow(
                {
                    "ligand": name,
                    "is_reference": entry.get("is_reference", False),
                    "heavy_atoms": Chem.RemoveHs(mol).GetNumAtoms(),
                    "dim_x_A": f"{dx:.2f}",
                    "dim_y_A": f"{dy:.2f}",
                    "dim_z_A": f"{dz:.2f}",
                    "fits_grid_box": fits,
                    "pdbqt_path": str(pdbqt_out),
                }
            )


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Stage 3: RDKit ADMET, Lipinski, Veber, CNS/BBB heuristic, and PAINS filtering.
- Combines physicochemical filtering with docking affinities from results/docking_summary.csv.
- Always retains the reference control ligand in results/md_shortlist.csv.
- Selects the top 5 clean candidates for Stage 4 GROMACS MD simulation.
"""

from __future__ import annotations

import csv
from pathlib import Path

import yaml
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, Crippen, Descriptors, FilterCatalog, Lipinski, rdMolDescriptors


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def load_mol(entry: dict) -> Chem.Mol:
    if entry["source_type"] == "smiles":
        mol = Chem.MolFromSmiles(entry["value"])
    else:
        supplier = Chem.SDMolSupplier(entry["value"], removeHs=True)
        mol = next((m for m in supplier if m is not None), None)
    if mol is None:
        raise ValueError(f"Could not parse ligand {entry['name']}")
    return mol


def build_pains_catalog() -> FilterCatalog.FilterCatalog:
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    return FilterCatalog.FilterCatalog(params)


def main() -> None:
    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    rules = cfg["admet_filter"]
    bbb = rules["bbb_cns"]
    pains_cat = build_pains_catalog()

    dock_map: dict[str, dict] = {}
    with (out_dir / "docking_summary.csv").open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            dock_map[row["ligand"]] = row

    # Build Morgan ECFP4 (r=2, 2048-bit) fingerprint for the first reference control ligand
    ref_fp = None
    ref_name = ""
    for entry in cfg["ligands"]:
        if entry.get("is_reference", False):
            try:
                ref_mol = load_mol(entry)
                ref_fp = AllChem.GetMorganFingerprintAsBitVect(ref_mol, 2, nBits=2048)
                ref_name = entry["name"]
                break
            except Exception:
                ref_fp = None

    rows: list[dict] = []
    for entry in cfg["ligands"]:
        name = entry["name"]
        mol = load_mol(entry)
        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        rot = Lipinski.NumRotatableBonds(mol)
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        tanimoto_ref = (
            f"{DataStructs.TanimotoSimilarity(fp, ref_fp):.3f}"
            if ref_fp is not None
            else ""
        )

        lip_violations = sum(
            [
                mw > float(rules["mw_max"]),
                clogp > float(rules["logp_max"]) or clogp < float(rules["logp_min"]),
                hbd > int(rules["hbd_max"]),
                hba > int(rules["hba_max"]),
            ]
        )
        lipinski_pass = lip_violations <= int(rules["max_lipinski_violations"])
        veber_pass = rot <= int(rules["rotatable_bonds_max"]) and tpsa <= float(rules["tpsa_max"])
        bbb_pass = (
            mw <= float(bbb["mw_max"])
            and tpsa <= float(bbb["tpsa_max"])
            and hbd <= int(bbb["hbd_max"])
            and 0.5 <= clogp <= 5.0
        )
        pains_matches = pains_cat.GetMatches(mol)
        pains_count = len(pains_matches)
        clean = (
            lipinski_pass
            and veber_pass
            and (pains_count == 0 if rules.get("filter_pains", True) else True)
        )

        dock = dock_map.get(name, {})
        affinity = float(dock.get("affinity_kcal_mol", 0.0))
        le = float(dock.get("ligand_efficiency", 0.0))
        heavy = int(dock.get("heavy_atoms", mol.GetNumHeavyAtoms()))

        rows.append(
            {
                "ligand": name,
                "is_reference": entry.get("is_reference", False),
                "affinity_kcal_mol": f"{affinity:.2f}",
                "heavy_atoms": heavy,
                "ligand_efficiency": f"{le:.3f}",
                "contacts": dock.get("contacts", ""),
                "mw": f"{mw:.2f}",
                "cLogP": f"{clogp:.2f}",
                "tpsa": f"{tpsa:.2f}",
                "hbd": hbd,
                "hba": hba,
                "rot_bonds": rot,
                "lipinski_pass": lipinski_pass,
                "veber_pass": veber_pass,
                "bbb_pass": bbb_pass,
                "pains_alerts": pains_count,
                "ref_tanimoto_ecfp4": tanimoto_ref,
                "shortlisted": False,
                "_clean": clean,
                "_sort_aff": affinity,
            }
        )

    if ref_name:
        print(f"[Stage 3] Computed Morgan ECFP4 Tanimoto similarity vs. reference: {ref_name}")

    rows.sort(key=lambda r: (not r["is_reference"], not r["_clean"], r["_sort_aff"]))
    top_n = int(rules["top_n_candidates"])
    selected = 0
    for row in rows:
        if row["is_reference"]:
            row["shortlisted"] = True
        elif row["_clean"] and selected < top_n:
            row["shortlisted"] = True
            selected += 1

    fieldnames = [
        "ligand",
        "is_reference",
        "affinity_kcal_mol",
        "heavy_atoms",
        "ligand_efficiency",
        "contacts",
        "mw",
        "cLogP",
        "tpsa",
        "hbd",
        "hba",
        "rot_bonds",
        "lipinski_pass",
        "veber_pass",
        "bbb_pass",
        "pains_alerts",
        "ref_tanimoto_ecfp4",
        "shortlisted",
    ]
    clean_rows = [{k: v for k, v in r.items() if not k.startswith("_")} for r in rows]

    with (out_dir / "admet_filtered.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(clean_rows)

    shortlist = [r for r in clean_rows if r["shortlisted"]]
    with (out_dir / "md_shortlist.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(shortlist)

    print(f"[Stage 3] Filtered {len(clean_rows)} ligands -> shortlisted {len(shortlist)} for MD.")


if __name__ == "__main__":
    main()

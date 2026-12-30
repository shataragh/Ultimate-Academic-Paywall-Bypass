#!/usr/bin/env python3
"""
Preflight verifier for core, MD force fields, solvent boxes, and accessory software.
Checks Python modules, CLI binaries, and installed GROMACS force-field directories for sample1.
"""

from __future__ import annotations

import importlib
import os
import shutil
import sys
from pathlib import Path


CLI_TOOLS = [
    ("obabel", True, "OpenBabel format conversion & pH protonation"),
    ("vina", True, "AutoDock Vina / Vina-Flex docking engine"),
    ("smina", True, "Smina custom-scoring docking (Vinardo/AD4)"),
    ("qvina2", True, "QuickVina 2 fast/wide-box docking engine"),
    ("gnina", True, "GNINA deep-learning CNN docking & rescoring"),
    ("gmx", True, "GROMACS molecular dynamics & trajectory analysis"),
    ("lmp", True, "LAMMPS molecular dynamics engine (or lmp_mpi / lmp_serial)"),
    ("acpype", True, "GAFF2/AM1-BCC holo ligand topology builder"),
    ("antechamber", True, "AmberTools small-molecule parameterization"),
    ("tleap", True, "AmberTools topology engine (for gmx_MMPBSA)"),
    ("fpocket", True, "FPocket binding-site cavity detector"),
    ("plip", True, "PLIP protein-ligand interaction profiler"),
    ("propka3", True, "PROPKA 3 ionizable residue pKa estimator"),
    ("mk_prepare_ligand.py", True, "Meeko AutoDock Vina PDBQT ligand prep"),
    ("gmx_MMPBSA", True, "Post-MD MM/GBSA binding free energy tool"),
    ("vmd", False, "Recommended default VMD GPU-accelerated MD trajectory & Tcl visualization"),
    ("pymol", False, "Optional PyMOL headless ray-traced 3D publication rendering"),
    ("chimerax", False, "Optional UCSF ChimeraX interactive 3D scenes"),
]

PY_MODULES = [
    ("yaml", True, "PyYAML configuration parser"),
    ("rdkit", True, "RDKit cheminformatics, 3D embedding, net charge & PAINS filter"),
    ("matplotlib", False, "Publication-grade 300 DPI RMSD/RMSF/interaction figures"),
    ("seaborn", False, "Statistical plotting aesthetics for visualization scripts"),
    ("prolif", False, "Optional ProLIF MD protein-ligand interaction barcode & HTML"),
    ("pdbfixer", True, "PDBFixer missing atom/loop repair"),
    ("openmm", True, "OpenMM structural engine"),
    ("meeko", True, "Meeko Python ligand preparation"),
    ("MDAnalysis", True, "MDAnalysis trajectory verification & LAMMPS RMSD/Rg extraction"),
    ("parmed", True, "ParmEd GROMACS/AMBER -> LAMMPS topology bridge"),
    ("dimorphite_dl", True, "Dimorphite-DL pH tautomer/ionization enumeration"),
]


def discover_gmx_top_dirs() -> list[Path]:
    dirs: list[Path] = []
    gmxlib = os.environ.get("GMXLIB", "")
    for entry in gmxlib.split(os.pathsep):
        if entry.strip():
            dirs.append(Path(entry.strip()))
    dirs.append(Path.cwd() / "forcefields")
    dirs.append(Path.cwd())
    gmx_bin = shutil.which("gmx") or shutil.which("gmx_mpi")
    if gmx_bin:
        prefix = Path(gmx_bin).resolve().parent.parent
        dirs.append(prefix / "share" / "gromacs" / "top")
    if os.environ.get("CONDA_PREFIX"):
        dirs.append(Path(os.environ["CONDA_PREFIX"]) / "share" / "gromacs" / "top")
    return dirs


def find_in_gmx_top(rel_path: str, top_dirs: list[Path]) -> Path | None:
    for d in top_dirs:
        candidate = d / rel_path
        if candidate.exists():
            return candidate
    return None


def main() -> None:
    print("=== Structural Screening Pipeline — Software & Force-Field Preflight ===")
    missing_required = 0

    print("\nCLI binaries:")
    for cmd, enabled, desc in CLI_TOOLS:
        if cmd == "lmp":
            found = shutil.which("lmp") or shutil.which("lmp_mpi") or shutil.which("lmp_serial")
        elif cmd == "gmx":
            found = shutil.which("gmx") or shutil.which("gmx_mpi")
        else:
            found = shutil.which(cmd)
        state = "OK" if found else ("MISSING" if enabled else "OPTIONAL_OFF")
        if enabled and not found:
            missing_required += 1
        print(f"  [{state:12s}] {cmd:22s} — {desc}")

    print("\nPython modules:")
    for mod, enabled, desc in PY_MODULES:
        try:
            importlib.import_module(mod)
            state = "OK"
        except Exception:
            state = "MISSING" if enabled else "OPTIONAL_OFF"
            if enabled:
                missing_required += 1
        print(f"  [{state:12s}] {mod:22s} — {desc}")

    print("\nGROMACS force-field & solvent verification:")
    top_dirs = discover_gmx_top_dirs()
    ff_id = "amber99sb-ildn"
    water_id = "tip3p"
    solvent_gro = "spc216.gro"
    ff_found = find_in_gmx_top(f"{ff_id}.ff/forcefield.itp", top_dirs)
    water_found = find_in_gmx_top(f"{ff_id}.ff/{water_id}.itp", top_dirs)
    solvent_found = find_in_gmx_top(solvent_gro, top_dirs)

    if ff_found:
        print(f"  [OK          ] {ff_id}.ff/forcefield.itp -> {ff_found}")
    else:
        print(f"  [MISSING     ] {ff_id}.ff/forcefield.itp — run: bash scripts/00b_install_forcefields.sh")
        if True:
            missing_required += 1

    if water_found:
        print(f"  [OK          ] {ff_id}.ff/{water_id}.itp -> {water_found}")
    elif ff_found:
        print(f"  [WARN        ] {ff_id}.ff/{water_id}.itp not found; verify water model compatibility.")
        if True:
            missing_required += 1

    if solvent_found:
        print(f"  [OK          ] solvent box {solvent_gro} -> {solvent_found}")
    else:
        print(f"  [MISSING     ] solvent box {solvent_gro}")
        if True:
            missing_required += 1

    if False:
        print(f"  [WARN        ] Protein FF '{ff_id}' is non-AMBER; ACPYPE GAFF2 should NOT be mixed blindly.")
        print(f"                 Provide a GAFF2 ligand topology (LIG_GMX.itp/.gro) or use amber99sb-ildn / amber14sb / amber19sb.")

    print("")
    if missing_required:
        print(f"[preflight] {missing_required} enabled tool(s)/force-field file(s) missing.")
        print("            Install env: conda env create -f environment.yml")
        print("            Install external FFs: bash scripts/00b_install_forcefields.sh")
        sys.exit(0)
    print("[preflight] All enabled core, MD force-field, solvent, and accessory checks passed.")


if __name__ == "__main__":
    main()

#!/usr/bin/env bash
set -euo pipefail

# Master runner for sample1
# Usage:
#   ./run_pipeline.sh                  # Full end-to-end automation (resume-safe, skip-completed)
#   ./run_pipeline.sh --skip-md        # Prepare, dock, validate, ADMET, and generate MD workspaces only
#   ./run_pipeline.sh --smoke-test     # Short 10 ps GROMACS / 500-step LAMMPS verification run
#   ./run_pipeline.sh --force          # Force re-run of completed MD stages
#   ./run_pipeline.sh --strict-redock  # Abort before MD if redocking RMSD > 2.0 A

SKIP_MD=false
SMOKE_TEST=false
FORCE_RUN=false
STRICT_REDOCK=false
MD_FLAGS=""

for arg in "$@"; do
  case "$arg" in
    --skip-md|--setup-only) SKIP_MD=true ;;
    --smoke-test) SMOKE_TEST=true; MD_FLAGS="$MD_FLAGS --smoke-test" ;;
    --force) FORCE_RUN=true; MD_FLAGS="$MD_FLAGS --force" ;;
    --strict-redock) STRICT_REDOCK=true ;;
  esac
done

echo "[0/7] Checking core tools, force fields, solvent boxes & accessories..."
python3 scripts/00_check_accessories.py

if [ -f "scripts/00b_install_forcefields.sh" ]; then
  echo "[0b/7] Ensuring required external force fields (amber99sb-ildn) are available..."
  bash scripts/00b_install_forcefields.sh || true
fi

if [ -d "$(pwd)/forcefields" ]; then
  export GMXLIB="$(pwd)/forcefields:${GMXLIB:-}"
fi

echo "[1/7] Preparing receptor, flexible side-chains & ligands..."
python3 scripts/01_prep_docking.py

echo "[2/7] Running multi-protocol docking (vina, smina, qvina2, gnina)..."
python3 scripts/02_run_docking.py

echo "[2b/7] Validating redocking RMSD (if isolated ligand exists)..."
python3 scripts/02b_redock_validate.py

echo "[2c/7] Generating automated post-docking interaction figures & 3D scripts..."
python3 scripts/02c_visualize_docking.py

# Pre-MD redocking quality gate (threshold 2.0 A)
if [ -f "results/redocking_validation.csv" ]; then
  python3 - "$STRICT_REDOCK" << 'PYEOF'
import csv, sys
strict = sys.argv[1].lower() == "true"
path = "results/redocking_validation.csv"
bad = []
with open(path, "r", encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        try:
            rmsd = float(row.get("rmsd_angstrom") or row.get("rmsd") or 0)
        except ValueError:
            continue
        if rmsd > 2.0:
            bad.append((row.get("protocol", "?"), row.get("ligand", "?"), rmsd))
if bad:
    msg = ", ".join(f"{p}/{l}={r:.2f}A" for p, l, r in bad)
    print(f"[Quality Gate] WARNING: Redocking RMSD > 2.0 A detected ({msg}).")
    if strict:
        print("[Quality Gate] Aborting before MD (--strict-redock enabled).", file=sys.stderr)
        sys.exit(1)
else:
    print("[Quality Gate] Redocking validation passed (<= 2.0 A).")
PYEOF
fi

echo "[3/7] Computing ADMET/CNS descriptors and PAINS filter..."
python3 scripts/03_admet_filter.py

echo "[4/7] Generating MD workspaces with staged receptor/poses (GROMACS=true, LAMMPS=true)..."
python3 scripts/04_setup_gromacs.py
python3 scripts/04b_setup_lammps.py

if [ "$SKIP_MD" = "false" ]; then
  echo "[4c/7] Executing GROMACS MD replicates..."
  for script in results/md/*/rep_*/run_md.sh; do
    if [ -f "$script" ]; then
      echo "  -> Running $script $MD_FLAGS"
      (cd "$(dirname "$script")" && bash run_md.sh $MD_FLAGS)
    fi
  done
  echo "[4d/7] Executing LAMMPS MD replicates..."
  for script in results/md_lammps/*/rep_*/run_lammps.sh; do
    if [ -f "$script" ]; then
      echo "  -> Running $script $MD_FLAGS"
      (cd "$(dirname "$script")" && bash run_lammps.sh $MD_FLAGS)
    fi
  done
  echo "[5/7] Analyzing completed GROMACS trajectories, H-bonds & convergence..."
  python3 scripts/05_analyze_md.py
  echo "[6/7] Comparing GROMACS vs LAMMPS outputs..."
  python3 scripts/06_compare_md.py
  echo "[7/7] Running MM/GBSA binding free energy & hotspot decomposition..."
  python3 scripts/07_mmgbsa.py
  echo "[7c/7] Generating automated post-MD RMSD, RMSF, occupancy & 3D visualizations..."
  python3 scripts/05b_visualize_md.py
else
  echo "[4c-7/7] Skipping MD execution & post-analysis (--skip-md)."
fi

echo "[7b/7] Computing multi-objective composite candidate ranking..."
python3 scripts/07b_rank_candidates.py

# Record reproducible run metadata snapshot
mkdir -p results
python3 - "$SMOKE_TEST" "$FORCE_RUN" "$STRICT_REDOCK" << 'PYEOF'
import datetime, json, shutil, subprocess, sys
from pathlib import Path

def ver(cmd):
    exe = shutil.which(cmd)
    if not exe:
        return None
    try:
        out = subprocess.check_output([exe, "--version"], stderr=subprocess.STDOUT, text=True, timeout=5)
        return out.strip().splitlines()[0][:120]
    except Exception:
        return exe

meta = {
    "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    "project_name": "sample1",
    "target_name": "MOLECULAR BASIS FOR AMYLOID FIBRIL FORMATION AND STABILITY (PDB: 2BFI)",
    "force_field": "amber99sb-ildn",
    "water_model": "tip3p",
    "random_seed": 42,
    "protocols": ["vina","smina","qvina2","gnina"],
    "smoke_test": sys.argv[1] == "true",
    "force_run": sys.argv[2] == "true",
    "strict_redock_gate": sys.argv[3] == "true",
    "tools": {
        "python3": sys.version.split()[0],
        "gmx": ver("gmx") or ver("gmx_mpi"),
        "lammps": ver("lmp") or ver("lmp_mpi") or ver("lmp_serial"),
        "vina": ver("vina"),
    },
}
Path("results/run_metadata.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
print("[Metadata] Saved results/run_metadata.json")
PYEOF

echo "Pipeline complete. Pull or import CSV / XVG / log.lammps files into the web visualizer."

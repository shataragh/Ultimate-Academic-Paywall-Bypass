#!/usr/bin/env python3
"""
Stage 4: Automated GROMACS MD system setup, pose/receptor staging, and per-replicate script generator.
- Force field: amber99sb-ildn (amber) | Water: tip3p (spc216.gro) | Ions: 0.15 M NaCl
- MDP nonbonded rules: rcoulomb=1 nm, rvdw=1 nm, modifier=Potential-shift-Verlet, DispCorr=EnerPres, constraints=h-bonds
- Temperature: 310 K | Pressure: 1 bar | Duration: 50 ns x 3 replicates
- Auto-stages receptor_clean.pdb (or receptor_fixed.pdb) and converts top docked pose to <ligand>_pose.sdf with RDKit net charge.
- Splits ACPYPE LIG_GMX.itp [ atomtypes ] cleanly before [ moleculetype ] and builds index.ndx (Protein_LIG / Water_and_ions).
"""

from __future__ import annotations

import csv
import shutil
import subprocess
from pathlib import Path

import yaml


def load_config(path: str = "config/config.yaml") -> dict:
    with open(path, "r", encoding="utf-8") as handle:
        return yaml.safe_load(handle)


def compute_ligand_net_charge(sdf_path: Path) -> int:
    """Compute integer formal net charge from SDF via RDKit (falls back to 0)."""
    try:
        from rdkit import Chem
        sup = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=True)
        mol = next((m for m in sup if m is not None), None)
        if mol is None:
            sup = Chem.SDMolSupplier(str(sdf_path), removeHs=False, sanitize=False)
            mol = next((m for m in sup if m is not None), None)
        if mol is not None:
            return int(Chem.GetFormalCharge(mol))
    except Exception:
        pass
    return 0


def stage_inputs(rep_dir: Path, out_dir: Path, ligand_name: str, primary_proto: str) -> tuple[bool, int]:
    """Copy prepared receptor and convert top docked ligand pose into the replicate workspace."""
    rep_dir.mkdir(parents=True, exist_ok=True)
    prep_dir = out_dir / "prepared"
    rec_src = prep_dir / "receptor_fixed.pdb"
    if not rec_src.exists():
        rec_src = prep_dir / "receptor_clean.pdb"
    if rec_src.exists():
        shutil.copy2(rec_src, rep_dir / "receptor_clean.pdb")

    pose_sdf = rep_dir / f"{ligand_name}_pose.sdf"
    dock_pdbqt = out_dir / "docking" / primary_proto / f"{ligand_name}_out.pdbqt"
    if not dock_pdbqt.exists():
        for alt in ("vina", "smina", "qvina2", "gnina", "vina-flex"):
            cand = out_dir / "docking" / alt / f"{ligand_name}_out.pdbqt"
            if cand.exists():
                dock_pdbqt = cand
                break

    has_pose = False
    if dock_pdbqt.exists() and shutil.which("obabel"):
        try:
            subprocess.run(
                ["obabel", str(dock_pdbqt), "-O", str(pose_sdf), "-f", "1", "-l", "1", "-h"],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
            has_pose = pose_sdf.exists() and pose_sdf.stat().st_size > 0
        except subprocess.CalledProcessError:
            has_pose = False

    if not has_pose:
        prep_sdf = prep_dir / "ligands" / f"{ligand_name}.sdf"
        if prep_sdf.exists():
            shutil.copy2(prep_sdf, pose_sdf)
            has_pose = True

    net_charge = compute_ligand_net_charge(pose_sdf) if has_pose else 0
    (rep_dir / "ligand_charge.txt").write_text(f"{net_charge}\n", encoding="utf-8")
    return has_pose, net_charge


def write_mdp_files(mdp_dir: Path, md_cfg: dict, seed: int) -> None:
    mdp_dir.mkdir(parents=True, exist_ok=True)
    temp = md_cfg["temperature_k"]
    press = md_cfg["pressure_bar"]
    dt_ps = float(md_cfg["timestep_fs"]) / 1000.0
    nsteps_nvt = int(round(float(md_cfg["nvt_duration_ps"]) / dt_ps))
    nsteps_npt = int(round(float(md_cfg["npt_duration_ps"]) / dt_ps))
    nsteps_md = int(round(float(md_cfg["duration_ns"]) * 1000.0 / dt_ps))
    nstout = max(1, int(round(float(md_cfg["save_interval_ps"]) / dt_ps)))

    rcoulomb = float(md_cfg.get("rcoulomb_nm", 1))
    rvdw = float(md_cfg.get("rvdw_nm", 1))
    rvdw_switch = float(md_cfg.get("rvdw_switch_nm", 0))
    vdw_modifier = str(md_cfg.get("vdw_modifier", "Potential-shift-Verlet"))
    disp_corr = str(md_cfg.get("disp_corr", "EnerPres"))
    constraints = str(md_cfg.get("constraints", "h-bonds"))
    vdw_switch_line = f"rvdw-switch             = {rvdw_switch}\n" if vdw_modifier == "force-switch" and rvdw_switch > 0 else ""

    nonbonded = f"""cutoff-scheme           = Verlet
coulombtype             = PME
rcoulomb                = {rcoulomb}
vdwtype                 = cutoff
vdw-modifier            = {vdw_modifier}
{vdw_switch_line}rvdw                    = {rvdw}
DispCorr                = {disp_corr}"""

    (mdp_dir / "ions.mdp").write_text(
        f"""integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
cutoff-scheme = Verlet
coulombtype = cutoff
rcoulomb    = {rcoulomb}
rvdw        = {rvdw}
pbc         = xyz
""",
        encoding="utf-8",
    )

    (mdp_dir / "em.mdp").write_text(
        f"""integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = {int(md_cfg["em_max_steps"])}
{nonbonded}
pbc         = xyz
""",
        encoding="utf-8",
    )

    for fname, define_line, cont, pcoupl, gen_vel, nsteps in [
        ("nvt.mdp", "define                  = -DPOSRES", "no", "no", "yes", nsteps_nvt),
        ("npt.mdp", "define                  = -DPOSRES", "yes", "C-rescale", "no", nsteps_npt),
        ("md.mdp", "", "yes", "Parrinello-Rahman", "no", nsteps_md),
    ]:
        p_block = (
            "pcoupl                  = no"
            if pcoupl == "no"
            else f"""pcoupl                  = {pcoupl}
pcoupltype              = isotropic
tau_p                   = 2.0
ref_p                   = {press}
compressibility         = 4.5e-5"""
        )
        vel_block = (
            f"""gen_vel                 = yes
gen_temp                = {temp}
gen_seed                = {seed}"""
            if gen_vel == "yes"
            else "gen_vel                 = no"
        )
        # Note: run_md.sh updates tc-grps to Protein_LIG Water_and_ions automatically for holo complexes.
        (mdp_dir / fname).write_text(
            f"""{define_line}
integrator              = md
nsteps                  = {nsteps}
dt                      = {dt_ps}
nstxout-compressed      = {nstout}
nstenergy               = {nstout}
nstlog                  = {nstout}
continuation            = {cont}
constraint_algorithm    = lincs
constraints             = {constraints}
{nonbonded}
tcoupl                  = V-rescale
tc-grps                 = Protein Non-Protein
tau_t                   = 0.1 0.1
ref_t                   = {temp} {temp}
{p_block}
pbc                     = xyz
{vel_block}
""",
            encoding="utf-8",
        )


def write_run_script(rep_dir: Path, md_cfg: dict, ligand_name: str, net_charge: int) -> None:
    ff = md_cfg["force_field"]
    ff_family = md_cfg.get("force_field_family", "amber")
    water = md_cfg["water_model"]
    solvent_gro = md_cfg.get("solvent_gro", "spc216.gro")
    box_type = md_cfg["box_type"]
    box_dist = md_cfg["box_distance_nm"]
    conc = md_cfg["ion_concentration_m"]
    param_lig = bool(md_cfg.get("parameterize_ligand", True))
    acpype_ok = bool(md_cfg.get("acpype_compatible", True))
    lig_ff_label = str(md_cfg.get("ligand_force_field", "GAFF2"))
    charge_method = md_cfg.get("ligand_charge_method", "bcc")
    temp = md_cfg["temperature_k"]
    gpu_auto = "true" if bool(md_cfg.get("enable_gpu_auto", True)) else "false"

    acpype_block = ""
    if param_lig and acpype_ok:
        acpype_block = f"""# Automated holo-complex ligand parameterization via ACPYPE (GAFF2 + {charge_method.upper()}, auto net charge)
NET_CHARGE=$(cat ligand_charge.txt 2>/dev/null || echo "{net_charge}")
if [ ! -f "LIG_GMX.itp" ] && command -v acpype >/dev/null 2>&1 && [ -f "{ligand_name}_pose.sdf" ]; then
  echo "[run_md] Running ACPYPE (GAFF2, {charge_method}, net charge $NET_CHARGE) for {ligand_name}..."
  acpype -i "{ligand_name}_pose.sdf" -b LIG -c {charge_method} -n "$NET_CHARGE" -f || true
  [ -f LIG.acpype/LIG_GMX.itp ] && cp LIG.acpype/LIG_GMX.itp ./LIG_GMX.itp
  [ -f LIG.acpype/LIG_GMX.gro ] && cp LIG.acpype/LIG_GMX.gro ./LIG_GMX.gro
fi
"""
    elif param_lig and not acpype_ok:
        acpype_block = f"""# NOTE: Protein force field '{ff}' ({ff_family}) is NOT compatible with GAFF2/ACPYPE.
# Provide a matched {lig_ff_label} ligand topology (LIG_GMX.itp & LIG_GMX.gro) in this folder for holo MD.
if [ ! -f "LIG_GMX.itp" ]; then
  echo "[run_md] WARNING: No {lig_ff_label} LIG_GMX.itp found for {ff}; running apo receptor unless supplied."
fi
"""

    merge_py = r"""import re
from pathlib import Path

rec = Path("processed.gro").read_text(encoding="utf-8").splitlines()
lig = Path("LIG_GMX.gro").read_text(encoding="utf-8").splitlines()
rec_n = int(rec[1].strip())
lig_n = int(lig[1].strip())
merged = [rec[0], str(rec_n + lig_n), *rec[2:-1], *lig[2:-1], rec[-1]]
Path("processed.gro").write_text("\n".join(merged) + "\n", encoding="utf-8")

# Split LIG_GMX.itp into LIG_atomtypes.itp and LIG_mol.itp to obey GROMACS directive order
raw_itp = Path("LIG_GMX.itp").read_text(encoding="utf-8")
atomtypes_lines = []
mol_lines = []
section = None
for line in raw_itp.splitlines():
    m = re.match(r"^\s*\[\s*([^\]]+?)\s*\]", line)
    if m:
        section = m.group(1).strip().lower()
    if section == "atomtypes":
        atomtypes_lines.append(line)
    else:
        mol_lines.append(line)

if atomtypes_lines:
    Path("LIG_atomtypes.itp").write_text("\n".join(atomtypes_lines) + "\n", encoding="utf-8")
mol_text = "\n".join(mol_lines) + "\n"
if "posre_LIG.itp" not in mol_text:
    mol_text += '\n#ifdef POSRES\n#include "posre_LIG.itp"\n#endif\n'
Path("LIG_mol.itp").write_text(mol_text, encoding="utf-8")

# Determine actual ligand molecule name from [ moleculetype ]
lig_molname = "LIG"
mol_match = re.search(r"\[\s*moleculetype\s*\]\s*(?:;.*\n)*\s*(\S+)", mol_text)
if mol_match:
    lig_molname = mol_match.group(1)

topol = Path("topol.top").read_text(encoding="utf-8")
if atomtypes_lines and "LIG_atomtypes.itp" not in topol:
    topol = re.sub(
        r'(#include\s+"[^"]*forcefield\.itp")',
        r'\1\n#include "LIG_atomtypes.itp"',
        topol,
        count=1,
    )
if "LIG_mol.itp" not in topol:
    if '#include "posre.itp"' in topol:
        topol = topol.replace('#include "posre.itp"', '#include "posre.itp"\n#include "LIG_mol.itp"', 1)
    else:
        topol = topol.replace('[ system ]', '#include "LIG_mol.itp"\n\n[ system ]', 1)
if not re.search(rf"^\s*{re.escape(lig_molname)}\s+\d+", topol, flags=re.MULTILINE):
    topol = topol.rstrip() + f"\n{lig_molname:<20s} 1\n"
Path("topol.top").write_text(topol, encoding="utf-8")
print(f"Merged holo complex: {rec_n} protein + {lig_n} ligand atoms (moleculetype={lig_molname}).")"""

    script = f"""#!/usr/bin/env bash
set -euo pipefail

# Execute from {rep_dir}
# Usage: bash run_md.sh [--smoke-test] [--force]
SMOKE_TEST=false
FORCE_RUN=false
for arg in "$@"; do
  case "$arg" in
    --smoke-test) SMOKE_TEST=true ;;
    --force) FORCE_RUN=true ;;
  esac
done

PIPELINE_ROOT="$(cd "$(dirname "$0")/../../../.." && pwd)"
if [ -d "$PIPELINE_ROOT/forcefields" ]; then
  export GMXLIB="$PIPELINE_ROOT/forcefields:${{GMXLIB:-}}"
fi

GMX_BIN=$(command -v gmx || command -v gmx_mpi || true)
if [ -z "$GMX_BIN" ]; then
  echo "GROMACS ('gmx' / 'gmx_mpi') not found on PATH." >&2
  exit 1
fi

if [ "$FORCE_RUN" = "false" ] && [ "$SMOKE_TEST" = "false" ] && [ -f "md.gro" ] && [ -f "md.xtc" ]; then
  echo "[run_md] Completed production output found (md.gro + md.xtc); skipping. Pass --force to re-run."
  exit 0
fi

if [ ! -f "receptor_clean.pdb" ]; then
  echo "receptor_clean.pdb missing in $(pwd); re-run scripts/04_setup_gromacs.py." >&2
  exit 1
fi

# Auto-detect CPU threads (thread-MPI only) & NVIDIA/CUDA GPU offloading
ENABLE_GPU_AUTO={gpu_auto}
NT_ARG=""
if [ "$(basename "$GMX_BIN")" = "gmx" ]; then
  NCORES=$(nproc 2>/dev/null || echo 1)
  NT_ARG="-nt $NCORES"
fi

GPU_FLAGS=""
if [ "$ENABLE_GPU_AUTO" = "true" ] && command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
  if "$GMX_BIN" --version 2>/dev/null | grep -qiE "GPU support:[[:space:]]*enabled|CUDA|SYCL|HIP|OpenCL"; then
    GPU_FLAGS="-nb gpu -pme gpu"
    echo "[run_md] GPU acceleration enabled ($GPU_FLAGS)"
  fi
fi
if [ -z "$GPU_FLAGS" ]; then
  echo "[run_md] Running on CPU ($GMX_BIN $NT_ARG)"
fi

HOLO=0
if [ "$FORCE_RUN" = "true" ] || [ ! -f "solv_ions.gro" ] || [ ! -f "topol.top" ]; then
{acpype_block}
  "$GMX_BIN" pdb2gmx -f receptor_clean.pdb -o processed.gro -ff {ff} -water {water} -ignh

  # Properly merge holo complex coordinates AND split [ atomtypes ] before [ moleculetype ]
  if [ -f "LIG_GMX.gro" ] && [ -f "LIG_GMX.itp" ]; then
    HOLO=1
    python3 - << 'PYEOF'
{merge_py}
PYEOF

    # Heavy-atom position restraints for ligand during NVT/NPT equilibration
    printf "0 & ! a H*\nq\n" | "$GMX_BIN" make_ndx -f LIG_GMX.gro -o lig_idx.ndx >/dev/null 2>&1 || true
    if [ -f "lig_idx.ndx" ]; then
      printf "System_&_!H*\n" | "$GMX_BIN" genrestr -f LIG_GMX.gro -n lig_idx.ndx -o posre_LIG.itp -fc 1000 1000 1000 >/dev/null 2>&1 || true
    fi
    if [ ! -f "posre_LIG.itp" ]; then
      printf "[ position_restraints ]\n; empty fallback\n" > posre_LIG.itp
    fi
  fi

  "$GMX_BIN" editconf -f processed.gro -o newbox.gro -c -d {box_dist} -bt {box_type}
  "$GMX_BIN" solvate -cp newbox.gro -cs {solvent_gro} -o solv.gro -p topol.top

  "$GMX_BIN" grompp -f mdp/ions.mdp -c solv.gro -p topol.top -o ions.tpr -maxwarn 1
  printf "SOL\n" | "$GMX_BIN" genion -s ions.tpr -o solv_ions.gro -p topol.top -pname NA -nname CL -neutral -conc {conc}
else
  echo "[run_md] Reusing existing solv_ions.gro and topol.top."
  if [ -f "LIG_GMX.gro" ] && [ -f "LIG_GMX.itp" ]; then
    HOLO=1
  fi
fi

# Build index.ndx with coupled thermostat groups Protein_LIG / Water_and_ions for holo runs
INDEX_ARG=""
if [ "$HOLO" = "1" ]; then
  if [ "$FORCE_RUN" = "true" ] || [ ! -f "index.ndx" ]; then
    printf "1 | 13\nq\n" | "$GMX_BIN" make_ndx -f solv_ions.gro -o index.ndx >/dev/null 2>&1 || true
  fi
  if [ -f "index.ndx" ] && grep -q "Protein_LIG" index.ndx && grep -q "Water_and_ions" index.ndx; then
    for f in mdp/nvt.mdp mdp/npt.mdp mdp/md.mdp; do
      sed -i 's/^tc-grps.*/tc-grps                 = Protein_LIG Water_and_ions/' "$f"
    done
    INDEX_ARG="-n index.ndx"
  fi
fi

# Prepare active MDP directory (shortened 10 ps NPT + 10 ps MD when --smoke-test is passed)
MDP_DIR="mdp"
if [ "$SMOKE_TEST" = "true" ]; then
  MDP_DIR="mdp_smoke"
  rm -rf "$MDP_DIR" && cp -r mdp "$MDP_DIR"
  sed -i 's/^nsteps.*/nsteps                  = 5000/' "$MDP_DIR/nvt.mdp" "$MDP_DIR/npt.mdp" "$MDP_DIR/md.mdp"
  sed -i 's/^nstxout-compressed.*/nstxout-compressed      = 500/' "$MDP_DIR/md.mdp"
  sed -i 's/^nstenergy.*/nstenergy               = 500/' "$MDP_DIR/md.mdp"
  echo "[run_md] Smoke-test mode enabled (5000 steps per NVT/NPT/MD)."
fi

if [ "$FORCE_RUN" = "true" ] || [ ! -f "em.gro" ]; then
  "$GMX_BIN" grompp -f "$MDP_DIR/em.mdp" -c solv_ions.gro -p topol.top -o em.tpr
  "$GMX_BIN" mdrun -v -deffnm em $NT_ARG
else
  echo "[run_md] Skipping EM (em.gro exists)."
fi

if [ "$FORCE_RUN" = "true" ] || [ "$SMOKE_TEST" = "true" ] || [ ! -f "nvt.gro" ]; then
  if [ "$FORCE_RUN" = "false" ] && [ "$SMOKE_TEST" = "false" ] && [ -f "nvt.cpt" ] && [ -f "nvt.tpr" ]; then
    echo "[run_md] Resuming NVT from nvt.cpt..."
    "$GMX_BIN" mdrun -v -deffnm nvt -cpi nvt.cpt -append $NT_ARG $GPU_FLAGS
  else
    "$GMX_BIN" grompp -f "$MDP_DIR/nvt.mdp" -c em.gro -r em.gro -p topol.top $INDEX_ARG -o nvt.tpr
    "$GMX_BIN" mdrun -v -deffnm nvt $NT_ARG $GPU_FLAGS
  fi
else
  echo "[run_md] Skipping NVT (nvt.gro exists)."
fi

if [ "$FORCE_RUN" = "true" ] || [ "$SMOKE_TEST" = "true" ] || [ ! -f "npt.gro" ]; then
  if [ "$FORCE_RUN" = "false" ] && [ "$SMOKE_TEST" = "false" ] && [ -f "npt.cpt" ] && [ -f "npt.tpr" ]; then
    echo "[run_md] Resuming NPT from npt.cpt..."
    "$GMX_BIN" mdrun -v -deffnm npt -cpi npt.cpt -append $NT_ARG $GPU_FLAGS
  else
    "$GMX_BIN" grompp -f "$MDP_DIR/npt.mdp" -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top $INDEX_ARG -o npt.tpr
    "$GMX_BIN" mdrun -v -deffnm npt $NT_ARG $GPU_FLAGS
  fi
else
  echo "[run_md] Skipping NPT (npt.gro exists)."
fi

if [ "$FORCE_RUN" = "false" ] && [ "$SMOKE_TEST" = "false" ] && [ -f "md.cpt" ] && [ -f "md.tpr" ]; then
  echo "[run_md] Resuming production MD from checkpoint md.cpt..."
  "$GMX_BIN" mdrun -v -deffnm md -cpi md.cpt -append $NT_ARG $GPU_FLAGS
else
  "$GMX_BIN" grompp -f "$MDP_DIR/md.mdp" -c npt.gro -t npt.cpt -p topol.top $INDEX_ARG -o md.tpr
  "$GMX_BIN" mdrun -v -deffnm md $NT_ARG $GPU_FLAGS
fi
echo "[run_md] Completed GROMACS simulation ({temp} K) in $(pwd)"
"""
    script_path = rep_dir / "run_md.sh"
    script_path.write_text(script, encoding="utf-8")
    script_path.chmod(0o750)


def main() -> None:
    cfg = load_config()
    out_dir = Path(cfg["project"]["output_dir"])
    md_cfg = cfg["gromacs_md"]
    base_seed = int(cfg["project"]["random_seed"])
    replicates = int(md_cfg["replicates"])
    primary_proto = str(cfg.get("docking_protocols", {}).get("primary_protocol", "vina"))

    shortlist_path = out_dir / "md_shortlist.csv"
    if not shortlist_path.exists():
        print("[Stage 4] results/md_shortlist.csv not found; run Stage 3 first.")
        return
    with shortlist_path.open("r", encoding="utf-8") as handle:
        shortlist = list(csv.DictReader(handle))

    for l_idx, row in enumerate(shortlist):
        ligand = row["ligand"]
        for rep in range(1, replicates + 1):
            rep_dir = out_dir / "md" / ligand / f"rep_{rep}"
            has_pose, net_charge = stage_inputs(rep_dir, out_dir, ligand, primary_proto)
            write_mdp_files(rep_dir / "mdp", md_cfg, seed=base_seed + l_idx * 100 + rep)
            write_run_script(rep_dir, md_cfg, ligand_name=ligand, net_charge=net_charge)
            pose_status = f"holo pose staged (charge={net_charge:+d})" if has_pose else "receptor only (apo)"
            print(f"[Stage 4] Generated GROMACS workspace -> {rep_dir} [{pose_status}]")


if __name__ == "__main__":
    main()

#!/usr/bin/env bash
set -euo pipefail

# Automated GROMACS external force-field installer for sample1
# Usage: bash scripts/00b_install_forcefields.sh [--all]
# Checks GMXLIB and GROMACS share/gromacs/top; falls back to ./forcefields (user-writable).

INSTALL_ALL=false
if [ "${1:-}" = "--all" ]; then
  INSTALL_ALL=true
fi

CONFIGURED_FF="amber99sb-ildn"
TARGET_DIR=""

if [ -n "${CONDA_PREFIX:-}" ] && [ -d "$CONDA_PREFIX/share/gromacs/top" ] && [ -w "$CONDA_PREFIX/share/gromacs/top" ]; then
  TARGET_DIR="$CONDA_PREFIX/share/gromacs/top"
elif [ -n "${GMXLIB:-}" ] && [ -d "$GMXLIB" ] && [ -w "$GMXLIB" ]; then
  TARGET_DIR="$GMXLIB"
else
  GMX_BIN=$(command -v gmx || command -v gmx_mpi || true)
  if [ -n "$GMX_BIN" ]; then
    CAND_DIR="$(dirname "$(readlink -f "$GMX_BIN")")/../share/gromacs/top"
    if [ -d "$CAND_DIR" ] && [ -w "$CAND_DIR" ]; then
      TARGET_DIR="$CAND_DIR"
    fi
  fi
fi

if [ -z "$TARGET_DIR" ]; then
  TARGET_DIR="$(pwd)/forcefields"
  mkdir -p "$TARGET_DIR"
  echo "[ff-install] System GROMACS top dir is read-only or missing; installing locally into $TARGET_DIR"
  echo "[ff-install] Remember: export GMXLIB="$TARGET_DIR:${GMXLIB:-}" (run_md.sh adds ./forcefields automatically)."
else
  echo "[ff-install] Using writable GROMACS topology directory: $TARGET_DIR"
fi

fetch_extract() {
  local name="$1"
  local url="$2"
  local marker="$TARGET_DIR/${name}.ff/forcefield.itp"
  if [ -f "$marker" ]; then
    echo "[ff-install] OK: ${name}.ff already installed at $TARGET_DIR/${name}.ff"
    return 0
  fi
  if ! command -v curl >/dev/null 2>&1; then
    echo "[ff-install] curl is required to download ${name}.ff" >&2
    return 1
  fi
  echo "[ff-install] Downloading ${name}.ff ..."
  local tmp
  tmp=$(mktemp -d)
  trap 'rm -rf "$tmp"' RETURN
  curl -fSL "$url" -o "$tmp/${name}.tgz"
  tar -xzf "$tmp/${name}.tgz" -C "$tmp"
  local found_dir
  found_dir=$(find "$tmp" -maxdepth 3 -type d -name "*.ff" | head -n 1 || true)
  if [ -z "$found_dir" ] || [ ! -f "$found_dir/forcefield.itp" ]; then
    echo "[ff-install] Archive for ${name} did not contain a valid .ff/forcefield.itp directory." >&2
    return 1
  fi
  cp -r "$found_dir" "$TARGET_DIR/${name}.ff"
  echo "[ff-install] Installed -> $TARGET_DIR/${name}.ff"
}

if [ "$INSTALL_ALL" = "true" ] || [ "$CONFIGURED_FF" = "amber14sb" ]; then
  fetch_extract "amber14sb" "https://github.com/intbio/gromacs_ff/raw/master/amber14sb_OL15.ff.tar.gz" || true
fi

if [ "$INSTALL_ALL" = "true" ] || [ "$CONFIGURED_FF" = "charmm36-jul2022" ]; then
  fetch_extract "charmm36-jul2022" "https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/charmm36-jul2022.ff.tgz" || true
fi

if [ "$CONFIGURED_FF" = "amber19sb" ] && [ ! -f "$TARGET_DIR/amber19sb.ff/forcefield.itp" ]; then
  echo "[ff-install] amber19sb.ff is not bundled as a stock GROMACS download."
  echo "             Place a validated amber19sb.ff folder (e.g., converted from AmberTools leaprc.protein.ff19SB via ParmEd) in $TARGET_DIR/amber19sb.ff"
fi

if [ "true" = "true" ]; then
  echo "[ff-install] Configured force field '$CONFIGURED_FF' is bundled natively in stock GROMACS."
fi

if command -v tleap >/dev/null 2>&1; then
  echo "[ff-install] AmberTools (tleap) detected — ready for AMBER/GAFF2/gmx_MMPBSA."
else
  echo "[ff-install] AmberTools (tleap) not found — install via: conda install -c conda-forge ambertools"
fi

echo "[ff-install] Done."

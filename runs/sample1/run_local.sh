#!/usr/bin/env bash
set -euo pipefail

# Self-contained local workstation runner for sample1
# Works offline / when Google Colab is blocked (Linux, macOS, or Windows WSL2).
# Usage:
#   bash run_local.sh                  # Full pipeline (auto-creates local micromamba env if needed)
#   bash run_local.sh --skip-md        # Prepare, dock, ADMET filter & setup MD workspaces
#   bash run_local.sh --smoke-test     # Short verification MD run
#   bash run_local.sh --preflight-only # Check local tools only
#   bash run_local.sh --no-auto-install # Use active Python / conda without bootstrapping micromamba

cd "$(dirname "${BASH_SOURCE[0]}")"
WORK_DIR="$(pwd)"
PROJECT_SLUG="sample1"
AUTO_INSTALL=true
PREFLIGHT_ONLY=false
RESUME_RUN=false
PIPELINE_ARGS=()

for arg in "$@"; do
  case "$arg" in
    --no-auto-install) AUTO_INSTALL=false ;;
    --preflight-only) PREFLIGHT_ONLY=true ;;
    --resume) RESUME_RUN=true ;;
    *) PIPELINE_ARGS+=("$arg") ;;
  esac
done

if [ "${RESUME_RUN}" = "true" ] || [ "${PIPELINE_RESUME:-0}" = "1" ]; then
  RESUME_RUN=true
  export PIPELINE_RESUME=1
fi

mkdir -p results

update_status() {
  local st="$1"
  local stage="$2"
  local msg="$3"
  local rc="${4:-}"
  python3 - "$st" "$stage" "$msg" "$rc" "$PROJECT_SLUG" << 'PYEOF' || true
import datetime, json, sys
from pathlib import Path
st, stage, msg, rc, slug = sys.argv[1:6]
data = {
    "status": st,
    "stage": stage,
    "message": msg,
    "projectSlug": slug,
    "updatedAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
}
if rc != "":
    try:
        data["returncode"] = int(rc)
    except ValueError:
        pass
Path("local_status.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
PYEOF
}

update_status "running" "init" "Initializing local workstation environment..."

# Ignore SIGHUP so closing terminal or disconnecting AI Studio never aborts long runs
if [ "${PIPELINE_DETACHED:-0}" = "1" ]; then
  trap '' HUP
fi

# Auto-detect server capacity (CPU cores / cgroup quota / free RAM / free disk)
DETECTED_CPUS="$(python3 - << 'PYEOF' 2>/dev/null || nproc 2>/dev/null || echo 2
import os
from pathlib import Path
host = os.cpu_count() or 2
eff = host
p2 = Path("/sys/fs/cgroup/cpu.max")
if p2.exists():
    parts = p2.read_text().strip().split()
    if len(parts) == 2 and parts[0] != "max":
        try:
            q, per = float(parts[0]), float(parts[1])
            if q > 0 and per > 0:
                eff = max(1, min(host, int(q / per + 0.001)))
        except Exception:
            pass
print(eff)
PYEOF
)"
if [ -n "${PIPELINE_THREADS:-}" ]; then
  EFF_THREADS="${PIPELINE_THREADS}"
elif [ "${DETECTED_CPUS}" -ge 4 ]; then
  EFF_THREADS="$((DETECTED_CPUS - 1))"
else
  EFF_THREADS="${DETECTED_CPUS}"
fi
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-${EFF_THREADS}}"
export GMX_MAXTHREADS="${GMX_MAXTHREADS:-${EFF_THREADS}}"
export OPENMM_CPU_THREADS="${OPENMM_CPU_THREADS:-${EFF_THREADS}}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-${EFF_THREADS}}"
export SCREENING_WORKERS="${SCREENING_WORKERS:-${EFF_THREADS}}"

package_results_zip() {
  local zip_path="results/${PROJECT_SLUG}_local_results.zip"
  python3 - "$zip_path" << 'PYEOF' || true
import os, sys, zipfile
from pathlib import Path
zip_path = Path(sys.argv[1])
res_dir = Path("results")
if res_dir.is_dir():
    tmp = res_dir / f".{zip_path.stem}.tmp.zip"
    with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for p in sorted(res_dir.rglob("*")):
            if not p.is_file():
                continue
            if p.resolve() == zip_path.resolve() or p.resolve() == tmp.resolve():
                continue
            if p.suffix.lower() in {".xtc", ".trr", ".edr"} and p.stat().st_size > 25_000_000:
                continue
            zf.write(p, arcname=p.relative_to(res_dir).as_posix())
    os.replace(tmp, zip_path)
    print(f"[Local] Packaged Step 6 results archive -> {zip_path}")
PYEOF
}

LIMIT_HIT=false
on_term_checkpoint() {
  LIMIT_HIT=true
  echo "[Local] Termination/limit signal received — checkpointing partial results..."
  package_results_zip
  update_status "limit-reached" "checkpointed" "Run interrupted by signal/server limit; partial results packaged into results/${PROJECT_SLUG}_local_results.zip." "124"
  exit 124
}
trap 'on_term_checkpoint' TERM INT

# Detect local micromamba / conda environment or bootstrap local micromamba
ENV_NAME="structural-screening"
LOCAL_MAMBA_ROOT="${WORK_DIR}/.micromamba"
LOCAL_ENV_DIR="${LOCAL_MAMBA_ROOT}/envs/${ENV_NAME}"
RUN_CMD=()

if command -v micromamba >/dev/null 2>&1 && micromamba env list 2>/dev/null | grep -qE "(^|[ /])${ENV_NAME}( |$)"; then
  echo "[Local] Using system micromamba environment: ${ENV_NAME}"
  RUN_CMD=(micromamba run -n "${ENV_NAME}")
elif command -v conda >/dev/null 2>&1 && conda env list 2>/dev/null | grep -qE "(^|[ /])${ENV_NAME}( |$)"; then
  echo "[Local] Using system conda environment: ${ENV_NAME}"
  RUN_CMD=(conda run --no-capture-output -n "${ENV_NAME}")
elif [ -x "${LOCAL_ENV_DIR}/bin/python3" ]; then
  echo "[Local] Reusing local environment: ${LOCAL_ENV_DIR}"
  export PATH="${LOCAL_ENV_DIR}/bin:${PATH}"
elif [ -x "${LOCAL_ENV_DIR}/bin/python" ]; then
  echo "[Local] Reusing local environment: ${LOCAL_ENV_DIR}"
  export PATH="${LOCAL_ENV_DIR}/bin:${PATH}"
elif [ "${AUTO_INSTALL}" = "true" ] && [ -f "environment.yml" ] && [ "${PREFLIGHT_ONLY}" = "false" ]; then
  echo "[Local] Bootstrapping isolated scientific stack in ${LOCAL_MAMBA_ROOT}..."
  update_status "running" "installing_env" "Installing scientific dependencies via local micromamba..."
  OS_NAME="$(uname -s)"
  ARCH_NAME="$(uname -m)"
  case "${OS_NAME}-${ARCH_NAME}" in
    Linux-x86_64) MAMBA_PLATFORM="linux-64" ;;
    Linux-aarch64|Linux-arm64) MAMBA_PLATFORM="linux-aarch64" ;;
    Darwin-arm64) MAMBA_PLATFORM="osx-arm64" ;;
    Darwin-x86_64) MAMBA_PLATFORM="osx-64" ;;
    *)
      echo "[Local] Unsupported OS/arch for automatic micromamba: ${OS_NAME}-${ARCH_NAME}" >&2
      MAMBA_PLATFORM=""
      ;;
  esac

  if [ -n "${MAMBA_PLATFORM}" ]; then
    mkdir -p "${LOCAL_MAMBA_ROOT}/bin" "${LOCAL_MAMBA_ROOT}/pkgs"
    export CONDA_PKGS_DIRS="${LOCAL_MAMBA_ROOT}/pkgs"
    MAMBA_BIN="${LOCAL_MAMBA_ROOT}/bin/micromamba"
    if [ ! -x "${MAMBA_BIN}" ]; then
      if command -v curl >/dev/null 2>&1; then
        curl -Ls "https://micro.mamba.pm/api/micromamba/${MAMBA_PLATFORM}/latest" | tar -xvj -C "${LOCAL_MAMBA_ROOT}" bin/micromamba
      else
        echo "[Local] curl is required to download micromamba automatically." >&2
      fi
    fi
    if [ -x "${MAMBA_BIN}" ]; then
      MAMBA_ROOT_PREFIX="${LOCAL_MAMBA_ROOT}" "${MAMBA_BIN}" create -y -p "${LOCAL_ENV_DIR}" -f environment.yml
      export PATH="${LOCAL_ENV_DIR}/bin:${PATH}"
    fi
  fi
fi

exec > >(tee -a results/pipeline.log) 2>&1
echo "=== Local Structural Screening Run: sample1 ($(date -u '+%Y-%m-%d %H:%M:%S UTC')) ==="
echo "[Capacity] Effective CPUs: ${DETECTED_CPUS} | Threads: ${EFF_THREADS} | Detached: ${PIPELINE_DETACHED:-0} | Wall cap (min): ${PIPELINE_MAX_WALL_MIN:-none}"

if [ "${PREFLIGHT_ONLY}" = "true" ]; then
  update_status "running" "preflight" "Running local software & force-field preflight..."
  if [ ${#RUN_CMD[@]} -gt 0 ]; then
    "${RUN_CMD[@]}" python3 scripts/00_check_accessories.py
  else
    python3 scripts/00_check_accessories.py
  fi
  RC=$?
  update_status "finished" "preflight_done" "Local preflight inspection finished." "$RC"
  exit "$RC"
fi

if [ "${RESUME_RUN}" = "true" ]; then
  echo "[Resume] Checking existing docking summaries and GROMACS md.cpt checkpoints..."
  python3 - << 'PYEOF' || true
from pathlib import Path
patched = 0
for md_sh in Path("results/md").glob("*/rep_*/run_md.sh"):
    if not (md_sh.parent / "md.cpt").exists():
        continue
    txt = md_sh.read_text(errors="ignore")
    if "-cpi md.cpt" not in txt and "mdrun -deffnm md" in txt:
        md_sh.write_text(txt.replace("mdrun -deffnm md", "mdrun -deffnm md -cpi md.cpt -append"))
        patched += 1
if patched:
    print(f"[Resume] Enabled -cpi md.cpt -append on {patched} GROMACS replicate script(s).")
PYEOF
fi

update_status "running" "pipeline" "Executing local screening pipeline (${PIPELINE_ARGS[*]:-full}) using ${EFF_THREADS} thread(s)..."
set +e
if [ ${#RUN_CMD[@]} -gt 0 ]; then
  "${RUN_CMD[@]}" bash run_pipeline.sh "${PIPELINE_ARGS[@]}"
  RC=$?
else
  bash run_pipeline.sh "${PIPELINE_ARGS[@]}"
  RC=$?
fi
set -e

package_results_zip

if [ "$LIMIT_HIT" = "true" ]; then
  exit 124
elif [ "$RC" -eq 0 ]; then
  update_status "finished" "finished" "Local run complete. Import results/${PROJECT_SLUG}_local_results.zip into Step 6." "0"
else
  update_status "failed" "failed" "Local run exited with code ${RC}. Inspect results/pipeline.log." "$RC"
fi

exit "$RC"

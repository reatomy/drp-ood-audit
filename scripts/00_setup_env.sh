#!/usr/bin/env bash
# Environment setup for the DRP project on the analysis server.
# Target: NVIDIA RTX PRO 5000 Blackwell (GB202GL, sm_120 / compute capability 12.0)
#
# Run:  bash 00_setup_env.sh
# Idempotent: safe to re-run.

set -euo pipefail

# Pick a writable project root. This host keeps per-user dirs on the 35 TB
# volume (/data/<user>), but /data itself is root-owned, so fall back to $HOME
# on the 845 GB root filesystem rather than blocking on a password.
pick_root() {
    if [ -n "${DRP_ROOT:-}" ]; then echo "$DRP_ROOT"; return; fi
    if [ -w "/data/$USER" ] || mkdir -p "/data/$USER/drp" 2>/dev/null; then
        echo "/data/$USER/drp"; return
    fi
    if mkdir -p /data/drp 2>/dev/null; then echo /data/drp; return; fi
    echo "$HOME/drp"
}
ROOT="$(pick_root)"
VENV="$ROOT/venv"
MF="$ROOT/miniforge"
echo "project root: $ROOT"
case "$ROOT" in
  "$HOME"/*) cat <<EOF

NOTE: using $ROOT on the root filesystem (765 GB free), because /data is
      root-owned. To move onto the 35 TB volume later, run once:
        sudo mkdir -p /data/$USER && sudo chown $USER:$USER /data/$USER
      then:  mv $ROOT /data/$USER/drp
      and re-run this script (it is idempotent).
EOF
  ;;
esac

echo "############ 0. GPU sanity check ############"
if ! nvidia-smi >/dev/null 2>&1; then
    echo "FATAL: nvidia-smi failed. The driver is not usable."
    echo "  Previous cause on this host: kernel module 580.159.03 vs packages 580.178.04."
    echo "  Fix with 'sudo reboot', then pin the packages:"
    echo "    sudo apt-mark hold nvidia-driver-580-server-open \\"
    echo "         nvidia-dkms-580-server-open nvidia-utils-580-server"
    exit 1
fi
nvidia-smi --query-gpu=name,memory.total,driver_version,compute_cap --format=csv

echo
echo "############ 1. Directories on /data (35 TB) ############"
mkdir -p "$ROOT"/{data/raw,data/improve,data/depmap,data/processed,results,logs,scripts,cache}
echo "$ROOT tree ready"

echo
echo "############ 2. Miniforge (conda-forge only, no license issues) ############"
if [ ! -x "$MF/bin/python" ]; then
    cd "$ROOT"
    curl -fsSL -o miniforge.sh \
        "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
    bash miniforge.sh -b -p "$MF"
    rm -f miniforge.sh
else
    echo "miniforge already present at $MF"
fi
export PATH="$MF/bin:$PATH"

echo
echo "############ 3. Python 3.12 venv ############"
if [ ! -x "$VENV/bin/python" ]; then
    "$MF/bin/python" -m venv "$VENV"
fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python -m pip install -qU pip wheel setuptools
python -V

echo
echo "############ 4. PyTorch with sm_120 support ############"
# CUDA 13.0 toolkit is installed on this host. Blackwell GB202 needs a wheel built
# with sm_120 kernels; older wheels will import fine but fail at the first kernel
# launch. We try cu130 first, then cu128, then verify properly below.
if ! python -c "import torch" 2>/dev/null; then
    python -m pip install torch --index-url https://download.pytorch.org/whl/cu130 \
        || python -m pip install torch --index-url https://download.pytorch.org/whl/cu128
fi

echo
echo "--- PyTorch / GPU verification (this is the step that matters) ---"
python - <<'PY'
import sys, torch
print("torch           :", torch.__version__)
print("built for CUDA  :", torch.version.cuda)
print("cuda available  :", torch.cuda.is_available())
if not torch.cuda.is_available():
    sys.exit("FATAL: torch cannot see the GPU")
cap = torch.cuda.get_device_capability(0)
print("device          :", torch.cuda.get_device_name(0))
print("compute cap     :", cap)
print("VRAM (GiB)      : %.1f" % (torch.cuda.get_device_properties(0).total_memory / 1024**3))
print("arch list       :", torch.cuda.get_arch_list())
print("bf16 supported  :", torch.cuda.is_bf16_supported())
if cap[0] < 12:
    print("WARN: expected sm_120 (12, 0) for Blackwell GB202; got", cap)
if not any(a.endswith("120") for a in torch.cuda.get_arch_list()):
    sys.exit("FATAL: this wheel has no sm_120 kernels. Install a newer build.")
# Real kernel launch in bf16 -- catches 'no kernel image' at the only place it shows up.
x = torch.randn(4096, 4096, device="cuda", dtype=torch.bfloat16)
y = (x @ x).float().sum().item()
print("bf16 matmul OK  :", y == y)  # False only if NaN
PY

echo
echo "############ 5. Project packages ############"
python -m pip install -q \
    "numpy>=1.26" "pandas>=2.2" "scipy>=1.13" "scikit-learn>=1.5" \
    "lightgbm>=4.5" "xgboost>=2.1" "optuna>=4.0" \
    "rdkit>=2024.3.5" "pyarrow>=17.0" "tqdm" "matplotlib" "requests"

# drevalpy is NOT installed here: it pins a numpy with no cp314 wheel and this
# venv is Python 3.14. It gets its own 3.12 env -- run 00b_eval_env.sh.
# (This was `pip install -q drevalpy && python -c 'import drevalpy'`, which
#  silently swallowed the build failure: under `set -e` a command on the left
#  of && is exempt from aborting the script, so setup 'succeeded' regardless.)
echo "--- drevalpy: installed separately by 00b_eval_env.sh, skipping here ---"

echo "--- improvelib (IMPROVE dataset loaders; optional) ---"
python -m pip install -q improvelib 2>/dev/null \
    && python -c "import improvelib; print('improvelib ok')" \
    || echo "NOTE: improvelib not on PyPI under that name -- Phase 0 uses the Zenodo archive instead (see 01_fetch_data.sh)."

echo
echo "############ 6. Nextflow (for nf-core/drugresponseeval) ############"
if ! command -v nextflow >/dev/null 2>&1 && [ ! -x "$ROOT/bin/nextflow" ]; then
    mkdir -p "$ROOT/bin"
    ( cd "$ROOT/bin" && curl -fsSL https://get.nextflow.io | bash ) \
        && echo "nextflow at $ROOT/bin/nextflow" \
        || echo "NOTE: nextflow install skipped (needs java). drevalpy CLI works without it."
fi

echo
echo "############ 7. Environment file ############"
cat > "$ROOT/env.sh" <<EOF
# source /data/drp/env.sh
export DRP_ROOT=$ROOT
export PATH="$MF/bin:$ROOT/bin:\$PATH"
source "$VENV/bin/activate"
# Keep caches off the small root filesystem
export HF_HOME="$ROOT/cache/hf"
export TORCH_HOME="$ROOT/cache/torch"
export XDG_CACHE_HOME="$ROOT/cache"
export OMP_NUM_THREADS=8          # 48 threads total; leave room for dataloading
EOF
echo "wrote $ROOT/env.sh"

echo
echo "DONE. Start every session with:  source /data/drp/env.sh"

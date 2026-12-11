#!/usr/bin/env bash
# Separate Python 3.12 environment for the DrEval harness.
#
# Why a second env: miniforge now ships Python 3.14, and drevalpy pins a numpy
# with no cp314 wheel. pip falls back to building numpy from source, and that
# build environment's setuptools calls pkgutil.ImpImporter, removed in Python
# 3.12+ -- so the install dies with:
#     AttributeError: module 'pkgutil' has no attribute 'ImpImporter'
#     ERROR: Failed to build 'numpy' when getting requirements to build wheel
# Rather than downgrade the main env (torch 2.14.1+cu130 and everything else
# works fine on 3.14), the evaluation harness gets its own interpreter. The two
# environments never need to be active at the same time: drevalpy runs the
# tree/naive baselines, 03_train_meanfx.py runs Step C on the torch env.

set -euo pipefail   # no `cmd && check` idiom here: failures must abort loudly

ROOT="${DRP_ROOT:-$HOME/drp}"
MF="$ROOT/miniforge"
EVAL_ENV="$ROOT/condaenv-eval"

echo "project root : $ROOT"
echo "eval env     : $EVAL_ENV"

if [ ! -x "$EVAL_ENV/bin/python" ]; then
    echo "### creating Python 3.12 env"
    "$MF/bin/mamba" create -y -p "$EVAL_ENV" "python=3.12" pip
else
    echo "### env already exists"
fi

PY="$EVAL_ENV/bin/python"
echo "### interpreter"
"$PY" -V

echo "### pip bootstrap"
"$PY" -m pip install -qU pip wheel setuptools

echo "### drevalpy (verbose: a failure here must be visible, not swallowed)"
"$PY" -m pip install drevalpy

echo "### verify import"
"$PY" -c "import drevalpy; print('drevalpy', getattr(drevalpy, '__version__', '?'))"

echo "### verify CLI entry point"
if [ -x "$EVAL_ENV/bin/drevalpy" ]; then
    "$EVAL_ENV/bin/drevalpy" --help 2>&1 | head -80 || true
else
    echo "no console script; falling back to module form"
    "$PY" -m drevalpy --help 2>&1 | head -80 || true
fi

cat > "$ROOT/env_eval.sh" <<EOF
# source $ROOT/env_eval.sh   -- DrEval harness only (Python 3.12)
export DRP_ROOT=$ROOT
export DRP_EVAL_ENV=$EVAL_ENV
export PATH="$EVAL_ENV/bin:\$PATH"
export XDG_CACHE_HOME="$ROOT/cache"
EOF
echo
echo "wrote $ROOT/env_eval.sh"
echo "DONE"

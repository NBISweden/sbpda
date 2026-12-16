#!/bin/sh
set -eu
APP_ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
QC_ENV=${PHENOQC_ENV:-$HOME/.venvs/phenocycler-qc}
QC_UV=$(command -v uv || true)
if [ -z "$QC_UV" ] && [ -x "$HOME/.local/bin/uv" ]; then QC_UV="$HOME/.local/bin/uv"; fi
if [ -z "$QC_UV" ]; then echo 'Install uv (https://docs.astral.sh/uv/) or use Python 3.12 + pip with requirements.lock.txt.'; exit 1; fi
export UV_CACHE_DIR=${TMPDIR:-/tmp}/phenocycler-qc-uv
"$QC_UV" venv --python 3.12 "$QC_ENV" --allow-existing
"$QC_UV" pip install --reinstall --python "$QC_ENV/bin/python" -r "$APP_ROOT/requirements.lock.txt"
echo "Ready. Run $APP_ROOT/start.command or see README.md for CLI use."

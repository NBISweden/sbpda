#!/bin/zsh
set -eu
APP_ROOT="$(cd "$(dirname "$0")" && pwd)"
QC_ENV="${PHENOQC_ENV:-$HOME/.venvs/phenocycler-qc}"
if [[ ! -x "$QC_ENV/bin/python" ]]; then
  echo "QC environment not found. Run ./setup.sh once, then start again."
  read '?Press Enter to close.'
  exit 1
fi
if ! "$QC_ENV/bin/python" -c 'import numpy,fastapi,snakemake,tifffile' >/dev/null 2>&1; then
  echo "QC environment is incomplete (temporary files may have been cleared). Run ./setup.sh to repair it."
  read '?Press Enter to close.'
  exit 1
fi
export PYTHONPATH="$APP_ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${TMPDIR:-/tmp}/phenocycler-qc-mpl"
export OPENBLAS_NUM_THREADS=2
if curl --silent --fail http://127.0.0.1:8765/api/config >/dev/null 2>&1; then
  open http://127.0.0.1:8765
  exit 0
fi
(sleep 2; open http://127.0.0.1:8765) &
echo "PhenoQC is available at http://127.0.0.1:8765"
echo "Keep this terminal open. Press Ctrl+C to stop the website."
exec "$QC_ENV/bin/python" -m phenocycler_qc.cli serve --port 8765 --root "$(dirname "$APP_ROOT")" --runs "$APP_ROOT/runs"

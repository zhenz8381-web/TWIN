#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export RSCRIPT="${RSCRIPT:-Rscript}"
PYTHON="${PYTHON:-python3}"
"$PYTHON" -c 'import pandas, numpy; print("pandas", pandas.__version__, "numpy", numpy.__version__)'
"$RSCRIPT" --vanilla -e 'for (f in list.files("R",pattern="[.]R$",full.names=TRUE)) {parse(file=f); cat("Parsed",f,"\n")}; library(data.table)'
"$PYTHON" -m unittest discover -s tests -v

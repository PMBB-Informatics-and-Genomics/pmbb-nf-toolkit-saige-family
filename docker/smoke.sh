#!/bin/sh
# Image smoke test (actions CONVENTIONS.md, Image rule): every tool and Python/R package the
# pipeline uses must load. Runs at build time and in CI without the entrypoint, as a non-root
# user, the way Singularity runs tasks.
set -eu
ps --version >/dev/null   # Nextflow task metrics
python --version
Rscript --version
plink --version
plink2 --version
bgenix -help 2>&1 | grep -q bgenix
python -c "import numpy, pandas, scipy, matplotlib, seaborn, adjustText, dominate, neat_plots; from manhattan_plot import ManhattanPlot"
Rscript -e "library(SAIGE)"
createSparseGRM.R --help >/dev/null
step1_fitNULLGLMM.R --help >/dev/null
step2_SPAtests.R --help >/dev/null
step3_LDmat.R --help >/dev/null
echo "smoke ok"

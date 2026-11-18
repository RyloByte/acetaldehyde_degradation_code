#!/usr/bin/env bash
set -euo pipefail
# Invoke from /home/ryan/Projects/PI/Clark. No original data/results are overwritten.
CLARK_R=/home/ryan/mambaforge-pypy3/envs/clark/bin/Rscript
CLARK_PY=/home/ryan/mambaforge-pypy3/envs/clark/bin/python
export OPENBLAS_NUM_THREADS=1
"$CLARK_R" revision_2026-11-16/scripts/audit_inputs.R
"$CLARK_R" revision_2026-11-16/scripts/reanalyse.R
"$CLARK_R" revision_2026-11-16/scripts/finish_figures.R
"$CLARK_PY" revision_2026-11-16/scripts/audit_picrust.py
# PICRUSt2 has a separate environment. The output directory must be new;
# preserve the completed run before intentionally starting another prediction.
if [ ! -f revision_2026-11-16/outputs/picrust2_bacterial/pathways_out/path_abun_unstrat.tsv.gz ]; then
  PATH=/home/ryan/mambaforge-pypy3/envs/picrust2/bin:$PATH picrust2_pipeline.py \
    -s revision_2026-11-16/outputs/picrust_bacterial_input.fasta \
    -i revision_2026-11-16/outputs/picrust_bacterial_input.tsv \
    -o revision_2026-11-16/outputs/picrust2_bacterial -p 4 \
    --stratified --per_sequence_contrib --max_nsti 2 --min_align 0.8 --verbose
fi
"$CLARK_PY" revision_2026-11-16/scripts/finalize_picrust.py
python revision_2026-11-16/scripts/revise_supplement.py
python revision_2026-11-16/scripts/verify_delivery.py

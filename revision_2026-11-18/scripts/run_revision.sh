#!/usr/bin/env bash
set -euo pipefail
# Incremental 18-Nov revision, using the verified bacterial matrices from 16-Nov.
# Run from /home/ryan/Projects/PI/Clark. The full original rerun is retained in revision_2026-11-16/scripts/.
CLARK_R=/home/ryan/mambaforge-pypy3/envs/clark/bin/Rscript
export OPENBLAS_NUM_THREADS=1
python revision_2026-11-18/scripts/import_ancillary.py
"$CLARK_R" revision_2026-11-18/scripts/covariate_diagnostics.R
"$CLARK_R" revision_2026-11-18/scripts/adjust_temperature_salinity.R
"$CLARK_R" revision_2026-11-18/scripts/validate_temperature_salinity.R
python revision_2026-11-18/scripts/update_temperature_documents.py
python revision_2026-11-18/scripts/revise_supplement.py
python revision_2026-11-18/scripts/update_handoff.py
python revision_2026-11-18/scripts/create_tracked_versions.py
python revision_2026-11-18/scripts/recheck_reviewer_closure.py
python revision_2026-11-18/scripts/verify_delivery.py

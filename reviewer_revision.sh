#!/usr/bin/env bash
set -euo pipefail
repo_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
workspace_dir="${CLARK_WORKSPACE:-$(dirname -- "$repo_dir")}"
stage="${1:-validate}"
case "$stage" in install|full|adjust|validate|packet) ;; *) echo 'Usage: reviewer_revision.sh {install|full|adjust|validate|packet}' >&2; exit 2;; esac
# Scientific inputs and Word source files live in the external Clark workspace.
# Install only versioned scripts, preserving every input, result and manuscript.
for revision in revision_2026-11-16 revision_2026-11-18; do
  mkdir -p "$workspace_dir/$revision/scripts"
  cp -a "$repo_dir/$revision/scripts/." "$workspace_dir/$revision/scripts/"
done
cd "$workspace_dir"
clark_r="${CLARK_R:-/home/ryan/mambaforge-pypy3/envs/clark/bin/Rscript}"
if [[ "$stage" == install ]]; then exit 0; fi
if [[ "$stage" == full ]]; then bash revision_2026-11-16/scripts/run_revision.sh; fi
if [[ "$stage" == full || "$stage" == adjust ]]; then bash revision_2026-11-18/scripts/run_revision.sh; fi
if [[ "$stage" == validate || "$stage" == full || "$stage" == adjust ]]; then
  "$clark_r" revision_2026-11-18/scripts/validate_temperature_salinity.R
  python revision_2026-11-18/scripts/verify_delivery.py
fi
if [[ "$stage" == full || "$stage" == adjust ]]; then
  python revision_2026-11-18/scripts/update_processing_docs_v4.py
fi
if [[ "$stage" == packet || "$stage" == full || "$stage" == adjust ]]; then
  # Requires the saved latest clean v3/v4 documents and verified analysis outputs.
  "$clark_r" revision_2026-11-18/scripts/restyle_figures.R
  python revision_2026-11-18/scripts/build_submission_packet.py
  python revision_2026-11-18/scripts/package_figures_tables.py
  python revision_2026-11-18/scripts/package_tables_xlsx.py
fi

#!/usr/bin/env bash
set -euo pipefail
# Run from the Clark workspace. Original sources, vetted supporting inputs,
# frozen analysis outputs and figure/table assets must already be present.
clark_r="${CLARK_R:-/home/ryan/mambaforge-pypy3/envs/clark/bin/Rscript}"
python revision_2026-12-02/scripts/targeted_updates.py
"$clark_r" revision_2026-12-02/scripts/restore_mds_ellipses.R
python revision_2026-12-02/scripts/build_submission_packet.py --originals-dir revision_2026-12-02/originals
python revision_2026-12-02/scripts/package_mds.py
python revision_2026-12-02/scripts/audit_targeted_packet.py
# PDF rendering and review ZIP creation follow visual review; see START_HERE.txt.

#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p inputs outputs
# Use the pinned database checkout; no public credentials are required if already present.
for f in layer_records.csv.gz sources.csv.gz; do
 if [[ -f "../../database/tables/$f" ]]; then cp "../../database/tables/$f" "inputs/$f"; fi
done
sha256sum -c INPUT_SHA256SUMS
# The Fricke original and corrected Batbase tables are replayed by the preceding #176 and #175 pipelines.

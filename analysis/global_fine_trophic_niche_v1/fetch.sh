#!/usr/bin/env bash
set -euo pipefail
mkdir -p inputs
curl -fLsS --max-time 180 'https://api.globalbioticinteractions.org/interaction.csv?sourceTaxon=Chiroptera&interactionType=eats&includeObservations=true&limit=1000000&field=source_taxon_name&field=source_taxon_path&field=target_taxon_name&field=target_taxon_path&field=study_title&field=study_citation&field=study_source_citation&field=latitude&field=longitude&field=source_specimen_occurrence_id&field=target_taxon_external_id' -o inputs/globi_fields.csv

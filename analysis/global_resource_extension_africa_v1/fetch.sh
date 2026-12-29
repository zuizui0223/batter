#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p inputs outputs
fetch(){ curl -fLsS --max-time 180 "$1" -o "inputs/$2"; }
N='https://raw.githubusercontent.com/gflorezm/NeoBat_Interactions/d25292d19be32a85a21c60384a3f2d818e8081de'
for f in NeoBat_Interactions_Records.csv NeoBat_Interactions_References.csv NeoBat_Interactions_Sites.csv; do fetch "$N/Data/$f" "neobat_$f"; done
fetch "$N/README.md" neobat_README.md
fetch 'https://raw.githubusercontent.com/NaturalHistoryMuseum/plant-traits/4843c22bb2fc91018d9828dcddebf067c83b1097/output/raw/ocr-traits/combined.csv' nhm_combined.csv
fetch 'https://raw.githubusercontent.com/liamkendall/pollimetry/5234bba4373342c907d393e78768e929d98617b8/data/pollimetry_dataset.rdata' pollimetry.rdata
fetch 'https://raw.githubusercontent.com/liamkendall/pollimetry/5234bba4373342c907d393e78768e929d98617b8/R/pollimetry_dataset.R' pollimetry_readme.R
for f in arthropodtraits carabids heteroptera_raw; do fetch "https://raw.githubusercontent.com/ecologicaltraitdata/traitdataform/a1a0b4656a404bddcd229ee2d42d430908be9d94/data/$f.rda" "$f.rda"; done
fetch 'https://raw.githubusercontent.com/BiologicalRecordsCentre/Odonata_traits/2e600112d98c7dcc4cdc6617eb5777049ff6be95/Data/Odonata_traits_single.csv' odonata.csv
sha256sum -c INPUT_SHA256SUMS

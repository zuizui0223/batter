#!/usr/bin/env bash
set -euo pipefail
mkdir -p inputs
curl -fLsS --max-time 120 'https://ipt.biodiversity.be/archive.do?r=arthropod-trait-dataset' -o inputs/logghe.zip
for f in Plants.txt Interactions.txt Vertebrates.txt; do
 curl -fLsS --max-time 90 "https://raw.githubusercontent.com/globalbioticinteractions/neofrugivory/b4e55458ffb157f13f653536f31c72fa7ad3f0d4/$f" -o "inputs/neo_$f"
done
curl -fLsS --max-time 180 'https://raw.githubusercontent.com/globalbioticinteractions/fricke2020/a104a34d91a6267efdc0660ff45ca7783cfc8b20/net.long0.tsv' -o inputs/fricke_net.long0.tsv
curl -fLsS --max-time 90 'https://raw.githubusercontent.com/zuizui0223/batter/cdedeb4c0d3711fc0eb55c44f03f20edffa3c466/analysis/prey_functional_niche_v1/animaltraits_arthropod_mass.csv.gz' -o inputs/animaltraits_arthropod_mass.csv.gz
curl -fLsS --max-time 90 'https://raw.githubusercontent.com/EmilHvitfeldt/palmtrees/22abd8de64ac8a96edb7413b9a515499b35a0e85/data-raw/PalmTraits_1.0.txt' -o inputs/PalmTraits_1.0.txt
sha256sum -c INPUT_SHA256SUMS

#!/bin/bash
# Optional refresh from pinned project branches and archives. Run inside this analysis directory.
set -eu
mkdir -p inputs
r=https://raw.githubusercontent.com/zuizui0223/batter
b=$r/6a4f4a54138023bfea0e586d112f09fc2937493a
get(){ curl -fsSL --retry 2 "$1" -o "inputs/$2"; }
for f in species traits species_names; do get "$b/database/tables/$f.csv.gz" "$f.csv.gz"; done
for f in cells3d lists species; do get "$b/analysis/map3d_check/$f.csv.gz" "geo$f.csv.gz"; done
for f in bio11 bio12 bio7; do get "https://raw.githubusercontent.com/cran/biomod2/3.5.1/inst/external/bioclim/current/$f.gri" "$f.gri"; done
get "$b/analysis/tools_two_niches_v1/results/species.csv" tools.csv
get "$b/analysis/macro_vertical_food_v1/results/bats_only_species_added.csv" food.csv
get "$b/analysis/voice_open_v1/results/all_rows.csv" above.csv
get "$b/analysis/new_sources_v1/inputs/keys.csv" keys.csv
get "$b/analysis/complete_v1/inputs/surveys.csv" all.csv
grep -E '^(landscape_id|Nouragues),' inputs/all.csv >inputs/nou.csv
get "$r/fa8acbec5cccfd2546051e9ec82ecfbbae9ec627/analysis/global_functional_niche_atlas_v1/outputs/global_species_matrix.csv.gz" atlas.csv.gz
for f in vegetation capture_records acoustic_records; do get "$r/a6e191b44c968157c43f669aeed5ebb6b294f17e/analysis/global_vegetation_niche_v1/$f.csv" "$f.csv"; done
get https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip p.zip
echo '6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01  inputs/p.zip' | sha256sum -c -
python prepare.py
python trees.py inputs/p.zip

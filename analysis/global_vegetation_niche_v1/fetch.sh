#!/bin/bash
set -eu
base=https://raw.githubusercontent.com/zuizui0223/batter/fa8acbec5cccfd2546051e9ec82ecfbbae9ec627/analysis/global_functional_niche_atlas_v1/outputs
curl -fsSL "$base/global_species_matrix.csv.gz" -o atlas.csv.gz
curl -fsSL "$base/phylo_cor.npz" -o phylo.npz
cp ../forest31_stage_v11/community.csv .
sha256sum -c INPUTS
if [ "${1:-}" = grid ]; then
 mkdir -p tiles era
 curl -fsSL https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip -o p.zip
 curl -fsSL https://opentopography.s3.sdsc.edu/raster/GEDI_L3/GEDI_L3_vh/GEDI03_rh100_mean_2019108_2022019_002_03_EPSG4326.tif -o height.tif
 curl -fsSL https://geodata.ucdavis.edu/geodata/landcover/30s/ -o lc
 python trees.py
 python era.py
 sha256sum -c RASTERS
 python grid.py ranges trees height lai
 python merge.py
fi

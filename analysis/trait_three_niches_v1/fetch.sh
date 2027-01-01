#!/bin/sh
# WorldClim (3 degree, global) as bundled with the R package biomod2 3.5.1; not redistributed here
mkdir -p inputs && cd inputs && for b in bio3 bio4 bio7 bio11 bio12; do for e in grd gri; do curl -sfLO https://raw.githubusercontent.com/cran/biomod2/3.5.1/inst/external/bioclim/current/$b.$e; done; done; sha256sum -c ../climate_sha256.txt

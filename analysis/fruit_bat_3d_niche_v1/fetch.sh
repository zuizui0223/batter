#!/bin/sh
# WorldClim 1 (0.5 degree, the Americas) as bundled with the R package dismo; not redistributed here
mkdir -p inputs && cd inputs && for b in bio1 bio5 bio6 bio7 bio12 bio16 bio17; do for e in grd gri; do curl -sfLO https://raw.githubusercontent.com/rspatial/dismo/master/inst/ex/$b.$e; done; done; sha256sum -c ../climate_sha256.txt

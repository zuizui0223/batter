# Held-forest donor intensity × vertical functional transfer: decision 2026-12-20

Status: completed; primary simple donor intensity hypothesis NOT supported; conditional ridge donor model is a secondary partial improvement, not a validated complete 3D SDM. 
Run: https://github.com/zuizui0223/batter/actions/runs/50627036215; job 156217174222; immutable head 432dd8d60bfc374b52e4d7870f7114ac57a04408.
Artifact 17366681559, sha256:89e87583a5c4a3d2e94067691e4b089bdcb4c8561ff6919a69afcacc04fa2689, 1,950,846 bytes. Inputs all four hashes verified. Initial run 50626895110 failed only on coverage checksum: API local export had one trailing blank line not in the Git blob; exact Git bytes checked and workflow checksum corrected, no analysis change. Local and Actions agree at printed precision.

Decision: full archive 15 forests, 17 panels, 238 taxon-panel records, 9019 captures; wing functional domain 14 forests, 16 panels, 170 records, 7673 captures. Main donor = centered log effort-standardized intensity, forest-balanced; no positive gain over uniform for layer TV or pooled TV. Conditional ridge donor-choice secondary model improves layer TV 0.41581→0.39800 (11/15; mean gain 0.01781, descriptive paired forest bootstrap -0.01371 to 0.04754); all four sensitivity settings positive mean, verified-zero 0.39727→0.35750 (12/15, bootstrap 0.00555 to 0.07505). H support only 6 forests; H 0.41828→donor-choice 0.37157, CI crosses zero. Wing centroid gap error improves 0.20013→0.17914 but F worsens 0.05966→0.06377; wing gap not robust to >=10 captures or >=2 donor histories. At simple donor weights, blend vs history improves wing F error 0.08813→0.07473 and centroid gap 0.35939→0.30742 (both 10/14; descriptive bootstrap positive); both effects vanish when only taxa with >=2 donor forests are included. This supports a limited vertical allocation regularization signal, not validation of all functional metrics. Report negative results, no selective replacement of primary. All data are conditional on observed roster, eligible capture rows, and relative efforts, not complete local species presence or actual abundance corrected for detection. Archived forests reused from prior work, not newly prospective. Two strata, not continuous voxel 3D. Fixed H only comparison, not independently refit. 
Next candidate: conditional donor choice + forest environmental covariates, jointly regularized and nested within forest folds; compare against frozen donor-choice, uniform, H with withheld forest composition and vertical allocation. No tuning on existing test outcomes; seek independent new forests.

## Exact rounded output from successful Actions run
```
SUPPORT
                       forests  panels  rows  captures  history  donors2
domain    axis                                                          
H_matched AR                 5       7    50      1798       50       47
          PF                 5       7    50      1798       50       47
          composition        6       8    78      2673       78       73
          wing               6       8    61      2187       61       57
archive   AR                12      14   116      6509      111       95
          PF                12      14   116      6509      111       95
          composition       15      17   238      9019      201      165
          wing              14      16   170      7673      154      126
MAIN
   domain        axis        weight  forests      TV  pooled_TV  F_error  gap_error  raoU_error  raoL_error
H_matched          AR             H        5 0.43744    0.36522  0.10069    0.24785     0.51539     0.31327
H_matched          AR         donor        5 0.42423    0.42254  0.10151    0.20287     0.36815     0.25394
H_matched          AR  donor_choice        5 0.38250    0.35493  0.10515    0.21853     0.38444     0.22906
H_matched          AR  donor_shrink        5 0.41037    0.39932  0.10425    0.21011     0.40135     0.23807
H_matched          AR oracle_weight        5 0.21195    0.00000  0.08963    0.23472     0.07001     0.08243
H_matched          AR       uniform        5 0.43110    0.36759  0.10164    0.24614     0.53319     0.33983
H_matched          PF             H        5 0.43744    0.36522  0.11931    0.32531     0.43943     0.29108
H_matched          PF         donor        5 0.42423    0.42254  0.11672    0.28615     0.36541     0.30786
H_matched          PF  donor_choice        5 0.38250    0.35493  0.11934    0.29878     0.35087     0.24580
H_matched          PF  donor_shrink        5 0.41037    0.39932  0.11970    0.30199     0.33922     0.25048
H_matched          PF oracle_weight        5 0.21195    0.00000  0.11124    0.29016     0.12553     0.18784
H_matched          PF       uniform        5 0.43110    0.36759  0.12000    0.32261     0.44112     0.30478
H_matched composition             H        6 0.41828    0.35579      NaN        NaN         NaN         NaN
H_matched composition         donor        6 0.40422    0.35771      NaN        NaN         NaN         NaN
H_matched composition  donor_choice        6 0.37157    0.31478      NaN        NaN         NaN         NaN
H_matched composition  donor_shrink        6 0.39250    0.34130      NaN        NaN         NaN         NaN
H_matched composition oracle_weight        6 0.18545    0.00000      NaN        NaN         NaN         NaN
H_matched composition       uniform        6 0.40634    0.33862      NaN        NaN         NaN         NaN
H_matched        wing             H        6 0.40345    0.34598  0.17777    0.17735     0.20959     0.15747
H_matched        wing         donor        6 0.39680    0.36834  0.18778    0.21201     0.13605     0.09727
H_matched        wing  donor_choice        6 0.36050    0.31523  0.17906    0.18244     0.14248     0.09728
H_matched        wing  donor_shrink        6 0.38238    0.35046  0.18513    0.20085     0.14216     0.09655
H_matched        wing oracle_weight        6 0.19722    0.00000  0.18007    0.18369     0.07877     0.03053
H_matched        wing       uniform        6 0.40858    0.35093  0.17532    0.17404     0.21065     0.15467
  archive          AR         donor       12 0.44817    0.40739  0.10313    0.40251     0.72594     0.51531
  archive          AR  donor_choice       12 0.41752    0.38094  0.09655    0.26620     0.48096     0.17922
  archive          AR  donor_shrink       12 0.42627    0.38812  0.09773    0.33190     0.72281     0.27193
  archive          AR oracle_weight       12 0.17759    0.00000  0.07908    0.16578     0.11112     0.08139
  archive          AR       uniform       12 0.45017    0.43177  0.09335    0.26625     0.52774     0.23381
  archive          PF         donor       12 0.44817    0.40739  0.16354    0.46586     0.59942     0.42586
  archive          PF  donor_choice       12 0.41752    0.38094  0.13749    0.35997     0.47935     0.27747
  archive          PF  donor_shrink       12 0.42627    0.38812  0.15217    0.41854     0.58100     0.31623
  archive          PF oracle_weight       12 0.17759    0.00000  0.11007    0.24753     0.19082     0.13725
  archive          PF       uniform       12 0.45017    0.43177  0.13612    0.36916     0.58174     0.33133
  archive composition         donor       15 0.41959    0.37131      NaN        NaN         NaN         NaN
  archive composition  donor_choice       15 0.39800    0.34332      NaN        NaN         NaN         NaN
  archive composition  donor_shrink       15 0.40506    0.35023      NaN        NaN         NaN         NaN
  archive composition oracle_weight       15 0.17700    0.00000      NaN        NaN         NaN         NaN
  archive composition       uniform       15 0.41581    0.36565      NaN        NaN         NaN         NaN
  archive        wing         donor       14 0.43624    0.38985  0.07473    0.30742     0.82650     0.61919
  archive        wing  donor_choice       14 0.41120    0.35564  0.06377    0.17914     0.71876     0.37007
  archive        wing  donor_shrink       14 0.41962    0.36866  0.06566    0.24221     0.87372     0.40849
  archive        wing oracle_weight       14 0.17775    0.00000  0.04987    0.08341     0.19093     0.14811
  archive        wing       uniform       14 0.42224    0.36985  0.05966    0.20013     0.81197     0.40180
COMPARISONS
scenario    domain        axis    metric                 base                alt  forests  base_loss  alt_loss     gain  wins  delete_min  bootstrap_lo  bootstrap_hi
    main H_matched          AR   F_error        uniform:blend        donor:blend        5    0.10164   0.10151  0.00012     2    -0.00772      -0.01290       0.01589
    main H_matched          AR   F_error        uniform:blend donor_shrink:blend        5    0.10164   0.10425 -0.00261     2    -0.00707      -0.01138       0.00686
    main H_matched          AR   F_error        uniform:blend donor_choice:blend        5    0.10164   0.10515 -0.00351     1    -0.00779      -0.01341       0.00682
    main H_matched          AR   F_error  donor_choice:common donor_choice:blend        5    0.09461   0.10515 -0.01054     2    -0.02590      -0.04293       0.02288
    main H_matched          AR   F_error donor_choice:history donor_choice:blend        5    0.10799   0.10515  0.00284     3    -0.00223      -0.01763       0.01898
    main H_matched          AR   F_error        donor:history        donor:blend        5    0.09899   0.10151 -0.00252     3    -0.00861      -0.03429       0.01851
    main H_matched          AR   F_error              H:blend        donor:blend        5    0.10069   0.10151 -0.00082     2    -0.00792      -0.01508       0.01415
    main H_matched          AR   F_error              H:blend donor_shrink:blend        5    0.10069   0.10425 -0.00356     2    -0.00728      -0.01323       0.00611
    main H_matched          AR   F_error              H:blend donor_choice:blend        5    0.10069   0.10515 -0.00446     1    -0.01001      -0.01559       0.00826
    main H_matched          AR gap_error        uniform:blend        donor:blend        5    0.24614   0.20287  0.04328     5     0.03015       0.01645       0.07303
    main H_matched          AR gap_error        uniform:blend donor_shrink:blend        5    0.24614   0.21011  0.03603     4     0.02393       0.00663       0.06446
    main H_matched          AR gap_error        uniform:blend donor_choice:blend        5    0.24614   0.21853  0.02761     4     0.01720      -0.00074       0.05595
    main H_matched          AR gap_error  donor_choice:common donor_choice:blend        5    0.21086   0.21853 -0.00768     1    -0.09045      -0.13486       0.16095
    main H_matched          AR gap_error donor_choice:history donor_choice:blend        5    0.23606   0.21853  0.01752     4     0.01100      -0.01925       0.03930
    main H_matched          AR gap_error        donor:history        donor:blend        5    0.25372   0.20287  0.05086     5     0.02941       0.02305       0.09440
    main H_matched          AR gap_error              H:blend        donor:blend        5    0.24785   0.20287  0.04498     5     0.03018       0.01640       0.07664
    main H_matched          AR gap_error              H:blend donor_shrink:blend        5    0.24785   0.21011  0.03774     4     0.02397       0.00918       0.06767
    main H_matched          AR gap_error              H:blend donor_choice:blend        5    0.24785   0.21853  0.02931     3     0.01543      -0.00779       0.06642
    main H_matched          PF   F_error        uniform:blend        donor:blend        5    0.12000   0.11672  0.00329     2    -0.00297      -0.00602       0.01585
    main H_matched          PF   F_error        uniform:blend donor_shrink:blend        5    0.12000   0.11970  0.00030     2    -0.00192      -0.00437       0.00516
    main H_matched          PF   F_error        uniform:blend donor_choice:blend        5    0.12000   0.11934  0.00067     3    -0.00115      -0.00426       0.00560
    main H_matched          PF   F_error  donor_choice:common donor_choice:blend        5    0.13440   0.11934  0.01507     2    -0.00279      -0.00526       0.05141
    main H_matched          PF   F_error donor_choice:history donor_choice:blend        5    0.10977   0.11934 -0.00957     3    -0.02051      -0.04920       0.02052
    main H_matched          PF   F_error        donor:history        donor:blend        5    0.10332   0.11672 -0.01340     4    -0.03018      -0.07439       0.03266
    main H_matched          PF   F_error              H:blend        donor:blend        5    0.11931   0.11672  0.00259     3    -0.00239      -0.00549       0.01265
    main H_matched          PF   F_error              H:blend donor_shrink:blend        5    0.11931   0.11970 -0.00040     3    -0.00136      -0.00450       0.00306
    main H_matched          PF   F_error              H:blend donor_choice:blend        5    0.11931   0.11934 -0.00003     3    -0.00258      -0.00785       0.00690
    main H_matched          PF gap_error        uniform:blend        donor:blend        5    0.32261   0.28615  0.03646     4     0.02231      -0.00693       0.07922
    main H_matched          PF gap_error        uniform:blend donor_shrink:blend        5    0.32261   0.30199  0.02063     4     0.00669      -0.00566       0.04958
    main H_matched          PF gap_error        uniform:blend donor_choice:blend        5    0.32261   0.29878  0.02384     4     0.01509      -0.01241       0.04872
    main H_matched          PF gap_error  donor_choice:common donor_choice:blend        5    0.33901   0.29878  0.04023     2    -0.07005      -0.14655       0.28185
    main H_matched          PF gap_error donor_choice:history donor_choice:blend        5    0.29311   0.29878 -0.00566     4    -0.03559      -0.10350       0.07385
    main H_matched          PF gap_error        donor:history        donor:blend        5    0.27121   0.28615 -0.01494     4    -0.05612      -0.14957       0.09404
    main H_matched          PF gap_error              H:blend        donor:blend        5    0.32531   0.28615  0.03916     4     0.02641       0.00105       0.07448
    main H_matched          PF gap_error              H:blend donor_shrink:blend        5    0.32531   0.30199  0.02332     3     0.00883      -0.00535       0.05363
    main H_matched          PF gap_error              H:blend donor_choice:blend        5    0.32531   0.29878  0.02653     4     0.01722      -0.02001       0.05699
    main H_matched composition        TV        uniform:blend        donor:blend        6    0.40634   0.40422  0.00212     4    -0.00958      -0.04143       0.04290
    main H_matched composition        TV        uniform:blend donor_shrink:blend        6    0.40634   0.39250  0.01384     4     0.00090      -0.02954       0.05524
    main H_matched composition        TV        uniform:blend donor_choice:blend        6    0.40634   0.37157  0.03476     4     0.01846      -0.02524       0.08705
    main H_matched composition        TV  donor_choice:common donor_choice:blend        6    0.38632   0.37157  0.01475     4    -0.00245      -0.01242       0.05069
    main H_matched composition        TV donor_choice:history donor_choice:blend        6    0.37413   0.37157  0.00256     4     0.00071      -0.00161       0.00676
    main H_matched composition        TV        donor:history        donor:blend        6    0.40351   0.40422 -0.00071     3    -0.00259      -0.00449       0.00372
    main H_matched composition        TV              H:blend        donor:blend        6    0.41828   0.40422  0.01406     4     0.00252      -0.02164       0.04773
    main H_matched composition        TV              H:blend donor_shrink:blend        6    0.41828   0.39250  0.02578     4     0.01165      -0.01123       0.06280
    main H_matched composition        TV              H:blend donor_choice:blend        6    0.41828   0.37157  0.04671     4     0.02921      -0.00720       0.09820
    main H_matched composition pooled_TV        uniform:blend        donor:blend        6    0.33862   0.35771 -0.01909     3    -0.03948      -0.08731       0.04325
    main H_matched composition pooled_TV        uniform:blend donor_shrink:blend        6    0.33862   0.34130 -0.00268     3    -0.02103      -0.06726       0.06087
    main H_matched composition pooled_TV        uniform:blend donor_choice:blend        6    0.33862   0.31478  0.02384     4     0.00394      -0.04733       0.09024
    main H_matched composition pooled_TV  donor_choice:common donor_choice:blend        6    0.31478   0.31478  0.00000     0     0.00000       0.00000       0.00000
    main H_matched composition pooled_TV donor_choice:history donor_choice:blend        6    0.31478   0.31478  0.00000     0     0.00000       0.00000       0.00000
    main H_matched composition pooled_TV        donor:history        donor:blend        6    0.35771   0.35771  0.00000     0     0.00000       0.00000       0.00000
    main H_matched composition pooled_TV              H:blend        donor:blend        6    0.35579   0.35771 -0.00192     3    -0.01823      -0.05893       0.05266
    main H_matched composition pooled_TV              H:blend donor_shrink:blend        6    0.35579   0.34130  0.01449     4    -0.00358      -0.04035       0.06816
    main H_matched composition pooled_TV              H:blend donor_choice:blend        6    0.35579   0.31478  0.04101     4     0.02139      -0.02297       0.10264
    main H_matched        wing   F_error        uniform:blend        donor:blend        6    0.17532   0.18778 -0.01246     2    -0.02052      -0.03622       0.00859
    main H_matched        wing   F_error        uniform:blend donor_shrink:blend        6    0.17532   0.18513 -0.00980     3    -0.01596      -0.03063       0.00874
    main H_matched        wing   F_error        uniform:blend donor_choice:blend        6    0.17532   0.17906 -0.00373     3    -0.00733      -0.02143       0.01103
    main H_matched        wing   F_error  donor_choice:common donor_choice:blend        6    0.21414   0.17906  0.03509     4     0.01562      -0.01465       0.08416
    main H_matched        wing   F_error donor_choice:history donor_choice:blend        6    0.18507   0.17906  0.00602     4    -0.00500      -0.01823       0.03142
    main H_matched        wing   F_error        donor:history        donor:blend        6    0.20033   0.18778  0.01255     4    -0.00355      -0.01671       0.04715
    main H_matched        wing   F_error              H:blend        donor:blend        6    0.17777   0.18778 -0.01000     3    -0.01706      -0.03352       0.01005
    main H_matched        wing   F_error              H:blend donor_shrink:blend        6    0.17777   0.18513 -0.00735     3    -0.01250      -0.02855       0.01073
    main H_matched        wing   F_error              H:blend donor_choice:blend        6    0.17777   0.17906 -0.00128     4    -0.00575      -0.01871       0.01391
    main H_matched        wing gap_error        uniform:blend        donor:blend        6    0.17404   0.21201 -0.03797     2    -0.05209      -0.09785       0.00905
    main H_matched        wing gap_error        uniform:blend donor_shrink:blend        6    0.17404   0.20085 -0.02681     3    -0.03781      -0.08377       0.01572
    main H_matched        wing gap_error        uniform:blend donor_choice:blend        6    0.17404   0.18244 -0.00840     4    -0.01932      -0.05343       0.02866
    main H_matched        wing gap_error  donor_choice:common donor_choice:blend        6    0.26505   0.18244  0.08261     3     0.04783      -0.01213       0.18080
    main H_matched        wing gap_error donor_choice:history donor_choice:blend        6    0.18874   0.18244  0.00630     4    -0.00848      -0.02491       0.03920
    main H_matched        wing gap_error        donor:history        donor:blend        6    0.22597   0.21201  0.01396     4    -0.00748      -0.02353       0.06153
    main H_matched        wing gap_error              H:blend        donor:blend        6    0.17735   0.21201 -0.03465     3    -0.04542      -0.09045       0.00744
    main H_matched        wing gap_error              H:blend donor_shrink:blend        6    0.17735   0.20085 -0.02350     4    -0.03385      -0.07578       0.01461
    main H_matched        wing gap_error              H:blend donor_choice:blend        6    0.17735   0.18244 -0.00509     4    -0.01689      -0.04743       0.02940
    main   archive          AR   F_error        uniform:blend        donor:blend       12    0.09335   0.10313 -0.00977     3    -0.01917      -0.04052       0.01837
    main   archive          AR   F_error        uniform:blend donor_shrink:blend       12    0.09335   0.09773 -0.00438     3    -0.01133      -0.02072       0.01384
    main   archive          AR   F_error        uniform:blend donor_choice:blend       12    0.09335   0.09655 -0.00320     4    -0.00595      -0.01112       0.00544
    main   archive          AR   F_error  donor_choice:common donor_choice:blend       12    0.11618   0.09655  0.01963     8     0.01166      -0.01068       0.04916
    main   archive          AR   F_error donor_choice:history donor_choice:blend       12    0.10309   0.09655  0.00654     7     0.00192      -0.00507       0.01969
    main   archive          AR   F_error        donor:history        donor:blend       12    0.11575   0.10313  0.01263     7     0.00884      -0.00548       0.02951
    main   archive          AR gap_error        uniform:blend        donor:blend       12    0.26625   0.40251 -0.13626     5    -0.15777      -0.31041      -0.00035
    main   archive          AR gap_error        uniform:blend donor_shrink:blend       12    0.26625   0.33190 -0.06564     5    -0.07688      -0.14307      -0.00122
    main   archive          AR gap_error        uniform:blend donor_choice:blend       12    0.26625   0.26620  0.00005     5    -0.01260      -0.02640       0.03143
    main   archive          AR gap_error  donor_choice:common donor_choice:blend       12    0.33343   0.26620  0.06723     6     0.02094      -0.09303       0.22413
    main   archive          AR gap_error donor_choice:history donor_choice:blend       12    0.28182   0.26620  0.01562     9     0.00831      -0.01035       0.04040
    main   archive          AR gap_error        donor:history        donor:blend       12    0.46089   0.40251  0.05838    11     0.04749       0.02553       0.09527
    main   archive          PF   F_error        uniform:blend        donor:blend       12    0.13612   0.16354 -0.02742     3    -0.03257      -0.06129      -0.00016
    main   archive          PF   F_error        uniform:blend donor_shrink:blend       12    0.13612   0.15217 -0.01605     3    -0.01869      -0.03410      -0.00165
    main   archive          PF   F_error        uniform:blend donor_choice:blend       12    0.13612   0.13749 -0.00137     6    -0.00400      -0.00777       0.00561
    main   archive          PF   F_error  donor_choice:common donor_choice:blend       12    0.13585   0.13749 -0.00164     5    -0.00828      -0.02691       0.02397
    main   archive          PF   F_error donor_choice:history donor_choice:blend       12    0.13737   0.13749 -0.00012     8    -0.00208      -0.01422       0.01131
    main   archive          PF   F_error        donor:history        donor:blend       12    0.16700   0.16354  0.00346     9    -0.00091      -0.02082       0.02334
    main   archive          PF gap_error        uniform:blend        donor:blend       12    0.36916   0.46586 -0.09671     6    -0.11687      -0.23942       0.01935
    main   archive          PF gap_error        uniform:blend donor_shrink:blend       12    0.36916   0.41854 -0.04939     6    -0.06015      -0.11938       0.00934
    main   archive          PF gap_error        uniform:blend donor_choice:blend       12    0.36916   0.35997  0.00919     8    -0.00367      -0.01922       0.04247
    main   archive          PF gap_error  donor_choice:common donor_choice:blend       12    0.33893   0.35997 -0.02103     4    -0.06594      -0.16531       0.13035
    main   archive          PF gap_error donor_choice:history donor_choice:blend       12    0.37118   0.35997  0.01122    10     0.00358      -0.03113       0.04485
    main   archive          PF gap_error        donor:history        donor:blend       12    0.49152   0.46586  0.02565    10     0.01546      -0.03848       0.07789
    main   archive composition        TV        uniform:blend        donor:blend       15    0.41581   0.41959 -0.00378     7    -0.01286      -0.04523       0.03739
    main   archive composition        TV        uniform:blend donor_shrink:blend       15    0.41581   0.40506  0.01075     9     0.00506      -0.01827       0.03872
    main   archive composition        TV        uniform:blend donor_choice:blend       15    0.41581   0.39800  0.01781    11     0.01015      -0.01371       0.04754
    main   archive composition        TV  donor_choice:common donor_choice:blend       15    0.40982   0.39800  0.01182     9     0.00670      -0.00068       0.02648
    main   archive composition        TV donor_choice:history donor_choice:blend       15    0.39713   0.39800 -0.00087     8    -0.00150      -0.00488       0.00215
    main   archive composition        TV        donor:history        donor:blend       15    0.41815   0.41959 -0.00144     4    -0.00276      -0.00598       0.00285
    main   archive composition pooled_TV        uniform:blend        donor:blend       15    0.36565   0.37131 -0.00566     8    -0.01672      -0.05443       0.04192
    main   archive composition pooled_TV        uniform:blend donor_shrink:blend       15    0.36565   0.35023  0.01543     9     0.00681      -0.01708       0.04832
    main   archive composition pooled_TV        uniform:blend donor_choice:blend       15    0.36565   0.34332  0.02234    10     0.01153      -0.01204       0.05764
    main   archive composition pooled_TV  donor_choice:common donor_choice:blend       15    0.34332   0.34332  0.00000     0     0.00000       0.00000       0.00000
    main   archive composition pooled_TV donor_choice:history donor_choice:blend       15    0.34332   0.34332  0.00000     0     0.00000       0.00000       0.00000
    main   archive composition pooled_TV        donor:history        donor:blend       15    0.37131   0.37131  0.00000     0     0.00000       0.00000       0.00000
    main   archive        wing   F_error        uniform:blend        donor:blend       14    0.05966   0.07473 -0.01507     5    -0.01784      -0.03042      -0.00209
    main   archive        wing   F_error        uniform:blend donor_shrink:blend       14    0.05966   0.06566 -0.00600     4    -0.00971      -0.01600       0.00455
    main   archive        wing   F_error        uniform:blend donor_choice:blend       14    0.05966   0.06377 -0.00411     4    -0.00665      -0.01126       0.00354
    main   archive        wing   F_error  donor_choice:common donor_choice:blend       14    0.09616   0.06377  0.03239    10     0.02557       0.00156       0.06371
    main   archive        wing   F_error donor_choice:history donor_choice:blend       14    0.06510   0.06377  0.00133     8    -0.00110      -0.00912       0.01136
    main   archive        wing   F_error        donor:history        donor:blend       14    0.08813   0.07473  0.01340    10     0.01046       0.00371       0.02369
    main   archive        wing gap_error        uniform:blend        donor:blend       14    0.20013   0.30742 -0.10729     5    -0.12533      -0.24066       0.00235
    main   archive        wing gap_error        uniform:blend donor_shrink:blend       14    0.20013   0.24221 -0.04208     6    -0.05347      -0.11315       0.01756
    main   archive        wing gap_error        uniform:blend donor_choice:blend       14    0.20013   0.17914  0.02099    10     0.00979      -0.01391       0.05603
    main   archive        wing gap_error  donor_choice:common donor_choice:blend       14    0.28996   0.17914  0.11082    11     0.07367      -0.01674       0.23246
    main   archive        wing gap_error donor_choice:history donor_choice:blend       14    0.20204   0.17914  0.02291    10     0.00290      -0.01746       0.07057
    main   archive        wing gap_error        donor:history        donor:blend       14    0.35939   0.30742  0.05197    10     0.03606       0.01472       0.09676
SENSITIVITY
     scenario    domain        axis    metric          base                alt  forests  base_loss  alt_loss     gain  wins  delete_min  bootstrap_lo  bootstrap_hi
 five_species H_matched composition        TV uniform:blend        donor:blend        6    0.40634   0.40422  0.00212     4    -0.00958      -0.04143       0.04290
 five_species H_matched composition        TV uniform:blend donor_shrink:blend        6    0.40634   0.39250  0.01384     4     0.00090      -0.02954       0.05524
 five_species H_matched composition        TV uniform:blend donor_choice:blend        6    0.40634   0.37157  0.03476     4     0.01846      -0.02524       0.08705
 five_species H_matched composition pooled_TV uniform:blend        donor:blend        6    0.33862   0.35771 -0.01909     3    -0.03948      -0.08731       0.04325
 five_species H_matched composition pooled_TV uniform:blend donor_shrink:blend        6    0.33862   0.34130 -0.00268     3    -0.02103      -0.06726       0.06087
 five_species H_matched composition pooled_TV uniform:blend donor_choice:blend        6    0.33862   0.31478  0.02384     4     0.00394      -0.04733       0.09024
 five_species H_matched        wing   F_error uniform:blend        donor:blend        4    0.06337   0.07357 -0.01020     1    -0.01464      -0.02436       0.00014
 five_species H_matched        wing   F_error uniform:blend donor_shrink:blend        4    0.06337   0.06916 -0.00579     2    -0.01060      -0.01803       0.00583
 five_species H_matched        wing   F_error uniform:blend donor_choice:blend        4    0.06337   0.06240  0.00097     2    -0.00345      -0.01265       0.01340
 five_species H_matched        wing gap_error uniform:blend        donor:blend        4    0.10778   0.12869 -0.02091     1    -0.03062      -0.05608       0.00273
 five_species H_matched        wing gap_error uniform:blend donor_shrink:blend        4    0.10778   0.11496 -0.00718     2    -0.01643      -0.03588       0.01450
 five_species H_matched        wing gap_error uniform:blend donor_choice:blend        4    0.10778   0.09928  0.00850     3    -0.00407      -0.02594       0.03608
 five_species   archive composition        TV uniform:blend        donor:blend       13    0.43610   0.44508 -0.00898     6    -0.02001      -0.05494       0.03683
 five_species   archive composition        TV uniform:blend donor_shrink:blend       13    0.43610   0.42949  0.00661     7    -0.00037      -0.02502       0.03796
 five_species   archive composition        TV uniform:blend donor_choice:blend       13    0.43610   0.42095  0.01514     9     0.00598      -0.02025       0.05025
 five_species   archive composition pooled_TV uniform:blend        donor:blend       13    0.38458   0.39287 -0.00829     6    -0.02141      -0.06394       0.04652
 five_species   archive composition pooled_TV uniform:blend donor_shrink:blend       13    0.38458   0.36997  0.01462     7     0.00449      -0.02224       0.05243
 five_species   archive composition pooled_TV uniform:blend donor_choice:blend       13    0.38458   0.35749  0.02709     9     0.01487      -0.01086       0.06744
 five_species   archive        wing   F_error uniform:blend        donor:blend       10    0.07204   0.09441 -0.02237     3    -0.02597      -0.04143      -0.00578
 five_species   archive        wing   F_error uniform:blend donor_shrink:blend       10    0.07204   0.08182 -0.00978     2    -0.01557      -0.02245       0.00476
 five_species   archive        wing   F_error uniform:blend donor_choice:blend       10    0.07204   0.07820 -0.00616     3    -0.01005      -0.01529       0.00439
 five_species   archive        wing gap_error uniform:blend        donor:blend       10    0.25172   0.41120 -0.15947     3    -0.18789      -0.33539      -0.01102
 five_species   archive        wing gap_error uniform:blend donor_shrink:blend       10    0.25172   0.31999 -0.06827     4    -0.08433      -0.16215       0.00864
 five_species   archive        wing gap_error uniform:blend donor_choice:blend       10    0.25172   0.22819  0.02353     7     0.00762      -0.02567       0.07035
          ten H_matched composition        TV uniform:blend        donor:blend        6    0.33479   0.31285  0.02194     3     0.00064      -0.02800       0.07579
          ten H_matched composition        TV uniform:blend donor_shrink:blend        6    0.33479   0.31371  0.02108     3     0.00205      -0.02361       0.06719
          ten H_matched composition        TV uniform:blend donor_choice:blend        6    0.33479   0.30020  0.03459     3     0.01323      -0.01509       0.08561
          ten H_matched composition pooled_TV uniform:blend        donor:blend        6    0.26142   0.25938  0.00204     3    -0.01726      -0.06495       0.06428
          ten H_matched composition pooled_TV uniform:blend donor_shrink:blend        6    0.26142   0.25506  0.00636     3    -0.01009      -0.05099       0.05717
          ten H_matched composition pooled_TV uniform:blend donor_choice:blend        6    0.26142   0.23576  0.02566     3     0.00365      -0.03360       0.08491
          ten H_matched        wing   F_error uniform:blend        donor:blend        5    0.14777   0.14360  0.00417     4     0.00097      -0.00181       0.01130
          ten H_matched        wing   F_error uniform:blend donor_shrink:blend        5    0.14777   0.14695  0.00082     3    -0.00069      -0.00279       0.00443
          ten H_matched        wing   F_error uniform:blend donor_choice:blend        5    0.14777   0.14577  0.00200     3     0.00116      -0.00060       0.00444
          ten H_matched        wing gap_error uniform:blend        donor:blend        5    0.14929   0.15122 -0.00192     2    -0.00441      -0.00844       0.00459
          ten H_matched        wing gap_error uniform:blend donor_shrink:blend        5    0.14929   0.15516 -0.00587     1    -0.00779      -0.01059      -0.00101
          ten H_matched        wing gap_error uniform:blend donor_choice:blend        5    0.14929   0.15280 -0.00351     2    -0.00886      -0.01991       0.01022
          ten   archive composition        TV uniform:blend        donor:blend       15    0.37315   0.34564  0.02751     9     0.01066      -0.01146       0.07179
          ten   archive composition        TV uniform:blend donor_shrink:blend       15    0.37315   0.34281  0.03035    10     0.01315      -0.00437       0.07319
          ten   archive composition        TV uniform:blend donor_choice:blend       15    0.37315   0.34305  0.03010     8     0.01280      -0.00517       0.07398
          ten   archive composition pooled_TV uniform:blend        donor:blend       15    0.31419   0.28864  0.02555     9     0.00434      -0.01967       0.07945
          ten   archive composition pooled_TV uniform:blend donor_shrink:blend       15    0.31419   0.28447  0.02972    10     0.00768      -0.01217       0.08279
          ten   archive composition pooled_TV uniform:blend donor_choice:blend       15    0.31419   0.28534  0.02885     9     0.00750      -0.01324       0.08145
          ten   archive        wing   F_error uniform:blend        donor:blend       13    0.13212   0.13716 -0.00504     4    -0.00648      -0.01210       0.00164
          ten   archive        wing   F_error uniform:blend donor_shrink:blend       13    0.13212   0.13595 -0.00382     3    -0.00497      -0.00793       0.00040
          ten   archive        wing   F_error uniform:blend donor_choice:blend       13    0.13212   0.13390 -0.00178     5    -0.00279      -0.00616       0.00224
          ten   archive        wing gap_error uniform:blend        donor:blend       13    0.17206   0.18687 -0.01481     8    -0.02420      -0.05198       0.01588
          ten   archive        wing gap_error uniform:blend donor_shrink:blend       13    0.17206   0.17941 -0.00735     6    -0.01420      -0.02850       0.01212
          ten   archive        wing gap_error uniform:blend donor_choice:blend       13    0.17206   0.18211 -0.01005     7    -0.01300      -0.02681       0.00327
   two_donors H_matched composition        TV uniform:blend        donor:blend        6    0.40199   0.39474  0.00725     4    -0.00808      -0.04032       0.05236
   two_donors H_matched composition        TV uniform:blend donor_shrink:blend        6    0.40199   0.38595  0.01603     4     0.00051      -0.02979       0.06070
   two_donors H_matched composition        TV uniform:blend donor_choice:blend        6    0.40199   0.36611  0.03588     4     0.01867      -0.02506       0.09094
   two_donors H_matched composition pooled_TV uniform:blend        donor:blend        6    0.33243   0.34528 -0.01285     3    -0.03470      -0.08460       0.05761
   two_donors H_matched composition pooled_TV uniform:blend donor_shrink:blend        6    0.33243   0.33322 -0.00079     3    -0.02085      -0.06788       0.06429
   two_donors H_matched composition pooled_TV uniform:blend donor_choice:blend        6    0.33243   0.30870  0.02373     4     0.00399      -0.04710       0.08958
   two_donors H_matched        wing   F_error uniform:blend        donor:blend        6    0.17580   0.18623 -0.01043     2    -0.01808      -0.03361       0.00982
   two_donors H_matched        wing   F_error uniform:blend donor_shrink:blend        6    0.17580   0.18576 -0.00996     2    -0.01614      -0.03070       0.00745
   two_donors H_matched        wing   F_error uniform:blend donor_choice:blend        6    0.17580   0.17915 -0.00334     3    -0.00690      -0.01969       0.00968
   two_donors H_matched        wing gap_error uniform:blend        donor:blend        6    0.16385   0.19785 -0.03400     3    -0.04828      -0.10092       0.02267
   two_donors H_matched        wing gap_error uniform:blend donor_shrink:blend        6    0.16385   0.19314 -0.02929     3    -0.04270      -0.09078       0.02096
   two_donors H_matched        wing gap_error uniform:blend donor_choice:blend        6    0.16385   0.17801 -0.01416     4    -0.02454      -0.06079       0.02706
   two_donors   archive composition        TV uniform:blend        donor:blend       15    0.38279   0.37721  0.00559     8    -0.00439      -0.03764       0.04493
   two_donors   archive composition        TV uniform:blend donor_shrink:blend       15    0.38279   0.36819  0.01461    10     0.00546      -0.02476       0.05025
   two_donors   archive composition        TV uniform:blend donor_choice:blend       15    0.38279   0.35996  0.02283    11     0.01553      -0.01505       0.05732
   two_donors   archive composition pooled_TV uniform:blend        donor:blend       15    0.33723   0.33468  0.00256     9    -0.00792      -0.04444       0.04840
   two_donors   archive composition pooled_TV uniform:blend donor_shrink:blend       15    0.33723   0.32252  0.01471    10     0.00552      -0.02787       0.05602
   two_donors   archive composition pooled_TV uniform:blend donor_choice:blend       15    0.33723   0.31444  0.02279    10     0.01202      -0.01972       0.06351
   two_donors   archive        wing   F_error uniform:blend        donor:blend       14    0.09726   0.10494 -0.00767     4    -0.01076      -0.01717       0.00243
   two_donors   archive        wing   F_error uniform:blend donor_shrink:blend       14    0.09726   0.10393 -0.00667     4    -0.00910      -0.01484       0.00178
   two_donors   archive        wing   F_error uniform:blend donor_choice:blend       14    0.09726   0.10135 -0.00409     4    -0.00558      -0.00924       0.00107
   two_donors   archive        wing gap_error uniform:blend        donor:blend       14    0.09813   0.11986 -0.02172     6    -0.03319      -0.05795       0.01547
   two_donors   archive        wing gap_error uniform:blend donor_shrink:blend       14    0.09813   0.11554 -0.01741     6    -0.02690      -0.04834       0.01398
   two_donors   archive        wing gap_error uniform:blend donor_choice:blend       14    0.09813   0.10870 -0.01056     8    -0.01409      -0.02986       0.00709
verified_zero H_matched composition        TV uniform:blend        donor:blend        6    0.36262   0.35093  0.01169     4    -0.01764      -0.07226       0.09073
verified_zero H_matched composition        TV uniform:blend donor_shrink:blend        6    0.36262   0.34059  0.02203     4    -0.00192      -0.04461       0.08549
verified_zero H_matched composition        TV uniform:blend donor_choice:blend        6    0.36262   0.32394  0.03868     4     0.01906      -0.02760       0.09803
verified_zero H_matched composition pooled_TV uniform:blend        donor:blend        6    0.31343   0.32299 -0.00956     3    -0.04348      -0.10326       0.08416
verified_zero H_matched composition pooled_TV uniform:blend donor_shrink:blend        6    0.31343   0.31500 -0.00157     3    -0.02997      -0.07813       0.07502
verified_zero H_matched composition pooled_TV uniform:blend donor_choice:blend        6    0.31343   0.29654  0.01689     3    -0.00784      -0.05589       0.08967
verified_zero H_matched        wing   F_error uniform:blend        donor:blend        5    0.07533   0.07656 -0.00124     3    -0.00291      -0.00767       0.00428
verified_zero H_matched        wing   F_error uniform:blend donor_shrink:blend        5    0.07533   0.07573 -0.00040     3    -0.00223      -0.00495       0.00411
verified_zero H_matched        wing   F_error uniform:blend donor_choice:blend        5    0.07533   0.07189  0.00344     3     0.00221      -0.00066       0.00735
verified_zero H_matched        wing gap_error uniform:blend        donor:blend        5    0.10112   0.09056  0.01055     4     0.00215      -0.00060       0.02813
verified_zero H_matched        wing gap_error uniform:blend donor_shrink:blend        5    0.10112   0.09086  0.01026     4     0.00528       0.00166       0.02062
verified_zero H_matched        wing gap_error uniform:blend donor_choice:blend        5    0.10112   0.08170  0.01941     5     0.01505       0.00773       0.03064
verified_zero   archive composition        TV uniform:blend        donor:blend       15    0.39727   0.37714  0.02012    10     0.00523      -0.01974       0.06112
verified_zero   archive composition        TV uniform:blend donor_shrink:blend       15    0.39727   0.36929  0.02798    11     0.01561      -0.00331       0.06129
verified_zero   archive composition        TV uniform:blend donor_choice:blend       15    0.39727   0.35750  0.03977    12     0.02691       0.00555       0.07505
verified_zero   archive composition pooled_TV uniform:blend        donor:blend       15    0.35905   0.34033  0.01872    10     0.00119      -0.02646       0.06699
verified_zero   archive composition pooled_TV uniform:blend donor_shrink:blend       15    0.35905   0.33184  0.02721    10     0.01300      -0.00864       0.06629
verified_zero   archive composition pooled_TV uniform:blend donor_choice:blend       15    0.35905   0.31967  0.03938    12     0.02413      -0.00065       0.08164
verified_zero   archive        wing   F_error uniform:blend        donor:blend       13    0.07954   0.08632 -0.00678     3    -0.01066      -0.01929       0.00492
verified_zero   archive        wing   F_error uniform:blend donor_shrink:blend       13    0.07954   0.08180 -0.00227     3    -0.00538      -0.00975       0.00606
verified_zero   archive        wing   F_error uniform:blend donor_choice:blend       13    0.07954   0.07851  0.00102     6    -0.00117      -0.00366       0.00660
verified_zero   archive        wing gap_error uniform:blend        donor:blend       13    0.19955   0.24577 -0.04622     5    -0.05515      -0.10894       0.00386
verified_zero   archive        wing gap_error uniform:blend donor_shrink:blend       13    0.19955   0.21889 -0.01934     5    -0.02558      -0.05020       0.00621
verified_zero   archive        wing gap_error uniform:blend donor_choice:blend       13    0.19955   0.19552  0.00403     7    -0.00459      -0.01911       0.02804
PASS exact oracle, held forest exclusion, response perturbation, fixed source
```

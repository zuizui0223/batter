# Data request drafts — not sent
10 December 2026. Confirm sender details and institutional affiliation before use. No author or collection manager contacted. Do not use old article correspondence addresses without checking.

## Clarke et al. 2005
Verified coauthor contact: Dr Luke V. Rostant, luke.rostant@sta.uwi.edu, official staff page https://sta.uwi.edu/fst/lifesciences/staff/luke-rostant.
Subject: Request for stratified bat capture records from the Victoria–Mayaro study

Dear Dr Rostant,

I am a graduate researcher working on vertical functional partitioning in bat assemblages. I am following up on your 2005 paper with Clarke and Racey, “Life after logging: post-logging recovery of a neotropical bat community” (doi:10.1111/j.1365-2664.2005.01024.x).

I have checked Tables 2 and 3, but the species-by-site counts combine ground and subcanopy mist nets with harp traps. Would it be possible to obtain the original species-by-site-by-capture-method counts (excluding recaptures), or the individual capture records from which they can be derived? If available, corresponding sampling point, date, net dimensions and deployment time, height of the upper nets, and effort by stratum would be especially valuable.

Our analysis would retain the original survey and taxonomic provenance, treat the seven sites as one landscape, and acknowledge the source appropriately. Please let me know whether these data are archived and what conditions apply to reuse or redistribution. I would be grateful for any advice even if the original records are no longer available.

Best regards,
[Name / affiliation]

## Kalko & Handley 2001
Verified route: Smithsonian NMNH Division of Mammals, collection management inquiries (Darrin Lunde) https://naturalhistory.si.edu/research/vertebrate-zoology/mammals/contacts. Use official staff contact link; do not guess address.
Subject: Inquiry about Handley's 1968–1969 Belém bat capture field records

Dear Division of Mammals collections team,

I am conducting a graduate research project on the vertical organisation of bat assemblages and am looking for the original paired canopy and ground-net capture data underlying Kalko and Handley (2001), “Neotropical bats in the canopy: diversity, community structure, and implications for conservation” (doi:10.1023/A:1017590007861).

The Smithsonian field book index lists “Handley - Mt. Lake, Belem, Gothic 1966 - 1972, #13640 - 14172,” and the staff publication index identifies the article as record 50773. Could you advise whether the 1968–1969 Belém campaign has preserved field tallies or capture records and mist-net effort logs, including animals released rather than retained as specimens?

The essential information is the species, forest/site, canopy versus ground capture stratum, date and stratum-specific sampling effort. I would be grateful for guidance on access, reproduction permissions, or other relevant archives. If only specimen records are available, I would not treat them as a complete capture census.

Best regards,
[Name / affiliation]

## Minimal data schema
One sampled count row per study, campaign, forest, station, date/block, species, method and layer; include sampled zero counts with effort. Prefer a separate deployment table to preserve sampling units without species detections. Required: study_id,campaign_id,forest_id,station_id,date,original_species,method,layer,count,recapture_count,net_length_m,net_height_m,net_bottom_height_m,net_top_height_m,operation_hours,sampled,source_reference. Unknown values stay missing; no imputation. Layer-specific effort and source reuse permission required before admission; original species names preserved. Independent campaign and landscape identification separate.

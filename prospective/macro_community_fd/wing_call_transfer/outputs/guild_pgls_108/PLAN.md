# Flight filters, sensing partitions — exploratory plan (written before any trait/outcome values were merged)

2026-12-01 16:37 JST. Guild map frozen in src/guild_map.py (SHA256 in guild_map.sha256).
Data: 122 species with wing (AR, WL), call (peak frequency, duration, bandwidth) and body mass
from V55B predictions table; PHYLACINE correlation matrix (160 taxa) from the same artifact.
Primary sample: animal-eating species (guild != PG). Models: PGLS with Pagel's lambda (ML).

T1 Wing tracks clutter level. log trait ~ log mass + level (open/edge/narrow).
   Prediction: AR and WL decrease from open to narrow (open > narrow), LR test vs mass-only p < 0.05.
T2 One wing design for two sensory solutions in narrow space. Split narrow into NF and NG.
   Prediction (wing): NF-NG difference small: |NF-NG| < 0.5 x |open-narrow| and split LR p > 0.05.
   Call traits: NF-NG difference is partly definitional (guilds defined with call type) - reported, not evidence.
T3 Non-circular partitioning test. Response: species' range-wide canopy height exposure
   (V55B log1p_RH98, region-centred, mean over regions). Conditional on clutter level and mass,
   compare wing (AR, WL) vs call (PF, duration, bandwidth) by AIC and genus-held-out MSE (PGLS BLUP).
   Prediction: call model beats wing model. This reuses the V55B response, which already failed an
   unconditional call-vs-wing test, so T3 is exploratory and cannot count as confirmation.
Sensitivities: drop uncertain guild assignments; T3 without Rhinolophidae/Hipposideridae.
Every result is reported, whichever direction it goes.

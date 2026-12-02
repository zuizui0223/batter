# V3D — detection-odds sensitivity (post-outcome)
Local execution of fixed descriptive protocol a81cabb6d78667f276f4812d67f4b86846e33fed, code commit 71dbf76e3a19e95938b64d1fcef99c5f8456b5ed (local code SHA256 db772993fc30e8adc84f08dcb28d02ea21fdecb4d611f0c3d94829d488401ca5). Source V3CA exact archive and receipt verified. Numerical receipt SHA256 eceb2b27cb127507a8b08431f37f78e6d30c55916fa01a6cd1dbb3e64fef7b27. Local independent check uses logistic transform, all 64 detection-bound corners and Brent root; 70 checks, maximum discrepancy 8.88178e-16. Audit SHA256 172c2bb135650aa2cea1874f2c6cc9657e8526062a74ab8c38eb6806c9a1d0e6, complete code/receipt/audit package V3D_detection.zip SHA256 1f3ecf2024560ffd36e32c4feef9feaf3f9d18a0c34dc58c8a75901a083c3fdc.
Model Q=rq/(1-q+rq), r effective upper/lower detection odds multiplier at aggregate habitat-label level, diagonal observation only. Required r_h/r_water for equality of latent aggregate label allocation:
| Label | Forest/water | Meadow/water |
|---|---:|---:|
| Pkuh_Pnat |23.0095903923|3.09735604495|
| Ppip |7.30164238123|2.65436635205|
| Ppyg |40859.7678577|14.8680277762|
Ppyg forest estimate has only four positive surveys and a near-boundary Q; do not treat extreme ratio as robust biological evidence.
Midpoint recorded composition, fixed across habitats, independently bounded r in [1/K,K] for each label/habitat. Exact contrast intervals:
| K | Forest-water lower | Forest-water upper | Meadow-water lower | Meadow-water upper |
|---:|---:|---:|---:|---:|
|1|.4088581683|.4088581683|.1207687990|.1207687990|
|1.25|.3434019112|.4721800689|.0689985577|.1740505751|
|1.5|.2885681641|.5220250674|.0274369309|.2189551707|
|2|.1998714020|.5964676358|-.0377556187|.2924124309|
|3|.0707890216|.6906448743|-.1314287774|.4001747008|
|5|-.0973214120|.7880088611|-.2567306463|.5365935192|
|10|-.3266090128|.8809055868|-.4390765896|.7023890726|
Zero first enters at K=3.7267838971 (K^2=13.8889182157) for forest, K=1.6931275573 (K^2=2.8666809254) for meadow. Equal-label sensitivity K=11.8109285927 and 1.9381969570; forest sensitivity heavily influenced by rare near-boundary Ppyg. These are algebraic identification thresholds at fixed observed moments, not sampling confidence intervals or measured detection biases. A common r for each label across habitats preserves label-specific ordering, but no evidence establishes common r. Unknown cross-layer detection, acoustic behavior and effort/effective volume remain uncalibrated; no conclusion about plausible K or actual flight height. V3CA site support stop unchanged. No further re-tuning of same site's held-out support. Next essential evidence: independent paired height observations for a second multi-site dataset, or independent acoustic/flight-height calibration of detection kernels. No main merge.

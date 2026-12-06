# MR9 independent verification

2026-12-06 JST. Verdict: PASS. The code reviewer read the implementation against the frozen protocol. A separate numerical reviewer rebuilt the calculations directly from the frozen MR8 CSV inputs and original MR4 archive without calling the implementation functions. Root and the renderer reviewer inspected the finished figure.

## Independent numerical reconstruction

- All 1,000 metric-by-candidate-area-pair rows were reconstructed: 107 within-group area pairs x 2 metrics and 393 archived cross-group area pairs x 2 metrics.
- All 3,221 shared-pair detail rows and 347 repeated endpoint-pair loss classifications matched.
- Maximum absolute discrepancies in valid components: context 6.94e-16, weight 5.55e-16, membership/eligibility 1.08e-15.
- All 26 computed target summaries matched; maximum absolute summary discrepancy 1.80e-16. Unsupported sensitivity targets remained unsupported.
- New World within-group primary means independently reproduced: context 0.02776454867947629; weight 0.003662541961291358; membership/eligibility 0.01567729453234183.
- New World representative subset independently reproduced 42 area pairs in 6 groups and context 0.016803579196336994.
- All target weighting schemes, original candidate-weight retention, largest-component classifications and support restrictions matched.
- All four no-common within-group area pairs retain undefined components for both metrics.
- All 72 unevaluated archived cross-group area pairs retain undefined components for both metrics.
- Archived common-roster alpha values are 1 when evaluated and undefined when unsupported; these are not full-MR8 area coverage measures.

## Source and identity checks

Input SHA256, original MR8 area means, MR4 source keys/co1/co2/common-list identities and retained endpoint masks passed. The implementation also checks original and conditional weight closure, exact component sums, an independent composition expression, endpoint-swap antisymmetry, distance-origin invariance, fixed-wing zero context, equal-roster zero composition and equal-weight zero weight components.

Read-only code review found no concrete defect requiring correction. All missing and zero-valued cases are explicitly distinguished. Figure bars and hollow sensitivity markers use the frozen component summary, and unsupported Old World cross-group sensitivity is labeled rather than plotted as zero.

## Scope of the verification

Verification establishes arithmetic, source consistency and faithful display. It does not create independent geographic replicates or establish causal mechanisms, actual feeding, measured resource functional equivalence or vertical niches. No previous model or null was refitted; no source inference gate was reopened.

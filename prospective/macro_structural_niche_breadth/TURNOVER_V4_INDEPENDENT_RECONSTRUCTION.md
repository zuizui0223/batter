# Independent V4 reconstruction from four pinned input archives (2026-12-02 JST)

The branch advanced concurrently to 15dc23a5552fb7f1d35b1ea482645d10e398484a, which records a more complete V4 replay with the original V3 output ZIP. This is a separate implementation and sensitivity audit; do not count it as independent biological evidence. No overwrite of TURNOVER_V4_RESULTS.md or main.

The original V3 output ZIP was listed in the Library but its bytes could not be materialized. The four original GitHub Actions ZIPs (membership 15431971976, availability 15396445256, V55B 15438654466, native environment 15572586141) were downloaded; SHA256 and CRC verified, canonical grid and environment coordinate arrays match. Reconstructed frozen offsets and membership/count rules reproduce 4353/9275 pairs, 72/96 blocks, five regions; all three V3 unrestricted ratios and same-support family-conditioned ratios match published rounding. No claim of independent rowwise matching to V3; exclusive-genus gate not separately re-evaluated, but same five-region roster obtained. Exhaustive mixed and separated five-species enumeration verified null expectations. On all reconstructed pairs additive identity max absolute residual <=5.89e-15; direct row weighting reproduces hierarchical means.

| guard | group | domain | B estimate (conditional 95% block range) | S estimate (conditional 95% block range) |
|---|---|---|---|---|
|24|family|wing|.21599 [.07839,.35638]|.02151 [-.07068,.12304]|
|24|family|acoustic|.30853 [.16627,.46404]|.06214 [-.02457,.16499]|
|12|family|wing|.19678 [.07103,.33024]|-.02821 [-.10704,.05105]|
|12|family|acoustic|.22912 [.10506,.36720]|.00513 [-.04714,.06640]|
|24|genus|wing|.19449 [.03534,.35634]|.04301 [-.03005,.12667]|
|24|genus|acoustic|.35492 [.19466,.52299]|.01575 [-.03992,.07792]|
|12|genus|wing|.14680 [.00517,.29448]|.02178 [-.03672,.07836]|
|12|genus|acoustic|.21874 [.08376,.36863]|.01552 [-.01915,.05360]|

Both components use the original unrestricted expectation as denominator; B is the shift in conditional expectation when observed group margins are fixed, S is observed minus that expectation. B+S=total excess. Fully separated pairs have S=0 by construction. Not a causal or evolutionary variance partition, not actual local coexistence or measured flight altitude.

The alternative implementation independently regenerated five grouped whole-480-km-block folds by stable hash (original V3 fold IDs unavailable), and separately held each region out; fixed ridge .1, training-only weighted scaling. The guard24 family, no phy_excess results CS/C in wing B/S, acoustic B/S order: region [-.307,+.588,-2.253,-1.057]%, block [+.297,-1.494,+.539,-.836]%. Region CS/N [-23.323,-30.563,-89.340,-45.081]%. The different fold assignments and reconstruction choices mean scores are a specification sensitivity, not exact reproduction of the concurrent V4 fit. No component passes the frozen joint screen in either guard, family or genus, with/without phy_excess. The main biological boundary agrees with the complete V4 archive.

Local full package (delivered separately in chat; not committed here): macro_functional_turnover_v4.zip, SHA256 486f73d7e4f4ac2e1907befb84363c09cf09eb9f5246a78437305d8e9f6ffbdd, 21517801 bytes. run.py SHA256 6594c31aa1390d98e34d7ad401bb7985b66a7c2dd928d92b33d5c0e14b15fa8a; models.py eaafc0aacb7539a8287e8a52186fe879117b18037ad2eda4a73a8aac3345512e; result.json b7207c5e1e6d53b1cbac3e8189e1a2475ef3d4f395aea8abc2e9391b8e0beca1. Package includes per-pair component tables and loss tables plus audit.json.

Decision: retain arithmetic taxonomic-margin excess in wing/acoustic, no support for additional structural-difference explanation. No new V3 or V4 tuning. Preserve the concurrent V4 result as primary, treat this as numerical reconstruction and alternative fold sensitivity only.

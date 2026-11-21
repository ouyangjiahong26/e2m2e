# ADR 0042: orbit taxonomy — 42-label classification of CR3BP periodic orbits

**Status**: Adopted (implemented; decision 5's no-new-tool clause superseded
by ADR 0043 decision 6 and ADR 0044; the label table relocates to the data
layer per ADR 0044 decision 2)
**Date**: 2026-08-30
**Related**: ADR 0012 (layering), ADR 0014 (facade tiers), ADR 0031 (catalog
records), ADR 0036 (baseline dataset), ADR 0040 (state_frame), ADR 0041
(spatiography — the sibling single-state partition axis); issue #581.

## Context

e2m2e labels an orbit's family only at design time: the differential corrector
echoes its correction setup, and catalog ingest copies the design-side family
name into `classification.orbit_family`. Nothing can answer the reverse
question — "given a trajectory, which family is it?". The spatiography
classifier (ADR 0041) answers a different question (single state → spatial
province).

Issue #581 adopts a three-tier orbit taxonomy of 42 labels. The vocabulary
comes verbatim from the STK **CODE** (Cislunar Orbit Designer) component,
which is unreleased: there is no citable source for the labels' *semantics*
and no published classification algorithm. As with ADR 0041's MEGNO
thresholds (Primer §7 left them unspecified), the criteria below are
e2m2e's own analytic definitions, calibrated against the packaged baseline
dataset (ADR 0036) and recorded here in full.

## Decision

### 1. Taxonomy and label vocabulary

42 labels = 27 libration-point + 4 moon-centered + 11 resonant (the issue
list, verbatim). Each label carries a structured form — category
(`libration_point` / `moon_centered` / `resonant`), family, libration point
(1–5 or null), hemisphere (`northern` / `southern` / `eastern` / `western`
or null), resonance (p:q or null) — plus a snake_case canonical string
(`halo_l2_northern`, `low_prograde_eastern`, `resonant_2_1`). The canonical
string is the serialization key everywhere (MCP responses, catalog records);
the structured form is restored by parsing (labels legend).

### 2. Classifier contract

`classify_orbit(states, times=None, *, period=None, mu=None,
periodicity="periodic") -> TaxonomyResult` in
`e2m2e/algorithm/orbit_taxonomy/`. The result carries the status triplet,
ordered labels (primary first), an `unclassified_reason`, and per-criterion
diagnostics. Two input forms share one criteria path:

- a full one-period closed trajectory (consumed as given), or
- the minimal form — a single crossing state + period (the repository's
  family-member storage form) — propagated one period internally.

`unclassified` is a legal converged outcome (empty labels + reason:
`non_periodic`, `quasi_periodic`, `no_matching_label`), not a failure;
invalid input and minimal-form propagation failure are FAILED states.

### 3. Criteria cascade (order is precedence; all quantities nondimensional
synodic)

1. `periodicity` gate: quasi-periodic → unclassified.
2. **Moon-centered**: planar (max |z| <= 1e-7), net winding about the Moon
   >= 1.5 pi, and rho_max <= mu^(2/5) (Chebotarev SOI, Primer §5.4.2 — the extent
   gate that keeps deep-perilune NRHO members in the libration branch).
   Retrograde (moon-centered h_z < 0) → `distant_retrograde`; prograde
   splits at rho_max = 0.031 (approx 12 000 km, the repository's low-lunar-orbit
   parameter ceiling) into `distant_prograde` and
   `low_prograde_{eastern,western}` (east = perilune direction in the +y
   half-plane, the direction of lunar orbital motion).
3. **L4/L5**: planar, winding about L4 or L5, localization <= 0.15;
   T/T_moon > 2 → `longperiod_l{4,5}`, else `shortperiod_l{4,5}`.
4. **Collinear points**: winding about an L, or (the no-winding fallback for
   deep-perilune members) 3D with perpendicular x-z-plane crossings and
   orbit-to-point distance <= 0.25. Side: time-mean x relative to the Moon —
   < -0.5 → L3, < 0 → L1, > 0 → L2 (the four baseline halo/NRHO families
   separate with zero overlap). Family by crossing geometry: 2 / 4 / 6
   perpendicular y = 0 crossings per period → halo / butterfly / dragonfly
   (hemisphere = sign of z at the vy < 0 crossing); 3D with non-perpendicular
   y = 0 crossings → axial (the axial seed carries vz != 0); 3D with
   perpendicular z = 0 crossings only → vertical; planar with perpendicular
   crossings → lyapunov.
5. **Resonant**: net winding about the barycenter is at least 1.5 pi and
   the signed net winding ``w = round(Delta theta / 2 pi)`` is non-zero. Define the
   inertial revolution ratio ``n = 1 + w·T_moon/T``; if ``n`` is within
   0.01 of one of the 11 p:q ratios, return `resonant_p_q` (p:q = satellite
   inertial revolutions: lunar revolutions, as in Vaquero & Howell 2014
   Eq. (7)/(13)).
6. Otherwise `no_matching_label`.

Multi-label: a moon-centered or L4/L5 hit whose period is also commensurate
appends the resonant label (primary stays the moon/libration family). These
auxiliary labels retain the original ``T/T_moon = q/p`` semantics; only the
barycentric primary branch uses winding-aware inertial revolution counting.

### 4. Verification status per label

Baseline-verified with real trajectories (all members): `halo_l1/l2`
northern+southern, `axial_l1/l2`, `distant_retrograde`, `distant_prograde`,
`low_prograde_*`, `longperiod_l4`, `shortperiod_l4`. Criteria-level synthetic
coverage only (no design capability yet): `lyapunov_l1–l3`, `axial_l3–l5`,
`vertical_l1–l5`, `butterfly_*`, `dragonfly_*`, all `resonant_*`,
`longperiod_l5` / `shortperiod_l5`, `halo_l3_*`. The synthetic curves verify
the crossing/winding geometry criteria, not dynamical solutions.

### 5. Wiring (no new MCP tool)

The maintainer's principle: expose only the highest-level Facade; the tool
count stays 22.

*（修订注 2026-09-01，#609：本条款作废——`catalog_terminology` 按
ADR 0044 注册，准入依据 ADR 0043 决策 6（内容被响应字段引用且无既有
工具供给）。此处引用的“22”在写下时就已失真：实际工具面为 18。工具数
今后靠跑清单报告，不从文档引用。上文提到“MCP legend / 文档用”却从未
接线的 `label_legend()` 迁入数据层并在那里获得出口。）*
（修订注 2026-09-24，#646：旧共振判据只比较旋转系周期 ``T/T_moon``，
把 2:1/3:1/4:1 文献偏心族压成 `resonant_1_1`。现按质心带符号净卷绕
推导惯性圈数比，并与 RO 的恒星约定统一；月心/L4/L5 多标签保留旧辅助
语义。）

（修订注 2026-09-24，#646 续：RO 精确成员的锚定周期原写作
``T = 2 pi q/(p-q)``（隐含会合系净卷绕 w=1）；按 V&H 的 ``p`` 圈/``q``
恒星月定义应为 ``T = 2 pi q``、``w = p-q``，两者仅在 |p-q|=1 时重合。
3:1/4:1 已改锚 w=2/w=3 的文献偏心支（与外部 resonant.csv 目录 31/41
族逐位吻合），分类判据本身不变。）*

*（修订注 2026-11-07，#862：共振匹配改为按 ``|n|`` 与 11 个 p:q 比值
比较，``n`` 的符号记方向修饰 `resonance_direction`（``n > 0`` 顺行，
``n < 0`` 逆行）。规范字符串与 42 标签集合不变，同一 canonical 同时
承载顺行与逆行成员；逆行 2:1 由此命中 `resonant_2_1` 并标注逆行，不再
落到无标签。设计侧同步补齐：顺行外共振 1:2 与逆行 2:1 进入 RO 支持集，
净卷绕顺行 ``p-q``、逆行 ``-(p+q)``。）*

- **Ingest stamps measured labels**: `classification.taxonomy_labels`
  (record-level deduplicated set) and `members[].taxonomy_label` (member
  primary); the design-side family label remains as provenance. Conflict
  against the design-side expectation map logs a warning and never fails.
  Families outside the taxonomy (quasi-periodic lissajous, horseshoe, elfo)
  are stamped empty without running the classifier.
- **Index**: a `taxonomy_labels` column (schema-reset rebuild per ADR 0031
  decision 5); `promote_member` inherits the member's measured label — the
  data layer never imports the classifier.
- **Response enrichment**: `design_orbit`, `orbit_family_generation`,
  `catalog_query` / `catalog_get` responses carry `taxonomy_labels`.
  `orbit_propagation` is deliberately NOT enriched: it is the force-model
  ephemeris tool and would carry a permanent unclassified field — the same
  noise argument that excluded the transfer tools (a deviation from the
  issue brief, recorded here).
- **Backfill**: `scripts/backfill_baseline_taxonomy.py` stamps the packaged
  baseline through the same ingest path.

### 6. Conventions

p:q counts satellite inertial revolutions per lunar revolution
(``n_sc/n_moon = p/q``; the pattern closes after q lunar periods:
``T/T_moon = q`` with barycentric winding ``w = p - q``; 2:1 is
interior). Northern/southern = sign of z at the vy < 0 crossing (the
same geometry the design side encodes as `halo_class`). Eastern/western =
perilune half-plane in the moon-centered synodic frame. NRHO folds into
halo (same family, high-amplitude near-rectilinear arc).

## Reproduction notes

- **dpo baseline members 0–3 were retrograde (fixed, #587).** The
  design-side family walk had hopped onto the retrograde branch of the
  fixed-x0 symmetric correction; geometrically they were small retrograde
  lunar orbits → `distant_retrograde`, and the backfill logged four
  conflicts against the prograde expectation. `_correct_dpo` now validates
  prograde moon-centered angular momentum after convergence and rejects
  retrograde-branch solutions like spurious ones (#587); the baseline was
  regenerated — all members are prograde and the small-amplitude grid
  points the old walk could not reach now resolve (11 → 14 members).
- **nrho-l2's record class used to disagree with its geometry (fixed, #586).**
  The packaged baseline recorded `halo_class=1` (south) while every seed had
  z0 > 0 at the vy < 0 crossing → the taxonomy said `halo_l2_northern`. The
  cause was not a mirror-phase storage issue: the Rust L2 NRHO kernel's
  hardcoded seed was itself a southern orbit, so its north/south mirroring
  inverted both requested families. The seed was re-based to the northern
  fold member and the baseline regenerated; geometry, `halo_class`, and
  measured labels now agree (anchored by the baseline hemisphere test).
- **The horseshoe family overlaps lpo.** Its endpoint members are identical
  to lpo-l4's largest (large-amplitude tadpoles, libration lesssim 50°). Per the
  mapping they ingest as empty labels, but a bare classifier call on such a
  trajectory returns `longperiod_l4` — the taxonomy simply has no horseshoe
  label.
- **Deep-perilune NRHO members wind the Moon** (rho_min down to 2 700 km).
  Winding alone would misroute them to moon-centered; the rho_SOI extent gate
  is what keeps them in the halo branch.

## Consequences

Classification is deterministic, explainable (full criteria diagnostics in
every result), and anchored to real trajectories for every family the
repository can generate. Labels whose families lack design capability rest
on self-defined geometry; when those pipelines land, the baseline-anchored
tests should be extended to replace the synthetic ones. The expectation map
in `catalog_ingest` is the single place design-side vocabulary and taxonomy
meet; a future vocabulary change (e.g. STK CODE publishing its semantics)
is a one-map edit plus an ADR amendment.

## Revision (2026-09-26, PR #663)

Lyapunov L1/L2 gained design capability: `design_lyapunov` + the family
registry entry (amplitude = per-period max|y|, 5 000–60 000 km). Section 4's
parenthetical "(no design capability yet)" no longer applies to
`lyapunov_l1/l2`; the labels' *verification* there stays synthetic until the
baseline-anchored tests are extended with designer-generated members, per
the Consequences paragraph above. `lyapunov_l3` remains design-less.

## Revision (2026-09-26, #707)

Decision 3 item 2's `planar` qualifier is void for the moon-centered branch:
the branch accepts spatial input and shares one label selection with the
planar case, with the precondition extended by "moon-centered prograde/
retrograde is determinate" (perilune h_z non-degenerate). Rationale for the
precedence: within the SOI ball the supremum of the orbit-to-collinear-point
minimum distance is 0.2335 < the 0.25 gate, so the collinear gate cannot
separate by distance, and the moon-centered branch must therefore precede
the collinear fallback. Previously, spatial (z != 0) moon-winding orbits
entirely inside the SOI were swallowed by the collinear fallback and
mislabeled `halo_l*` / `axial_l*` / `vertical_l*`.

Decision 2's `unclassified_reason` list gains `moon_centered_indeterminate`:
spatial, inside the SOI, winding no collinear point, but moon-centered
criteria indeterminate (perilune h_z approx 0, e.g. polar/near-polar, or
degenerate in-plane projected winding). Such input never receives a
libration-point label. Spatial orbits that do wind a collinear point —
including small halos lying wholly inside the SOI — still take the
collinear branch.

Verification status: criteria-level synthetic coverage only (§4 precedent).
The repository has no spatial moon-centered periodic-orbit generation
capability (the #689 DRO vertical critical-scan attempt disproved it; #690
closed wontfix), so real-trajectory regression is not obtainable. The
packaged baseline's 392 members across 11 periodic families keep byte-identical
labels under this revision.

## Revision (2026-11-07, #864)

Decision 3 item 4's vertical criterion is restated and given precedence over
the halo/axial crossing counts. The vertical Lyapunov family gained design
capability (`design_vertical` and `design_vertical_family`, amplitude = one
period's max |z| in km, L1/L2), and three defects of the old wording showed
up on real members:

1. The old implementation required |vx|, |vy| < 5e-4 at a z = 0 crossing
   (the same absolute gate as the x-z-plane perpendicular crossings). A
   vertical member's in-plane velocity grows with amplitude, so the gate
   stopped counting crossings beyond roughly 8 000 km and the label
   disappeared.
2. Vertical members also carry two perpendicular y = 0 crossings (their
   in-plane projection is a small ellipse), so the old precedence routed
   them to halo.
3. At L1/L2 the family winds no collinear point, and its low-amplitude
   members lie entirely inside the SOI ball (rho_max exceeds the
   Chebotarev SOI of 0.1713 only near the 60 000 km envelope edge, at
   about 0.188), so the #707 moon-centered indeterminate gate returned
   `unclassified` for the low-amplitude part.

New criterion: a 3D orbit is vertical at a collinear point when at least
two z = 0 crossings (a) have the normal velocity dominating the in-plane
velocity, |vz| >= 3·sqrt(vx^2 + vy^2), and (b) lie within 0.1 of a collinear
point (nondimensional synodic). The velocity is judged by direction rather
than by an absolute gate, which keeps the criterion valid across the
family's amplitude range. The vertical check now precedes the
halo/butterfly/dragonfly crossing counts and the axial fallback. The
moon-centered indeterminate gate exempts orbits that satisfy the vertical
criterion and do not wind the Moon (winding below 1.5 pi); moon-winding
spatial orbits inside the SOI, such as polar lunar orbits, stay explicitly
unclassified as in #707.

Threshold calibration: measured crossing ratios |vz| / |v_xy| fall
monotonically with amplitude along the vertical family (L1 approx 116 at
5 000 km, approx 7.8 at 60 000 km; L2 approx 5.1 at 60 000 km). Baseline halo, NRHO
and axial members stay at or below 2.26 at their z = 0 crossings. The
anchor gate is measured as <= 0.021 for family members up to the 60 000 km
envelope, approx 0.058 for the criterion-level synthetic vertical curve, and
approx 0.16 for the polar lunar orbit that the #707 test pins as unclassified.

Section 4's "(no design capability yet)" parenthetical no longer applies to
`vertical_l1` and `vertical_l2`; it still applies to `vertical_l3`–`l5`.

Verification status: `vertical_l1` and `vertical_l2` now have
designer-generated members from the linear normal mode to the 60 000 km
family envelope, all classified vertical; `vertical_l3`–`vertical_l5`
remain criteria-level synthetic only. The packaged baseline's 392 members
across 11 periodic families keep identical labels (no member has a
vertical crossing under the new criterion). The declared amplitude
envelope is 60 000 km for both L1 and L2: the family folds at about
98 000 km on L2, L1 is not reachable by the family walk at 80 000 km, and
the criteria keep margin on both sides inside the envelope.

## Revision (2026-11-08, #866)

分类学拆成两轴。`taxonomy_labels` 只承载周期族标签，新增 `orbit_class`
承载轨道类别，闭值为 `low_earth_orbit`、`medium_earth_orbit`、
`highly_elliptical_orbit`、`elliptical_lunar_frozen_orbit`、
`low_lunar_orbit`、`distant_lunar_orbit`。类别判据按密切根数，在本 ADR 的周期族级联返回 `unclassified` 之后执行，
周期闭合闸只把输入交给类别分支。月心分支新增 `low_retrograde`，
判据是月心逆行且 `rho_max <= 0.031` DU，42 标签变为 43。详见 ADR 0068。

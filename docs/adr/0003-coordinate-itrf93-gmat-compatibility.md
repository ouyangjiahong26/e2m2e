# ADR 0003: Axes, ITRF93 defaults, GMAT-compatible Earth orientation

**Status**: Adopted
**Date**: 2026-06-12
**Related Issues**: #62, #80

## Context

Issue #62 introduces GMAT-style coordinate systems, composed from independent
axes and origins. The original request mixes a simplified IAU 2006
implementation with SPICE validation at extremely tight tolerances. That is
not a stable contract for the Earth-fixed frame: a simplified native model can
neither independently match SPICE's high-precision Earth orientation at
`1e-12` nor account for EOP data.

GMAT R2026a uses `ITRF93` as its high-precision Earth SPICE frame and treats
`IAU_EARTH` as low precision. GMAT's native ITRF path also has several
compatibility-specific behaviors: A1MJD inputs, C04 EOP parsing, linear
interpolation of `UT1-UTC` and polar motion, non-interpolated `LOD`, and
optional clamping outside EOP coverage.

## Decision

1. **The default high-precision ITRF is SPICE-backed `ITRF93`.**
   - Public/default ITRF factories and compatibility `ITRFAxes` point to
     `ITRFSpiceAxes(frame="ITRF93")`.
   - `IAU_EARTH` never acts as a silent fallback for high-precision ITRF.
   - `ITRFApproxAxes` remains low-precision/educational only.

2. **GMAT-compatible native ITRF is opt-in.**
   - `GMATITRFAxes` is an independent axes implementation.
   - First-phase native reduction uses a pyerfa/SOFA-based `ErfaXysProvider`
     (an implementation of `XysProvider`) supplying IAU `X, Y, s`.
   - If exact table-level agreement with GMAT is later required, a
     `GMATXysProvider` can replace that source.

3. **State transformation is rotation-rate based.**
   - `Axes.rotation_matrix(et)` returns `R`, with the convention
     `r_icrf = R @ r_axes`.
   - `Axes.rotation_and_rate(et)` returns `(R, Rdot)`, with
     `v_icrf = R @ v_axes + Rdot @ r_axes`.
   - `Axes.state_transform_matrix(et)` derives from `(R, Rdot)`.
   - `CoordinateSystem.transform_state()` prefers `(R, Rdot)` before falling
     back to any angular-velocity compatible path.

4. **Public coordinate epoch inputs remain ET seconds.**
   - Public axes and coordinate-system APIs take SPICE ET seconds.
   - GMAT A1MJD support is lower-level and test-facing, used only for
     consistency checks.

5. **Verification is two-tiered.**
   - `ITRFSpiceAxes("ITRF93")` verifies against `spiceypy.pxform/sxform` to
     `<1e-12` when high-precision kernels are available.
   - `GMATITRFAxes` initially sanity-checks against SPICE `ITRF93` at about
     `1e-7`; main native-chain verification is carried by parser/time/EOP/
     per-stage tests. (The sanity check against SPICE `ITRF93` was withdrawn
     2026-11-26 by #932, see the revision at the end.)

6. **Test fixtures and data strategy are explicit.**
   - Committed slim text fixtures cover J2000, the 2017 leap-second boundary,
     and a 2026-06-12 window.
   - Full GMAT data is opt-in via `GMAT_DATA_DIR`.
   - Optional high-precision Earth BPC checks skip explicitly when
     unavailable.
   - Missing required committed fixtures or kernels raise clear errors.

7. **Errors are explicit; precision never silently degrades.**
   - A missing `ITRF93` kernel raises a coordinate error with actionable hints.
   - Missing GMAT native data raises a data error at construction or query
     time.
   - Out-of-range EOP raises by default.
   - GMAT-style clamping exists only behind an explicit compatibility option.

8. **System integration offers no frame-conversion shortcuts.**
   - `System.coordinate_system` holds an optional coordinate system so force
     models can query which frame input states are in.
   - Conversion entry points live at the `CoordinateSystem` layer: callers use
     `system.coordinate_system.transform_state()` / `transform_vector()`
     directly or construct their own `CoordinateSystem`.
   - `System` does **not** provide a `transform()` shortcut.

   > **Revision note (2026-06-15, issue #79)**: original decision 8 specified
   > `System.transform()` as a thin delegate over
   > `CoordinateSystem.transform_state()`. After landing, real production code
   > (drag, gravity, thrust, SRP models) all bypassed `System.transform()` and
   > used `system.coordinate_system.transform_*` directly. Re-discussion
   > concluded the thin delegation was needless indirection; the shortcut is
   > unnecessary. #79 removed `System.transform()` and this clause was revised
   > accordingly. The original `System.transform()` landed in #90 on an
   > under-considered design call now reversed.

## Consequences

### Added

- A stable contract covering SPICE-backed defaults, GMAT-compatible native
  behaviors, fixtures, and tolerances.
- A rotation-rate-based axes abstraction serving both SPICE `sxform` and GMAT
  native `Rdot`.

### Unchanged

- Public coordinate APIs keep taking ET seconds.
- Approximate ITRF remains explicitly labeled low-precision.

### Follow-up work

- If exact agreement with GMAT XYS interpolation is required later, implement
  a GMAT-table-backed `XysProvider`.
- Tighten native-vs-SPICE tolerances only after equivalence of data sources,
  interpolation, and model versions is proven. (Moot after the 2026-11-26
  revision: agreement with SPICE `ITRF93` is no longer an acceptance criterion
  for the native chain.)

## Revision (2026-11-26, #932 cross-model comparisons)

The second tier of decision 5 is withdrawn, together with two related tests
that were not recorded in this ADR. `TestITRFApproxAxesConsistencyWithITRF93`
compared the approximate axes with SPICE `ITRF93` at 2e-2, and
`tests/algorithm/coordinate/test_iau_2006_pyerfa.py` compared the truncated
precession and nutation series with the SOFA routines at 5e-5. In each case the
two sides are different Earth-orientation models: the native GMAT chain against
the SPICE realization, the approximate axes against `ITRF93`, and the truncated
series against the full IAU 2006/2000A series. A bound on such a difference
only shows that one approximation stays near another model. It cannot show that
the chain is assembled correctly, and a loose bound hides real defects.

The replacement checks are as follows:

- `GmatItrfReduction.rotation_and_rate` equals the transpose of the ERFA
  `c2t06a` matrix built from the same TT, UT1 and polar-motion inputs, and
  `GMATITRFAxes.rotation_matrix` exposes that rotation. This verifies the CIO
  reduction from its own stages. The parser, time and EOP stages keep their
  tests.
- `ITRFApproxAxes.rotation_matrix` is the `IAU2000EqAxes` precession matrix
  multiplied on the right by a pure rotation about z. Its angle equals the
  published GMST82 formula plus the projection of the nutation in longitude on
  the equator, `dpsi cos eps0`, taken from the module's own `nutation_angles`,
  and the test checks that term to 1e-12. Proper rotation is asserted for both
  classes. (The GMST82 argument convention stated in this bullet is superseded
  by the #944 revision below.)
- The obliquity of `iau_2006` equals the IAU 2006 polynomial truncated to cubic
  terms. The precession and nutation angles are regression-pinned at T = 1 to
  the literal values of the module's own polynomials, because no same-model
  reference exists for them: relative to the IAU 2006 Fukushima-Williams angles
  that the module documentation cites, the module's zeta and z polynomials omit
  the constant terms of plus and minus 2.65 arcsec and differ in some quadratic
  and cubic coefficients (at T = 1 the constants account for 2.65 arcsec per
  angle and the coefficients for 3e-5 arcsec; the constants cancel largely but
  not exactly in the matrix composition), the nutation keeps only the lunar
  node term, and neither has a second independent implementation. The pins lock
  the coefficients and the arcsecond conversion. The matrices equal the
  composition documented in the module, and the four matrices are proper
  rotations.

Decision 1 is unchanged. `ITRF93` remains the default high-precision frame and
`ITRFApproxAxes` remains low-precision and educational.

## Revision (2026-11-26, #944 GMST82 argument of the approximate axes)

The `ITRFApproxAxes` item above is corrected on one point of fact. The pure z
rotation that the class applies after the `IAU2000EqAxes` precession matrix
takes the GMST82 polynomial evaluated at TDB days from J2000, not at UT1 days
as the published formula requires, plus the projection of the nutation in
longitude on the equator. Every term of the polynomial uses the TDB count.

TDB and UT1 differ by 63 to 69 seconds over the epochs covered by the committed
EOP fixture, and the Earth turns 360.98564736629 degree per day, so the angle
exceeds a GMST82 evaluation on UT1 by 0.26 to 0.29 degree. With the committed
fixtures the difference is 0.2667 degree at 2000-01-01T12:00:00 and 0.2866
degree at 2017-01-01T12:00:00. That term is the largest single deviation of
these axes from `ITRF93`, larger than the truncation of the precession and
nutation series noted above and far larger than polar motion, which stays below
half an arcsecond.

Two statements in the previous revision are withdrawn. The angle does not equal
the published GMST82 formula, it equals that formula evaluated with the TDB
day count. `test_rotation_applies_gmst_after_precession` does not check the
published formula, it checks that the residual after precession is a pure z
rotation and that its angle carries the `dpsi cos eps0` term. The argument
convention is pinned separately by `test_rotation_angle_takes_tdb_days`, which
compares the angle with ERFA `gmst82` evaluated on UT1 days and on TDB days and
with the rotation implied by the TDB minus UT1 interval.

Taking UT1 days instead stays open. It would move the low-precision Earth-fixed
axes by 0.29 degree for every caller of these axes. `ITRFApproxAxes` remains
low-precision and educational until a maintainer decides.

## Revision (2026-11-26, #942 precession-nutation provenance and accuracy)

The `iau_2006` module documentation called the implementation a simplified IAU
2006 theory and cited Capitaine et al. 2003. The implementation does not match
the precession part of that model, and the documented nutation accuracy of
0.1 arcsec is an order of magnitude optimistic.

- The precession angles are cubic polynomials. `zeta_A` and `z_A` omit the
  plus and minus 2.650545 arcsec constant terms of the IAU 2006
  Fukushima-Williams angles, the `zeta_A` quadratic and cubic coefficients and
  the `theta_A` cubic coefficient differ from them, and no published source
  for the coefficient set has been identified. At T = 1 the missing constants
  place `zeta_A` and `z_A` 2.65 arcsec from the Fukushima-Williams values and
  the coefficient differences place `theta_A` 2.2e-5 arcsec from its value.
  Composing the matrix from the Fukushima-Williams parameters leaves a maximum
  element difference of 1.25e-7 with the constants and 1.07e-10 without them,
  so the constants cancel largely but not exactly.
- Nutation keeps one lunar-node term, a small term at twice the same argument,
  and one cosine term for the obliquity, and is not IAU 2000A. Against ERFA
  `nut06a` over T from -0.25 to 0.25, the nutation in longitude differs by up
  to 1.85 arcsec and the obliquity by up to 0.76 arcsec.
- `nutation_matrix` composes `R1(-(eps0 + deps)) R3(-dpsi) R1(eps0)` with
  active rotation matrices. The exact rotation from the true to the mean
  equator built from the same angles is `R1(eps0) R3(-dpsi) R1(-(eps0 +
  deps))`, which places `eps0 + deps` on the inner R1. The two differ by up to
  13.7 arcsec. `iau2000eq_true_matrix` therefore differs from the transpose of
  ERFA `pnm06a` by up to about 14 arcsec, of which about 1.7 arcsec comes from
  the truncated angles and the rest from the composition.
- The precession matrix is the identity at J2000 and carries no frame bias, so
  `iau2000eq_matrix` and `iau2000eq_true_matrix` map to the J2000 mean equator
  rather than to the ICRF. The frame bias has a maximum matrix element of
  0.017 arcsec.

The module, function and `IAU2000EqAxes` documentation now state these facts,
and `test_mean_equator_matrix_has_no_frame_bias` pins the absence of frame
bias. The coefficients, the nutation terms, the composition, and the reference
frame are unchanged. Replacing the polynomial with the IAU 2006 series,
extending the nutation series, correcting the composition, and deciding whether
the matrices carry frame bias each change the output of the low-precision axes.
Those remain maintainer decisions.

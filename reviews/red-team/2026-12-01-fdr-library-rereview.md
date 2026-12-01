# Red team review: FDR_itu_337 library (re-review)

- **Date:** 2026-12-01
- **Target:** nicklasorte/FDR_itu_337@31d8718 (after the first review's
  fixes and the speed changes)
- **Reviewer:** two independent agents. The interface, edge-case, docs, and
  hygiene reviewer ran fully (MATLAB R2025b Update 4, fresh clone). The
  numerics reviewer couldn't execute MATLAB from its session and reported
  candidate findings from reading the code and from floating-point checks;
  the drafter reproduced those in MATLAB and ran the numerics mutation check
  itself, so **that part isn't independent**. Both agents are the same model
  family as the drafter; a human or a different model should also review the
  library before results built on it go to leadership.
- **Verdict at 31d8718:** ship with fixes. **After the fixes in this change:**
  ship with human review.
- **Prior review:** [2026-12-01-fdr-library.md](2026-12-01-fdr-library.md)

## Summary

The first review's 11 fixes hold. The most serious new problem was a claim:
`fdr_modelii_compat_rev1` was documented as matching the legacy function
except in three cases, but on receiver curves whose outermost points have
falling attenuation it differed by up to 23.4 dB. A new error check also
rejected legitimate measured masks with a few tenths of a dB of in-band
ripple, and masks with a nearly flat inner slope crashed or ran 25 times
slower. All are fixed or documented, with a regression test each.

## Prior findings

| ID | Finding | Status | Evidence |
|---|---|---|---|
| RT-01 | Knee missing from the nodes | Fixed | `test_rt01_*` pass; reviewer re-ran |
| RT-02 | Flat inner slope | Fixed, extended | `[20 5 0]/[45 45 0]` errors `noPassband`; near-flat slopes now covered by RT-13 |
| RT-03 | Window smaller than the curves | Fixed | need − 1e-9 errors, exactly need passes |
| RT-04 | Required offset off a 0 start | Fixed | `[5 5 5.5]` for the review case |
| RT-05 | Positive slopes in compat | Fixed (documented) | warns `positiveSlope`; 6.64 dB difference documented |
| RT-06 | Char and complex inputs | Was partly open; now fixed | open outside `opts` (RT-17) and for integer, single, and sparse options (RT-18) |
| RT-07 | No size guard | Was fixed with two gaps; now fixed | default-grid count (RT-19), compat bypass (RT-20) |
| RT-08 | Docs and messages | Fixed | `tooShort`, `tol_db`, flat-slope warning |
| RT-09 | Oracle and single breakpoints | Fixed | oracle now also has the knees as waypoints and the ripple rule |
| RT-10 | Result depended on other separations | Fixed | `test_f4_result_independent_of_other_separations` |
| RT-11 | `otr_approx_db` read 0 | Fixed | `test_f7_otr_approx_nan` |

## Findings

### RT-15: Drop-in differed from legacy by up to 23.4 dB, undocumented (major) — CONFIRMED

- **Location:** `src/fdr_make_curve_rev1.m` (inferred negative outer slope
  clamped to 0); README "intentional differences" table listed three cases.
- **Evidence:** `(NaN,200,tx_off,[30 20 5 1 0],tx_att,[50 55 30 3 0],-60,[],1)`:
  legacy 43.70, 35.15, 26.61 dB at 50, 100, 200 MHz; compat 49.99, 50.00,
  50.00 dB.
- **Fix:** documented in README and the compat help; the warning now says the
  falling slope was clamped. The clamp stays: the legacy result comes from a
  receiver curve that rises back toward 0 dB far out.
- **Test:** `test_rt15_negative_inferred_slope_warns_and_clamps`.

### RT-16: Masks with in-band ripple rejected (major) — CONFIRMED

- **Location:** `src/fdr_make_curve_rev1.m` knee logic; METHOD.md said the
  legacy function "also errors".
- **Evidence:** `fdr_mask_from_psd_rev1([0 10 20 40 49 50 60 100],
  [70.8 70.6 70.7 70.5 70.4 40 20 10])` gives an innermost 0.2 dB at 10 MHz
  and 0.1 dB at 20 MHz; the library errored `noPassband`; legacy ran.
- **Fix:** an innermost breakpoint below 3 dB (inside the 3 dB passband)
  whose attenuation doesn't fall toward the center is treated as passband
  ripple: 0 dB inside it, with a step at the breakpoint, and warning
  `fdr337:passbandRipple`. 3 dB or more still errors. METHOD.md corrected.
- **Test:** `test_rt16_passband_ripple_mask_runs` (matches the oracle with the
  same rule), `test_rt16_three_db_boundary`.

### RT-13: Nearly flat inner slope crashed or exploded the node count (major) — CONFIRMED by both reviewers

- **Evidence:** `[20 5 0]/[45 44.95 0]` errored
  `MATLAB:griddedInterpolant:NonFiniteInputPtsErrId` (knee underflow);
  `[45 44.9 0]` put the knee at 2.4e-270 MHz with 217,869 template nodes;
  `[20 10 5 0]` with 3.003 dB: 1.03 s for 101 separations.
- **Fix:** the knee may be at most 6 decades inside the innermost breakpoint;
  beyond that, `noPassband` (or passband ripple below 3 dB).
- **Test:** `test_rt13_nearly_flat_inner_slope_errors`,
  `test_rt13_six_decade_limit_boundary`.

### RT-12: Rounding-noise innermost attenuation crashed (minor) — CONFIRMED

- **Evidence:** `fdr_make_curve_rev1([30 10.5 0],[20 3.55e-15 0],[],"TX")`:
  `MATLAB:griddedInterpolant:NonUniqueCompVecsPtsErrId`.
- **Fix:** a knee that rounds onto the breakpoint is the breakpoint; the
  interpolant uses log10(knee) as computed.
- **Test:** `test_rt12_rounding_noise_att1`.

### RT-17: Char and logical still converted outside `opts` (minor) — CONFIRMED

- **Evidence:** `fdr_required_offset_rev1('0123',[0 2 4 6],4)` = 50;
  `fdr_mask_from_psd_rev1([0 1],[0 0.5],'1')` used a 49 dB tolerance;
  `fdr_curve_level_rev1(c,'5')` evaluated 53 MHz.
- **Fix:** `mustBeNumeric` and `mustBeReal` on every numeric argument;
  `badSlope` for char slopes.
- **Test:** `test_rt17_char_logical_rejected_everywhere`.

### RT-18: Integer, single, and sparse options leaked or failed (minor) — CONFIRMED

- **Evidence:** `step_mhz=int32(1)` gave `MATLAB:mixedClasses`;
  `single` options returned single outputs; a vector `TXSlope` in compat gave
  `MATLAB:nonLogicalConditional`.
- **Fix:** all numeric options and curves become full double after checks;
  compat checks slopes are scalars.
- **Test:** `test_rt18_numeric_classes_become_double`.

### RT-19: Default-grid size guard off by one (minor) — CONFIRMED

- **Evidence:** offsets 2.3 MHz, step 0.1, `max_separations = 33` returned 34
  separations.
- **Fix:** the built grid is counted too. **Test:**
  `test_rt19_default_grid_count_exact`.

### RT-20: Compat disabled the size guard (minor) — CONFIRMED

- **Location:** `src/fdr_modelii_compat_rev1.m` passed
  `max(1e6, numel(DeltaFreq))`.
- **Fix:** default guard applies; documented. **Test:**
  `test_rt20_compat_size_guard`.

### RT-21: Near-zero outer slopes didn't warn; CLAUDE.md example warned (minor) — CONFIRMED

- **Evidence:** an outer slope of 1e-9 dB/decade: FDR(200 MHz) = 46.36, 46.98,
  and 50.67 dB at the default, 4000, and 40000 MHz windows, no warning. The
  CLAUDE.md fix example raised `flatOuterSlope` without a slope.
- **Fix:** `fdr337:shallowOuterSlope` for 0 < slope ≤ 10 dB/decade; the
  example now gives a slope. **Test:** `test_rt21_shallow_slope_warns`.

### RT-22: Compat raised `nonMonotonicLevel` twice; identifiers changed (minor) — CONFIRMED

- **Fix:** raised once; the identifier change (`FDR_ModelII_app:*` to
  `fdr337:*`) and the new warnings are documented. **Test:**
  `test_rt22_compat_nonmonotonic_warns_once`.

### RT-23: Empty option fields were inconsistent (minor) — CONFIRMED

- **Fix:** a missing or empty field takes its default, for every field.
  **Test:** `test_rt23_empty_fields_are_defaults`.

### RT-14: Docs overstated exactness (minor) — CONFIRMED

- Help and METHOD said each curve is linear in dB between nodes. It is linear
  in dB against log10 of the offset; the exponential rule is exact across
  steps and accurate elsewhere because of the log fill. Corrected. The main
  path's local `logtrap_db` is now named in the help (reviewer's N12).

### RT-25: Public repo cited a private repo (minor, hygiene) — CONFIRMED

- README and the help of `fdr_sm337_vec_rev1` named a private repository,
  branch, and commit as the port source. Removed; the source is given as a
  rewrite of `FDR_ModelII_vector_rev2` in the public Basic_Functions repo.

### Test gap from the mutation check: default window not tested past the offsets — CONFIRMED (drafter-run)

- Mutant M7 (default window ignores |Δf|) survived the suite. **Test added:**
  `test_m7_default_window_follows_separation`; M7 is now caught.

### Found while fixing: compat left two warnings off (RT-24) — CONFIRMED

- The first version of the RT-21 fix restored only one of three warnings it
  silenced. Caught by the new tests before merging; fixed (full warning state
  saved and restored). **Test:** `test_rt24_compat_restores_warning_state`.

## Checks run

| Check | Result |
|---|---|
| Suite at 31d8718, fresh clone (interface reviewer) | 88/88 pass, 3.7 s |
| Suite after fixes | 103/103 pass (R2025b Update 4) |
| New regression tests against 31d8718 | 12 of 14 fail; `test_m7_*` (a mutation-killer) and `test_rt24_*` (bug from this round) pass on both; `test_rt20_*` excluded (hangs the old compat) |
| Mutation check on the new code (12 mutants, drafter-run) | 9 caught after the M7 test; M1 and M2 (window-edge level correction) and M12 (rounding-noise comparison) survive as equivalent: their effect is below 1e-6 dB, measured against the oracle at the default and at a tight window |
| Drop-in parity, about 35 input sets (reviewer) | within 0.02 dB except RT-05, RT-15, RT-16 (all documented) |
| README speed numbers (reviewer) | 0.348 s, 0.044 s, 1.45 ms measured vs 0.35 s, 0.05 s, about 1.6 ms stated |
| Window dependence at 20 dB/decade, Δf = 1000 MHz (candidate C4) | Refuted: FDR changes < 0.0001 dB from the default window to 1e5 MHz |
| `requiredFilesAndProducts`, `checkcode` | MATLAB only; clean |
| Clearance scan | Private repository reference removed; no markings, credentials, user paths, or system data |

## Not run

- Independent numerics review: the numerics reviewer's MATLAB connection
  failed twice. The drafter reproduced its candidates and ran the mutation
  check; an independent brute-force comparison on the new code paths
  (window clamping, `logtrap_db` underflow, far point) was not repeated by
  someone other than the drafter.
- Reviewer calibration with seeded errors.
- Releases other than R2025b; peak memory.

## Refuted

1 candidate finding dropped (C4, window dependence at 20 dB/decade).

## Lessons

Both reviews found silent wrong results at the edges of the curve model (an
attenuated innermost breakpoint, flat and nearly flat inner slopes, ripple),
and both found that a "same as the legacy function" claim was broader than
the evidence. Proposed for the repo: a `REVIEW.md` rule that every curve-model
branch (knee, ripple, flat, falling outer slope) has an oracle test, and that
every compatibility claim lists the input classes it was tested on.

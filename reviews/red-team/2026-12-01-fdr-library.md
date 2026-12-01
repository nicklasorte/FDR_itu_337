# Red team review: FDR_itu_337 library

- **Date:** 2026-12-01
- **Target:** nicklasorte/FDR_itu_337@ef22cfa (all of `src/`, tests, docs)
- **Reviewer:** two independent agents (numerics and test strength;
  interface, edge cases, docs, and hygiene), each from a fresh clone, running
  MATLAB R2025b Update 4. Both are the same model family as the drafter, so a
  human or a different model should also review this library before results
  built on it go to leadership.
- **Verdict at ef22cfa:** don't ship. **After the fixes in this change:** ship
  with human review.
- **Prior review:** none

## Summary

Two classes of curve gave a wrong FDR with no error or warning. A mask whose
innermost breakpoint is attenuated more than one decade of its inner slope
(including any single-breakpoint mask with an outer slope) was 1 to 1.1 dB
off, sometimes negative. A mask whose two innermost breakpoints have equal
attenuation was up to 18 dB off. A too-small hand-set window returned FDR up to
149 dB too high. Both reviewers found the first defect independently. All
confirmed findings are fixed, and each has a regression test that fails on
ef22cfa.

## Findings

### RT-01: Knee missing from the integration nodes (critical) — CONFIRMED

- **Location:** `src/fdr_node_template_rev1.m:15` (`f_min = c.off(1)/10`)
  with `src/fdr_curve_level_rev1.m:23-25`.
- **Evidence:** TX `[100 10 0]`/`[50 30 0]` against the synthetic receiver,
  window 202 MHz: library minus oracle = −1.1016 dB at Δf = 0, 5, 10, 20,
  and 40 MHz. TX `[5 0]`/`[30 0]` with 20 dB/decade: library FDR(0) =
  −0.395 dB, oracle 0.708 dB, legacy 0.706 dB. TX `[100 10 0]`/`[60 40 0]`:
  +0.51 dB (non-conservative). In the RX role, OTR was 1.05 dB too high.
  Raising `pts_per_decade` to 40,000 didn't change the error.
- **Failure scenario:** a mask given only as a −26 dB bandwidth with a
  20 dB/decade roll-off, the single-breakpoint path that CLAUDE.md documents.
- **Fix:** `fdr_make_curve_rev1` computes the knee
  off₁ × 10^(−att₁/slope_in); `fdr_node_template_rev1` adds ±knee as nodes and
  starts the fill a decade inside it. Error against the oracle is now under
  5e-6 dB on these cases.
- **Failing test:** `tests/test_fdr_redteam_rev1.m`, `test_rt01_*` (4 tests,
  all fail on ef22cfa).

### RT-02: Flat or rising inner slope gave 0 dB only at f = 0 (major) — CONFIRMED

- **Location:** `src/fdr_curve_level_rev1.m:23-24`: `att(1) + 0*(−Inf)` is NaN,
  then `isnan → 0`.
- **Evidence:** level of `[20 5 0]`/`[45 45 0]` at [0 1e-9 0.1 1 5] MHz =
  `[0 45 45 45 45]`. FDR at Δf = [0 10 30] MHz: library `[10.05 34.59 45.14]`,
  oracle `[16.49 16.49 27.04]`. Legacy errors on the same input.
- **Fix:** `fdr337:noPassband` error, with a message that says to add a 0 dB
  breakpoint. The level at f = 0 is set explicitly; NaN is no longer mapped to
  0. A rising inner slope (nonmonotone mask) errors the same way.
- **Failing test:** `test_rt02_flat_inner_slope_errors`,
  `test_rt02_rising_inner_slope_errors`.

### RT-03: Given window smaller than the curves (major) — CONFIRMED

- **Location:** `src/fdr_sm337_vec_rev1.m:96-100`; `fdr_opts_rev1.m` checked
  only "positive scalar".
- **Evidence:** Δf = [0 25 50 100 150 200] MHz with `f_lim_mhz = 100` against
  the default: differences `[0 0 0 2.96 129.27 148.82]` dB, no warning.
- **Fix:** `fdr337:windowTooSmall` when the window is smaller than
  max(largest TX offset, max |Δf| + largest RX offset).
- **Failing test:** `test_rt03_small_window_errors`.

### RT-04: Required offset returned 0 on a grid not starting at 0 (major) — CONFIRMED

- **Location:** `src/fdr_required_offset_rev1.m:33-34`.
- **Evidence:** `fdr_required_offset_rev1((5:30)', 2*(5:30)', [5 10 11])` =
  `[0 0 5.5]`; the curve proves 10 dB only at 5 MHz.
- **Fix:** returns `delta_f_mhz(1)`.
- **Failing test:** `test_rt04_required_offset_first_point`.

### RT-05: Drop-in differed from legacy on positive slopes (minor) — CONFIRMED

- **Location:** `src/fdr_make_curve_rev1.m:39` (`abs(slope)`),
  `src/fdr_modelii_compat_rev1.m`.
- **Evidence:** slopes +60: FDR differs from `FDR_ModelII_vector_rev2` by up to
  6.64 dB; legacy warns, compat didn't. Slopes −60: 0.000 dB difference.
- **Fix:** kept |slope| (a positive slope that makes the spectrum rise again is
  a sign typo), added warning `fdr337:positiveSlope`, and documented the
  difference in README and the help text.
- **Failing test:** `test_rt05_compat_positive_slope_warns`.

### RT-06: Char, complex, and logical inputs converted silently (minor) — CONFIRMED

- **Evidence:** `delta_f_mhz = '5'` returned FDR at 53 MHz;
  `tx_slope_db_dec = '6'` acted as 54 dB/decade; `3+4i` became 5 MHz;
  `fdr_required_offset_rev1(..., '4')` solved for 52 dB; `int32` separations
  errored with `MATLAB:mixedClasses`.
- **Fix:** every option, curve, and requirement is type-checked
  (`fdr337:badOption`, `fdr337:badCurve`, `fdr337:badRequirement`); integers
  convert to double.
- **Failing test:** `test_rt06_option_types`,
  `test_rt06_curve_and_requirement_types`.

### RT-07: No size guard (minor) — CONFIRMED

- **Evidence:** `step_mhz = 1e-7` (about 2.5e8 separations) ran past 140 s and
  grew to 4.3 GB before it was stopped. Legacy has a `gridTooFine` guard.
- **Fix:** `opts.max_separations` (default 1e6) is checked before any
  allocation (`fdr337:tooManySeparations`).
- **Failing test:** `test_rt07_size_guard`. Not run on ef22cfa, because the
  old code hangs on it; that hang is the finding.

### RT-08: Docs and messages (minor) — CONFIRMED

- Help said `fdr_db` is "same size as delta_f_mhz (column)"; it's a column in
  column-major order. README said all errors use `fdr337:`; validators raise
  `MATLAB:validators:*`. `[0]/[0]` raised `offsetsNotDescending`. PSD rounding
  noise (70.8000001) had no tolerance. A 0 dB/decade outer slope made FDR
  depend on the window with no warning.
- **Fix:** help and README corrected; `fdr337:tooShort`; `tol_db` argument for
  `fdr_mask_from_psd_rev1`; warning `fdr337:flatOuterSlope`.
- **Failing test:** `test_rt08_*`.

### RT-09: Test oracle couldn't take single-breakpoint curves (major, test strength) — CONFIRMED

- **Location:** `tests/fdr_sm337_reference_rev1.m:50`.
- **Evidence:** `MATLAB:badsubscript` on `[0.5 0]`/`[26 0]`, so the RT-01 class
  couldn't be checked. The oracle shares the curve model and window, so it
  checks integration only.
- **Fix:** the oracle takes single breakpoints and per-separation windows.
  Closed-form and published-method tests now check the model and the window.

### RT-10: FDR at one separation depended on the others in the call (minor) — CONFIRMED

- **Location:** `src/fdr_sm337_vec_rev1.m:102` (one window from max |Δf|).
- **Evidence:** TX `[5 1 0]`/`[20 0 0]` with 10 dB/decade: FDR at 5 MHz =
  27.956 dB alone, 28.534 dB with 500 MHz in the same call.
- **Fix:** the default window is per separation; numerator and denominator use
  the same window.
- **Failing test:** `test_f4_result_independent_of_other_separations`.

### RT-11: `info.otr_approx_db` read 0 when a bandwidth was NaN (minor) — CONFIRMED

- **Fix:** NaN propagates. **Failing test:** `test_f7_otr_approx_nan`.

## Checks run

| Check | Result |
| --- | --- |
| Suite at ef22cfa, fresh clones (both reviewers) | 60/60 pass |
| Suite after fixes | 87/87 pass (R2025b Update 4); 88/88 after the speed changes |
| New regression tests against ef22cfa | 16 of 20 fail; 4 are guards that pass on both; RT-07 test hangs the old code |
| Mutation check at ef22cfa (16 mutants) | 13 caught; survivors: 1 equivalent, window factor (M6, weak), compat window (M13) |
| Mutants M6 and M13 after fixes | Both caught (`test_f4_default_window_value_closed_form`, `test_f4_compat_window_closed_form`) |
| Brute-force `integral` cross-checks: breakpoint and non-integer separations, 500-point masks, 400 dB/decade, Δf to 1e4 MHz | Agree to 1e-4 dB (outside the RT-01/RT-02 classes) |
| Legacy parity, 15 input sets | 2e-4 dB except RT-01, RT-02, RT-05 |
| `requiredFilesAndProducts` | MATLAB only |
| `checkcode` | Clean |
| Performance: 2000 separations with two 500-point masks | 1.3 s; `max_matrix` blocking verified |
| Clearance scan of repo, tests, and this report | No markings, internal names, or uncleared data; test curves are synthetic |

## Not run

- Behavior on releases other than R2025b.
- Accuracy above about 3000 dB FDR, where the product underflows (errors
  `fdr337:noCoupling`).
- Peak memory measurement (macOS has no `memory()`); estimated 5 to 8
  temporaries of 160 MB at the default `max_matrix`.
- An analytic tail beyond the window for outer slopes of 10 dB/decade or less;
  documented in METHOD.md instead.
- Calibration of the reviewers with seeded errors.

## Refuted

0 candidate findings dropped. Every finding above was reproduced by the
drafter in MATLAB before fixing.

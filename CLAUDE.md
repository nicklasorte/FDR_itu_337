# CLAUDE.md — FDR_itu_337

Foundational MATLAB library for frequency dependent rejection (FDR), Rec.
ITU-R SM.337-6 Annex 1. Other analysis repos pin it as a submodule. Public
repository: public and cleared material only.

## When you use this library from another repo

1. Add it as a submodule in `external/FDR_itu_337`, pinned at a commit.
   Don't copy the files and don't edit them in the other repo. Fix bugs here
   and bump the pin.
2. Call `setup_fdr337_rev1()` once per session.
3. Call `fdr_sm337_vec_rev1(tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, opts)`.
   Pass all separations in one call in `opts.delta_f_mhz`; don't loop over
   separations.
4. To get the separation that meets a required FDR, pass the FDR curve to
   `fdr_required_offset_rev1`. Use a fine grid (for example 0.1 MHz).
5. If the TX spectrum is an absolute EIRP or PSD table, convert it with
   `fdr_mask_from_psd_rev1` first.
6. To update an old script that calls `FDR_ModelII_vector_rev2`, replace the
   name with `fdr_modelii_compat_rev1`. Same inputs and outputs, except the
   documented differences in README ("Replacing FDR_ModelII_vector_rev2"):
   positive or falling outer slopes, ripple and no-passband masks, warning
   identifiers, and the size guard. Check old results that hit any of them.

### Getting the inputs right

- Offsets are one-sided, in MHz, strictly descending, ending at 0.
- Attenuations are positive dB at each offset, ending at 0. Convert
  "dBc" or "dB below peak" masks to positive attenuation. Don't pass
  negative values.
- If a mask is given as bandwidths (for example −3 dB, −20 dB, −40 dB, −60 dB
  bandwidths), halve each bandwidth to get the one-sided offset.
- Masks with a single nonzero breakpoint need an outer slope:
  `opts.tx_slope_db_dec` or `opts.rx_slope_db_dec`.
- If the innermost breakpoint is attenuated (for example "0 dBc in channel,
  45 dB from 5 MHz out" written as `[20 5 0]`/`[45 45 0]`), the curve has no
  path to 0 dB and the call errors `fdr337:noPassband`. Add the channel edge
  as a 0 dB (or 3 dB) breakpoint, and give an outer slope:
  `[20 5.001 5 0]`/`[45 45 0 0]` with `opts.tx_slope_db_dec = -60`.
  Masks with in-band ripple below 3 dB run, with `fdr337:passbandRipple`.
- Leave `opts.f_lim_mhz` empty unless you have a reason; the default is per
  separation. A given window that's too small errors `fdr337:windowTooSmall`.
- Treat warnings as problems to fix: `fdr337:flatOuterSlope` and
  `fdr337:shallowOuterSlope` mean FDR depends on the window;
  `fdr337:nonMonotonicLevel` usually means points out of order;
  `fdr337:passbandRipple` means the passband was flattened to 0 dB.
- FDR is a positive loss in dB. Subtract it from the co-channel interference.
- When outer slopes are shallow, widen `opts.f_lim_mhz` and confirm FDR
  doesn't change.
- Errors use the `fdr337:` prefix. Catch by identifier, not by message.

## Rules for changing this repo

- MATLAB R2025b, base MATLAB only. No toolbox dependencies.
- Version-suffixed files. Don't change the behavior of a `_revN` function
  that other repos use; add `_rev(N+1)` and mark the old one superseded in
  its help text.
- `arguments` blocks, `snake_case`, preallocation, `error()` with an
  `fdr337:` identifier. Fail loudly.
- Every function has unit tests in `tests/`. Before each commit, run
  `run_all_tests` and `checkcode` on every changed file, and fix or justify
  each message.
- Don't relax a test tolerance to make a test pass. Report the failure.
- Test curves are synthetic. Don't commit system data or internal documents.
- Keep `README.md` (API tables) and `docs/METHOD.md` in step with the code.
- Push to `main` when Nick asks; otherwise use a branch.

## Layout

| Path | Contents |
| --- | --- |
| `src/` | Library functions |
| `tests/` | `test_fdr_rev1.m` (equation checks), `test_fdr_api_rev1.m` (interface), `test_fdr_workflow_rev1.m` (PSD masks, legacy compatibility, 7 GHz OOBE example), `test_fdr_published_rev1.m` (3GPP and NTIA published methods), `test_fdr_redteam_rev1.m` (one test per red team finding), `fdr_sm337_reference_rev1.m` (quadrature oracle), `fixture_7ghz_oobe_mask_rev1.m` |
| `reviews/red-team/` | Red team reviews and their findings |
| `tests/legacy/` | `FDR_ModelII_vector_rev2.m`, test-only oracle. Don't call it from `src/`. |
| `examples/` | Runnable examples |
| `docs/METHOD.md` | Equations, curve model, integration method, accuracy checks |
| `setup_fdr337_rev1.m` | Adds `src/` to the path |
| `run_all_tests.m` | Runs the suite and errors on any failure |

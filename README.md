# FDR_itu_337

Vectorized MATLAB implementation of frequency dependent rejection (FDR) from
[Recommendation ITU-R SM.337-6](https://www.itu.int/rec/R-REC-SM.337-6-200810-I/en),
Annex 1, equations (1) to (6). It computes FDR for every frequency separation
in one matrix operation, resolves sub-kHz mask breakpoints without a uniform
grid, and integrates steep mask steps exactly.

Use this repository as the shared FDR code for interference analyses. Pin it
as a git submodule; don't copy the files.

## Quick start

```matlab
setup_fdr337_rev1();                       % add src/ to the path

tx_off_mhz = [22 6.85 2.2 0.45 0.34 0];    % TX emission mask: offsets (MHz)
tx_att_db  = [60 40   20  3    0    0];    % attenuation (dB) at each offset
rx_off_mhz = [24 16 3  1  0.5 0];          % RX selectivity: offsets (MHz)
rx_att_db  = [90 60 40 20 3   0];          % attenuation (dB) at each offset

[fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1( ...
    tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, ...
    struct("delta_f_mhz", 0:0.25:30));

df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, 40);  % MHz for FDR >= 40 dB
```

A runnable version is in
[`examples/example_fdr_basic_rev1.m`](examples/example_fdr_basic_rev1.m).
Every function has full help text: run `help fdr_sm337_vec_rev1`.

## What it computes

$$
\mathrm{FDR}(\Delta f) = 10\log_{10}\frac{\int P(f)\,df}{\int P(f)\,|H(f+\Delta f)|^2\,df}
$$

- $P(f)$ is the transmitter emission spectrum in linear power.
- $|H(f)|^2$ is the receiver selectivity in linear power.
- FDR = OTR + OFR (eq. 3). On-tune rejection (OTR) is FDR at $\Delta f = 0$
  (eq. 4). Off-frequency rejection (OFR) is FDR minus OTR.

FDR is in dB and is nonnegative. Subtract it from the co-channel interference
level (eq. 1): $I = P_t + G_t + G_r - L_b(d) - \mathrm{FDR}(\Delta f)$.

For the method, the curve model, and the accuracy checks, see
[`docs/METHOD.md`](docs/METHOD.md).

## Curve convention

Both curves use the convention of `FDR_ModelII_app` and
`FDR_ModelII_vector_rev2` in
[nicklasorte/Basic_Functions](https://github.com/nicklasorte/Basic_Functions):

| Input | Meaning | Rule |
| --- | --- | --- |
| `*_off_mhz` | One-sided offsets from center, MHz | Strictly descending, last value 0, at least one nonzero offset |
| `*_att_db` | Attenuation below the peak at each offset, dB | Positive, last value 0 |

- Between breakpoints, the level is linear in dB against log10 of the offset.
- Beyond the outermost breakpoint, the level continues at the outer slope
  (dB per decade, sign ignored). Set it with `opts.tx_slope_db_dec` and
  `opts.rx_slope_db_dec`. Empty uses the slope of the last two breakpoints.
  A mask with one nonzero breakpoint needs a slope.
- Inside the innermost breakpoint, the level continues at the slope of the two
  innermost breakpoints until it reaches 0 dB, then stays at 0 dB to the
  center. If the innermost breakpoint is attenuated and that slope doesn't
  bring it to 0 dB within 6 decades inside the breakpoint (flat, rising, or
  nearly flat):
  - below 3 dB (inside the 3 dB passband, as in a measured mask with in-band
    ripple), the region inside it is taken as 0 dB, with a warning
    (`fdr337:passbandRipple`);
  - at 3 dB or more, the curve has no real passband and the call errors
    (`fdr337:noPassband`).
  An innermost attenuation that is only rounding noise (about 1e-14 dB) is
  treated as 0 dB.
- If no outer slope is given and the two outermost points have falling
  attenuation, the outer slope is clamped to 0 dB/decade with a warning.
- Curves are symmetric about center and never go below 0 dB attenuation.

If you have −3/−20/−60 dB bandwidths, halve each bandwidth to get the
one-sided offset: bandwidths 0.2, 0.6, and 4.5 MHz become
`off = [2.25 0.3 0.1 0]`, `att = [60 20 3 0]`.

## From an EIRP or PSD mask

If the transmitter spectrum is a table of absolute levels (for example EIRP
PSD in dBm/MHz against offset from center), convert it first. This is the
workflow in [7GHz_OOBE_FDR](https://github.com/nicklasorte/7GHz_OOBE_FDR):

```matlab
[tx_off_mhz, tx_att_db] = fdr_mask_from_psd_rev1(offset_mhz, eirp_dbm_per_mhz);
opts = struct("delta_f_mhz", abs(tx_freq_mhz - rx_freq_mhz), ...
    "tx_slope_db_dec", -60, "rx_slope_db_dec", -60);
fdr_db = fdr_sm337_vec_rev1(tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, opts);
```

`fdr_mask_from_psd_rev1` errors if any level is above the level at 0 MHz or if
the mask has NaN gaps. Fix the mask; don't take absolute values. For rounding
noise (70.8000001 next to 70.8), pass a tolerance:
`fdr_mask_from_psd_rev1(offset_mhz, level_db, 1e-3)`.

## Replacing `FDR_ModelII_vector_rev2` in existing scripts

`fdr_modelii_compat_rev1` takes the same inputs and returns the same seven
outputs, with the same sizes and sign conventions, as `FDR_ModelII_vector_rev2`.
Change the function name:

```matlab
[FDR_dB,ED,VD,OTR,DeltaFreq,single_fdr_loss,trans_mask] = fdr_modelii_compat_rev1( ...
    app,freq_sep,array_tx_rf,array_rx_if,array_tx_mask,array_rx_loss, ...
    tx_extrap_loss,rx_extrap_loss,Delta_Freq_Step);
```

Results agree with `FDR_ModelII_vector_rev2` to within 0.003 dB on the
7GHz_OOBE_FDR base station example, and they're closer to the exact integral.
Intentional differences, each a bug or trap in the old function:

| Input | `FDR_ModelII_vector_rev2` | `fdr_modelii_compat_rev1` |
| --- | --- | --- |
| Positive slope (for example +60) | Attenuation falls 60 dB/decade beyond the last point, with a warning | Attenuation rises 60 dB/decade; warns `fdr337:positiveSlope` |
| No slope given and the two outermost points have falling attenuation | Extrapolates the falling slope (the curve rises back to 0 dB far out) | Clamps the outer slope to 0 and warns `fdr337:flatOuterSlope`. FDR can differ by 20 dB or more (23 dB in the review case). Give a slope. |
| Innermost point at 3 dB or more with a flat or nearly flat inner slope | Errors inside `griddedInterpolant` | Errors `fdr337:noPassband` with a fix |
| Innermost point below 3 dB with attenuation not falling toward the center (in-band ripple) | Runs, with a warning | Runs; 0 dB inside that point; warns `fdr337:passbandRipple` |
| Warning and error identifiers | `FDR_ModelII_app:*` | `fdr337:*`; update `warning("off", ...)` calls and identifier checks |
| Outer slope 0 or at most 10 dB/decade | No warning | Warns `fdr337:flatOuterSlope` or `fdr337:shallowOuterSlope` |
| Very fine `Delta_Freq_Step` | No limit | Errors above 1e6 separations (`fdr337:tooManySeparations`) |

`single_fdr_loss` is still the value at the nearest grid point. For new code,
call `fdr_sm337_vec_rev1` with `opts.delta_f_mhz` set to the exact separation.

## Functions

All functions are in `src/`. The library's own checks raise errors with the
`fdr337:` prefix. NaN, Inf, and empty curve inputs fail MATLAB's argument
validators first (`MATLAB:validators:*`).

| Function | Purpose |
| --- | --- |
| [`fdr_sm337_vec_rev1`](src/fdr_sm337_vec_rev1.m) | Main entry point. FDR (dB) at every separation, plus OTR and `info`. |
| [`fdr_required_offset_rev1`](src/fdr_required_offset_rev1.m) | Smallest separation (MHz) whose FDR meets a required value and holds at all larger separations. |
| [`fdr_mask_from_psd_rev1`](src/fdr_mask_from_psd_rev1.m) | Converts an absolute PSD or EIRP mask (dB units against offset) to the curve convention. |
| [`fdr_modelii_compat_rev1`](src/fdr_modelii_compat_rev1.m) | Drop-in replacement for `FDR_ModelII_vector_rev2`. |
| [`fdr_logtrap_rev1`](src/fdr_logtrap_rev1.m) | Column-wise integral, exponential (linear in dB) between nodes. |
| [`fdr_opts_rev1`](src/fdr_opts_rev1.m) | Fills defaults for `opts` and checks every field's type and value. |
| [`fdr_check_curve_rev1`](src/fdr_check_curve_rev1.m) | Validates one curve. |
| [`fdr_make_curve_rev1`](src/fdr_make_curve_rev1.m) | Builds the curve struct (breakpoints, slopes, knee). |
| [`fdr_curve_level_rev1`](src/fdr_curve_level_rev1.m) | Attenuation (dB) of a curve struct at any offsets. |
| [`fdr_curve_bandwidth_rev1`](src/fdr_curve_bandwidth_rev1.m) | Two-sided bandwidth (MHz) at a given attenuation, for example 3 dB. |
| [`fdr_node_template_rev1`](src/fdr_node_template_rev1.m) | Integration nodes for one curve. |
| [`setup_fdr337_rev1`](setup_fdr337_rev1.m) | Adds `src/` to the path. |

### `fdr_sm337_vec_rev1` options

| Field | Default | Meaning |
| --- | --- | --- |
| `delta_f_mhz` | `0:step_mhz:(max offset + 1)` | Separations (MHz). Negative values give the same FDR as their absolute value. Duplicates are computed once. Any shape; outputs are columns. |
| `step_mhz` | 1 | Step of the default grid (MHz). |
| `tx_slope_db_dec`, `rx_slope_db_dec` | `[]` | Outer slope (dB per decade, sign ignored). Empty uses the last two breakpoints. |
| `f_lim_mhz` | Per separation: 2 × (max(largest offset, \|Δf\|) + 1) | Integration window, \|f\| ≤ `f_lim_mhz`. The default doesn't depend on the other separations in the call. A given value must hold the TX mask and the RX curve at the largest separation, or the call errors (`fdr337:windowTooSmall`). |
| `pts_per_decade` | 400 | Density of the log-spaced integration nodes. Run time scales with it. 400 keeps every test case within 0.0002 dB of the oracle; 100 is about 3 times faster and within 0.003 dB (worst case: the 7 GHz OOBE mask with 253 breakpoints). |
| `max_matrix` | 2e7 | Largest node-by-separation block held in memory at once. Doesn't change results. |
| `max_separations` | 1e6 | Most separations per call (`fdr337:tooManySeparations`). |

A missing or empty field takes its default (for `delta_f_mhz` that's the
default grid). Every option is type-checked: char, logical, complex, NaN, and
Inf values error with `fdr337:badOption`; integer, single, and sparse values
are converted to full double.

### `fdr_sm337_vec_rev1` outputs

| Output | Meaning |
| --- | --- |
| `fdr_db` | FDR (dB), column, one value per separation |
| `delta_f_mhz` | Separations (MHz), column |
| `otr_db` | On-tune rejection (dB), eq. (4) |
| `info.otr_approx_db` | Eq. (6) approximation with K = 10: max(0, 10 log10(B_T / B_R)); NaN if a bandwidth is undefined |
| `info.b_t_mhz`, `info.b_r_mhz` | 3 dB bandwidths (MHz), two-sided |
| `info.n_nodes` | Integration nodes per separation |
| `info.f_lim_mhz` | Integration window per separation (MHz), column |

### Warnings

| Identifier | Meaning |
| --- | --- |
| `fdr337:nonMonotonicLevel` | A curve's attenuation rises toward the center somewhere. Usually a typo. |
| `fdr337:flatOuterSlope` | The outer slope is 0 dB/decade (given, or clamped from falling outermost points), so FDR depends on the window. Give an outer slope. |
| `fdr337:shallowOuterSlope` | The outer slope is at most 10 dB/decade, so FDR keeps changing as the window widens. |
| `fdr337:passbandRipple` | The innermost breakpoint is below 3 dB and doesn't fall toward the center; the region inside it is taken as 0 dB. |
| `fdr337:positiveSlope` | `fdr_modelii_compat_rev1` got a positive slope (see the table above). |

## Speed

On an Apple M-series Mac in R2025b: 0.35 s for 2501 separations against the
253-breakpoint 7 GHz OOBE mask, 0.05 s for 301 separations with 6-point
curves, and about 1.6 ms for a single separation. For large sweeps, put every
separation in one call; for repeated single-separation calls (Monte Carlo),
the per-call overhead is small. Lower `pts_per_decade` for more speed (see the
options table).

## Use it from another repository

```bash
git submodule add https://github.com/nicklasorte/FDR_itu_337 external/FDR_itu_337
```

```matlab
run(fullfile(repo_root, "external", "FDR_itu_337", "setup_fdr337_rev1.m"));
```

Pin the submodule at a commit, and record that commit with any result you
report.

## Tests

```matlab
run_all_tests              % or: runtests("tests")
```

The suite has 103 tests in five files:

| File | What it checks |
| --- | --- |
| `test_fdr_rev1.m` | Equation (2) against an independent adaptive-quadrature oracle, a closed form for power-law curves, sub-kHz breakpoints, equations (3), (4), and (6), convergence, symmetry, and each function's errors |
| `test_fdr_api_rev1.m` | Setup, the example, input shapes, default grid and window, `info` |
| `test_fdr_workflow_rev1.m` | PSD masks, agreement with `FDR_ModelII_vector_rev2` (vendored in `tests/legacy/` as a test-only oracle), and the 7GHz_OOBE_FDR base station mask |
| `test_fdr_published_rev1.m` | Closed forms and conventions published by others: 3GPP TR 36.942 ACIR, NTIA TM 09-461 co-channel FDR, NTIA Report 15-516 filter-point masks |
| `test_fdr_redteam_rev1.m` | One or more regression tests per finding of the [red team review](reviews/red-team/2026-12-01-fdr-library.md) and the [re-review](reviews/red-team/2026-12-01-fdr-library-rereview.md) |

GitHub Actions runs the suite on R2025b on every push.

## Requirements

- MATLAB R2025b. No toolboxes.

## Source and history

Ported from a vectorized rewrite of `FDR_ModelII_vector_rev2` in
nicklasorte/Basic_Functions (same curve convention). Changes since the
port:

- Segments integrate as exponentials instead of with the trapezoidal rule,
  which read FDR up to 0.12 dB low on masks with steep channel-edge steps.
- Fixes from the red team review of December 1, 2026: knee nodes for
  attenuated innermost breakpoints (FDR was up to 1.1 dB off), an error for
  masks with no passband (was up to 18 dB off), window and size guards, the
  per-separation default window, and type checks on every input.
- Fixes from the re-review the same day: passband-ripple handling, the
  6-decade knee limit, shallow-slope warnings, documented legacy differences
  (up to 23 dB on falling outer slopes), and type and class checks on every
  argument.

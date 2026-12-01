# FDR_itu_337

Vectorized MATLAB implementation of frequency dependent rejection (FDR) from
[Recommendation ITU-R SM.337-6](https://www.itu.int/rec/R-REC-SM.337-6-200810-I/en),
Annex 1, equations (2) to (6). It computes FDR for every frequency separation
in one matrix operation, and it resolves sub-kHz mask breakpoints without a
uniform grid.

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

`fdr_mask_from_psd_rev1` errors if the peak isn't at 0 MHz or if the mask has
NaN gaps. Fix the mask; don't take absolute values.

## Replacing `FDR_ModelII_vector_rev2` in existing scripts

`fdr_modelii_compat_rev1` takes the same inputs and returns the same outputs
as `FDR_ModelII_vector_rev2`. Change the function name and nothing else:

```matlab
[FDR_dB,ED,VD,OTR,DeltaFreq,single_fdr_loss,trans_mask] = fdr_modelii_compat_rev1( ...
    app,freq_sep,array_tx_rf,array_rx_if,array_tx_mask,array_rx_loss, ...
    tx_extrap_loss,rx_extrap_loss,Delta_Freq_Step);
```

Results agree with `FDR_ModelII_vector_rev2` to within 0.003 dB on the
7GHz_OOBE_FDR base station example, and they're closer to the exact integral.
`single_fdr_loss` is still the value at the nearest grid point, as before. For
new code, call `fdr_sm337_vec_rev1` with `opts.delta_f_mhz` set to the exact
separation instead.

## What it computes

$$
\mathrm{FDR}(\Delta f) = 10\log_{10}\frac{\int P(f)\,df}{\int P(f)\,|H(f+\Delta f)|^2\,df}
$$

- $P(f)$ is the transmitter emission spectrum in linear power.
- $|H(f)|^2$ is the receiver selectivity in linear power.
- FDR = OTR + OFR (eq. 3). On-tune rejection (OTR) is FDR at $\Delta f = 0$
  (eq. 4). Off-frequency rejection (OFR) is FDR minus OTR.

FDR is in dB and is nonnegative. Subtract it from the co-channel interference
level: $I = P_t + G_t + G_r - L_p - \mathrm{FDR}(\Delta f)$.

For the method, the curve model, and the accuracy checks, see
[`docs/METHOD.md`](docs/METHOD.md).

## Curve convention

Both curves use the convention of `FDR_ModelII_app` and
`FDR_ModelII_vector_rev2` in
[nicklasorte/Basic_Functions](https://github.com/nicklasorte/Basic_Functions):

| Input | Meaning | Rule |
| --- | --- | --- |
| `*_off_mhz` | One-sided offsets from center, MHz | Strictly descending, last value 0 |
| `*_att_db` | Attenuation at each offset, dB | Positive, last value 0 |

- Between breakpoints, the level is linear in dB against log10 of the offset.
- Beyond the outermost breakpoint, the level continues at the outer slope
  (dB per decade). Set it with `opts.tx_slope_db_dec` and
  `opts.rx_slope_db_dec`. If you leave it empty, the slope of the last two
  breakpoints is used.
- Curves are symmetric about center and never go below 0 dB attenuation.

## Functions

All functions are in `src/`. Errors use the `fdr337:` identifier prefix.

| Function | Purpose |
| --- | --- |
| [`fdr_sm337_vec_rev1`](src/fdr_sm337_vec_rev1.m) | Main entry point. FDR (dB) at every separation, plus OTR and `info`. |
| [`fdr_required_offset_rev1`](src/fdr_required_offset_rev1.m) | Smallest separation (MHz) whose FDR meets a required value, holding at all larger separations. |
| [`fdr_mask_from_psd_rev1`](src/fdr_mask_from_psd_rev1.m) | Converts an absolute PSD or EIRP mask (dB units against offset) to the curve convention. |
| [`fdr_modelii_compat_rev1`](src/fdr_modelii_compat_rev1.m) | Drop-in replacement for `FDR_ModelII_vector_rev2` (same inputs and outputs). |
| [`fdr_logtrap_rev1`](src/fdr_logtrap_rev1.m) | Column-wise integral, exponential (linear in dB) between nodes. |
| [`fdr_opts_rev1`](src/fdr_opts_rev1.m) | Fills defaults for `opts` and rejects unknown fields. |
| [`fdr_check_curve_rev1`](src/fdr_check_curve_rev1.m) | Validates one curve. |
| [`fdr_make_curve_rev1`](src/fdr_make_curve_rev1.m) | Builds the curve struct used internally. |
| [`fdr_curve_level_rev1`](src/fdr_curve_level_rev1.m) | Attenuation (dB) of a curve struct at any offsets. |
| [`fdr_curve_bandwidth_rev1`](src/fdr_curve_bandwidth_rev1.m) | Two-sided bandwidth (MHz) at a given attenuation, for example 3 dB. |
| [`fdr_node_template_rev1`](src/fdr_node_template_rev1.m) | Integration nodes for one curve. |
| [`setup_fdr337_rev1`](setup_fdr337_rev1.m) | Adds `src/` to the path. |

### `fdr_sm337_vec_rev1` options

| Field | Default | Meaning |
| --- | --- | --- |
| `delta_f_mhz` | `0:step_mhz:(max offset + 1)` | Separations (MHz). Negative values give the same FDR as their absolute value. Duplicates are computed once. |
| `step_mhz` | 1 | Step of the default grid (MHz). |
| `tx_slope_db_dec`, `rx_slope_db_dec` | `[]` | Outer slope (dB per decade). Empty uses the last two breakpoints. |
| `f_lim_mhz` | 2 × (largest offset or separation + 1) | Integration window, $\lvert f\rvert \le$ `f_lim_mhz`. |
| `pts_per_decade` | 400 | Density of the log-spaced integration nodes. |
| `max_matrix` | 2e7 | Largest node-by-separation block held in memory at once. Doesn't change results. |

### `fdr_sm337_vec_rev1` outputs

| Output | Meaning |
| --- | --- |
| `fdr_db` | FDR (dB), column, one value per separation |
| `delta_f_mhz` | Separations (MHz), column |
| `otr_db` | On-tune rejection (dB), eq. (4) |
| `info.otr_approx_db` | Eq. (6) approximation with K = 10: max(0, 10 log10(B_T / B_R)) |
| `info.b_t_mhz`, `info.b_r_mhz` | 3 dB bandwidths (MHz) |
| `info.n_nodes` | Integration nodes per separation |
| `info.f_lim_mhz` | Integration window used (MHz) |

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

The suite has 60 tests. It checks equation (2) against an independent
adaptive-quadrature oracle, against a closed form for power-law curves, on
masks with sub-kHz breakpoints, and on the 7GHz_OOBE_FDR base station OOBE
mask. It checks equations (3), (4), and (6), agreement with
`FDR_ModelII_vector_rev2` (vendored in `tests/legacy/` as a test-only oracle),
convergence, symmetry, and every input error. GitHub Actions runs the suite
on R2025b on every push.

## Requirements

- MATLAB R2025b. No toolboxes.

## Source

Ported from `fdr_sm337_vec_rev1` in nicklasorte/2dot7_agent_retuning (branch
`fdr-sm337`, commit `3f35f3c`). That code was ported from
`FDR_ModelII_vector_rev2` in nicklasorte/Basic_Functions. One change: segments
integrate as exponentials instead of with the trapezoidal rule. The
trapezoidal rule read FDR up to 0.12 dB low on masks with steep channel-edge
steps.

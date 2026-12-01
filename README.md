# FDR_itu_337

MATLAB functions for **frequency-dependent rejection (FDR)** following
**ITU-R SM.337** (Frequency and distance separations), Annex 1:

```
FDR(Δf) = 10·log10( ∫ P(f) df / ∫ P(f) |H(f + Δf)|² df ) = OTR + OFR(Δf)
```

- `P(f)`: transmitter power spectral density.
- `H(f)`: receiver selectivity.
- `Δf`: transmitter center frequency minus receiver tuned frequency.
- OTR (on-tune rejection) is FDR at Δf = 0; OFR (off-frequency rejection)
  is the rest.

Public sources only. MATLAB R2025b (Signal Processing Toolbox for `butter`
and `freqs`).

## Functions

| Function | What it does |
|---|---|
| `src/tx_spectrum_rev1.m` | Transmitter PSD: `rect`, ITU-R SM.1541 space-service OOB mask (`sm1541_space`), 47 CFR 25.202(f) limits (`fcc25202f`) |
| `src/rx_selectivity_rev1.m` | Receiver selectivity: `ideal`, analog `butterworth` of any order, or a measured `table` |
| `src/fdr_rev1.m` | FDR, OTR, OFR, and the fraction of transmitter power admitted, for one or many Δf |

## Example

```matlab
addpath('src')
tx = tx_spectrum_rev1([], 'rect', 10);                       % 10 MHz carrier
rx = rx_selectivity_rev1([], 'butterworth', 1, 'order', 6);  % 1 MHz receiver
o  = fdr_rev1([], tx, rx, 5.5);                              % tuned 0.5 MHz below the carrier edge
o.fdr_db                                                     % 24.945 dB
```

## Tests

`tests/run_all_tests.m` runs the `matlab.unittest` suite. Expected values are
worked by hand (or by independent quadrature) in comments beside each
assertion.

## Used by

- `nicklasorte/1435MHz_AMT_SkyTerra`: FDR what-ifs for SkyTerra Next into AMT
  receivers (vendored at a pinned commit under `external/FDR_itu_337`).

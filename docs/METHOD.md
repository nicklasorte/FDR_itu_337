# Method

This page describes how `fdr_sm337_vec_rev1` evaluates Recommendation ITU-R
SM.337-6, Annex 1, and how the tests show that the results are right.

## Equations implemented

| SM.337-6 Annex 1 | What the code does |
| --- | --- |
| Eq. (2) | `fdr_db`: FDR at each separation, by numerical integration |
| Eq. (3) | FDR = OTR + OFR. OFR is `fdr_db - otr_db`. |
| Eq. (4) | `otr_db`: FDR at Δf = 0 |
| Eq. (6), K = 10 | `info.otr_approx_db`: max(0, 10 log10(B_T / B_R)) |

The pulse form of eq. (6) (K = 20) isn't implemented. It applies to pulse
spectra, not to emission masks, and the language versions of SM.337-6 differ
on K for non-coherent signals.

## Curve model

Each curve is a set of breakpoints (offset in MHz, attenuation in dB):

1. Between breakpoints, the attenuation is linear in dB against
   log10(|offset|).
2. Beyond the outermost breakpoint, it grows at the outer slope in dB per
   decade (given, or the slope of the last two breakpoints).
3. Inside the innermost nonzero breakpoint, it continues at the slope of the
   two innermost breakpoints. When the innermost breakpoint is at 0 dB, the
   curve is flat at 0 dB in the passband.
4. Attenuation is clamped at 0 dB. A curve never has gain.
5. Curves are symmetric about center.

The level is converted to linear power with 10^(−A/10) before integration.

## Integration

Equation (2) needs two integrals over |f| ≤ `f_lim_mhz`:

- The numerator is the transmitter power, integrated once.
- The denominator is the coupled power, integrated once per separation.

The code integrates on a nonuniform node set. For each separation, the
nodes are:

- every transmitter breakpoint (both signs) and a log-spaced fill around the
  transmitter center, and
- every receiver breakpoint and a log-spaced fill around the receiver center,
  shifted to −Δf, where |H(f + Δf)|² peaks.

Each segment between two nodes integrates as an exponential, that is, linear
in dB (`fdr_logtrap_rev1`): h × (y₂ − y₁) / ln(y₂ / y₁). This is exact when
the level is linear in dB across the segment, which holds across a steep mask
step. The trapezoidal rule doesn't: across a 52 dB drop in 0.1 MHz it counts
about six times the true power in that segment. On the 7GHz_OOBE_FDR base
station mask, that error read FDR up to 0.12 dB low at 75 to 90 MHz, where the
extra in-band power couples through the receiver skirt. With exponential
segments, the error against the quadrature oracle is under 0.0002 dB.

This node set resolves breakpoints a few hundred Hz from center next to a
window of tens of MHz. A uniform grid needs
millions of samples for the same case. Every separation has the same number
of nodes, so all separations integrate as one matrix. The `max_matrix` option
splits the matrix into blocks to bound memory; it doesn't change the results.

Built-ins considered: `conv` and `xcorr` need a uniform grid at the finest
breakpoint spacing. `integral` is exact but loops over separations. `trapz`
is linear between nodes and takes one x vector for all columns.

## Default window

The default integration window is 2 × (largest breakpoint offset or
separation + 1 MHz). This matches `FDR_ModelII_vector_rev2`. Power beyond
the window is ignored. For curves with shallow outer slopes, widen the window
with `opts.f_lim_mhz` and check that FDR doesn't change.

## Accuracy checks in the tests

| Check | Tolerance |
| --- | --- |
| Eq. (2) against `tests/fdr_sm337_reference_rev1.m`, an independent adaptive-quadrature oracle with its own curve evaluator | 0.001 dB |
| Same, on a mask with sub-kHz inner breakpoints, in under 5 s | 0.001 dB |
| Eq. (2) at Δf = 0 against a closed form for power-law curves | 0.001 dB |
| Eq. (6): near-rectangular curves give OTR = max(0, 10 log10(B_T/B_R)) | 0.02 dB |
| Eq. (3): with a very narrow receiver, OFR equals the emission mask | 0.01 dB |
| Ten times the node density changes FDR by less than | 0.001 dB |
| 7GHz_OOBE_FDR base station mask against the oracle at 0 and 125 MHz | 0.001 dB |
| Against `FDR_ModelII_vector_rev2` (`tests/legacy/`), synthetic curves and the 7 GHz OOBE example | 0.05 dB |
| `fdr_logtrap_rev1` on an exponential segment | 1e-12 relative |

## Required separation

`fdr_required_offset_rev1` inverts an FDR curve. It takes the envelope from
the right (the FDR that holds at a separation and every larger one), so a
local dip in FDR can't give a separation that fails further out. It
interpolates linearly between grid points, so use a grid step finer than the
precision you need.

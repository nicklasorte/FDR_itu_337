# Method

This page describes how `fdr_sm337_vec_rev1` evaluates Recommendation ITU-R
SM.337-6, Annex 1, and how the tests show that the results are right.

## Equations implemented

| SM.337-6 Annex 1 | What the code does |
| --- | --- |
| Eq. (1) | Not computed; FDR is the term you subtract: I = Pt + Gt + Gr − Lb(d) − FDR(Δf) |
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
   two innermost breakpoints (the outer slope, for a curve with one nonzero
   breakpoint) until it reaches 0 dB. That offset is the knee:
   knee = off₁ × 10^(−att₁ / slope_in). Inside the knee the curve is flat at
   0 dB down to the center. When the innermost breakpoint is already at 0 dB,
   the knee is that breakpoint.
4. If the innermost breakpoint is attenuated and the inner slope is zero or
   negative, or so shallow that the knee is more than 6 decades inside the
   breakpoint, the curve never reaches (or never usefully reaches) its own
   0 dB on-tune point. A slope just above flat put the knee at 1e-270 MHz,
   built over 200000 nodes, or underflowed and crashed. If the innermost
   attenuation is below 3 dB (inside the 3 dB passband, as in a measured mask
   with in-band ripple), the region inside it is taken as 0 dB with a step at
   the breakpoint, and the call warns `fdr337:passbandRipple`; at 3 dB or more
   it errors `fdr337:noPassband`. An innermost attenuation that is only
   rounding noise (about 1e-14 dB) is treated as 0 dB. The library
   errors (`fdr337:noPassband`) instead of guessing; add a breakpoint where the
   attenuation reaches 0 dB or a few dB. `FDR_ModelII_vector_rev2` also errors
   on flat inner slopes, but it runs on rippled masks.
5. Attenuation is clamped at 0 dB. A curve never has gain. An inferred outer
   slope that would reduce attenuation (falling outermost points) is set to 0
   with a warning.
6. Curves are symmetric about center.

The level is converted to linear power with 10^(−A/10) before integration.

## Integration

Equation (2) needs two integrals over |f| ≤ `f_lim_mhz`:

- The numerator is the transmitter power, integrated once.
- The denominator is the coupled power, integrated once per separation.

The code integrates on a nonuniform node set. For each separation, the
nodes are:

- every transmitter breakpoint and the transmitter knee (both signs), and a
  log-spaced fill around the transmitter center that starts a decade inside
  the smaller of the knee and the innermost breakpoint, and
- the same for the receiver, shifted to −Δf, where |H(f + Δf)|² peaks,
- clamped to that separation's window.

Every point where either curve's slope changes is then a node. The knee
matters: without it, a mask whose innermost breakpoint is attenuated more than
one decade of its inner slope (for example a single breakpoint at 26 dB with a
20 dB/decade slope) has no nodes in its passband, and FDR came out 1 to 1.1 dB
wrong in either direction. Raising `pts_per_decade` doesn't fix that, because
the fill never reaches inside the knee (red team review RT-01).

Each segment between two nodes integrates as an exponential, that is, linear
in dB against f (`fdr_logtrap_rev1`): h × (y₂ − y₁) / ln(y₂ / y₁). This is
exact when the level is linear in dB against f across the segment. The curve
model is linear in dB against log10 of the offset, so the rule is exact only
in the limit of short segments; across a steep step (a short segment with a
large drop) it is effectively exact, and elsewhere the log-spaced fill keeps
the curvature error small (see the density table under Speed). The trapezoidal rule doesn't: across a 52 dB drop in 0.1 MHz it counts
about six times the true power in that segment. On the 7GHz_OOBE_FDR base
station mask, that error read FDR up to 0.12 dB low at 75 to 90 MHz, where the
extra in-band power couples through the receiver skirt. With exponential
segments, the error against the quadrature oracle is under 0.0002 dB.

This node set resolves breakpoints a few hundred Hz from center next to a
window of tens of MHz. A uniform grid needs
millions of samples for the same case. Every separation has the same number
of nodes, so all separations integrate as one matrix. The `max_matrix` option
splits the matrix into blocks to bound memory; it doesn't change the results.

## Speed

Per separation, only the cross terms are evaluated: the TX level at the RX
nodes and the RX level at the TX nodes. The TX level at the TX nodes and the
RX level at the RX nodes are computed once per call. Each curve evaluation is
one `griddedInterpolant` lookup in log10(offset); the interpolant holds the
knee, the breakpoints, and a far point on the outer slope, so it reproduces
the curve model exactly. Both integrals are taken from dB values directly,
segment = h · y_max · (1 − e^(−E))/E with E = (ln 10/10)·|ΔA|, which needs
one exponential per segment, no logarithm, and no branches. Together these
made the code about 2 times faster with results unchanged to 1e-11 dB.
Cost then scales with the number of nodes, set by `pts_per_decade`.

| `pts_per_decade` | Worst error against the oracle (test cases) | Time, 2501 separations, 7 GHz OOBE mask |
| --- | --- | --- |
| 50 | 0.0047 dB | 0.075 s |
| 100 | 0.0025 dB | 0.11 s |
| 200 | 0.0007 dB | 0.19 s |
| 400 (default) | 0.0002 dB | 0.34 s |

Built-ins considered: `conv` and `xcorr` need a uniform grid at the finest
breakpoint spacing. `integral` is exact but loops over separations. `trapz`
is linear between nodes and takes one x vector for all columns.

## Window

Power outside |f| ≤ window is ignored in both integrals; the numerator and
denominator use the same window.

- **Default:** per separation, 2 × (max(largest breakpoint offset, |Δf|) +
  1 MHz). For a single separation this matches `FDR_ModelII_vector_rev2`. It
  doesn't depend on the other separations in the call. With a single window
  for the whole call, FDR at 5 MHz moved 0.58 dB when 500 MHz was added to
  the same call (outer slope 10 dB/decade).
- **Given (`opts.f_lim_mhz`):** one window for every separation. It must
  hold the TX mask and the RX curve at the largest separation
  (max(largest TX offset, max |Δf| + largest RX offset)), or the call errors.
  A too-small window used to return FDR up to 149 dB too high.

At outer slopes of 10 dB/decade or less, the power beyond the window doesn't
converge (the integral of f^−1 or slower grows without bound), so FDR keeps
changing as the window widens. Use realistic outer slopes (20 dB/decade or
more), and for shallow slopes check FDR against a wider `f_lim_mhz`. A slope
of exactly 0 raises `fdr337:flatOuterSlope`.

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
| Single-breakpoint and attenuated-innermost masks against the oracle (TX and RX roles) | 0.001 dB |
| Default and compat windows against a closed form with shallow slopes | 0.0001 dB |
| 3GPP TR 36.942 ACIR, exact for stepped masks with 1e-9 MHz steps | 0.001 dB |
| NTIA TM 09-461 co-channel FDR = max(0, 10 log10(B_tx/B_rx)), 2000 dB/decade skirts | 0.05 dB |
| NTIA Report 15-516 filter-point masks against the oracle | 0.001 dB |

The oracle (`tests/fdr_sm337_reference_rev1.m`) re-implements the same curve
model with its own code and integrates with `integral` between every kink, so
it checks the integration, not the curve model or the window. The closed-form
and published-method tests check those.

## Required separation

`fdr_required_offset_rev1` inverts an FDR curve. It takes the envelope from
the right (the FDR that holds at a separation and every larger one), so a
local dip in FDR can't give a separation that fails further out. If the first
point on the curve already meets the requirement, it returns that point's
separation (0 only when the curve starts at 0 MHz). It interpolates linearly
between grid points, so use a grid step finer than the precision you need.

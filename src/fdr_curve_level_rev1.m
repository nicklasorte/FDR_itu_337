function a = fdr_curve_level_rev1(c, f)
%FDR_CURVE_LEVEL_REV1 Attenuation (dB) of a curve model at any offsets.
%
%   a = fdr_curve_level_rev1(c, f)
%
%   Evaluates the curve struct c from fdr_make_curve_rev1 at the offsets f
%   (MHz, any size, either sign) and returns the attenuation a (dB, >= 0)
%   with the same size as f. The curve is symmetric, so f and -f give the
%   same level.
%
%   Regions (x = log10(|f|)):
%     f = 0                  0 dB (the on-tune point)
%     |f| <= c.knee          0 dB (passband)
%     c.knee < |f| < off(1)  inner slope extended inward from the innermost
%                            breakpoint
%     off(1) <= |f| <= end   linear in dB against x between breakpoints
%     |f| > off(end)         outer slope beyond the outermost breakpoint
%   Attenuation is never negative (no gain).
%
%   Method: one lookup in the interpolant c.F that fdr_make_curve_rev1
%   builds (knee, breakpoints, and a far point on the outer slope, linear
%   in log10 offset). f = 0 is mapped to realmin, which falls below the
%   knee and returns 0 dB, so no -Inf or NaN can occur.
%   Built-ins considered: interp1 with "extrap" would extend the outer
%   segments with their own slopes, not the given outer slope; the far
%   point in c.F carries the outer slope instead.
%
%   See also fdr_make_curve_rev1.

arguments
    c (1,1) struct
    f {mustBeNumeric, mustBeReal, mustBeFinite}   % no char: '5' is not 53 MHz
end
a = c.F(log10(max(abs(double(full(f))), realmin)));
end

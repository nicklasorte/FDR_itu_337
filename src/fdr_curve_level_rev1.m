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
%   Attenuation is never negative (no gain), so the result is clamped at 0.
%
%   Built-ins considered: interp1 with "linear" handles the middle region;
%   its "extrap" option would extend the outer segments with their own
%   slopes, not with the given outer slope, so the two ends are written out.
%
%   See also fdr_make_curve_rev1.

arguments
    c (1,1) struct
    f double {mustBeFinite}
end
x = log10(abs(f));                  % -Inf at f = 0; handled below
a = zeros(size(f));                 % default 0 dB covers f = 0 and the passband

lo = abs(f) > 0 & x < c.logf(1);    % inside the innermost breakpoint
hi = x > c.logf(end);               % beyond the outermost breakpoint
mid = ~lo & ~hi & abs(f) > 0;       % between breakpoints (inclusive)

if numel(c.off) >= 2
    a(mid) = interp1(c.logf, c.att, x(mid), "linear");
else
    a(mid) = c.att(1);              % single breakpoint: only |f| = off(1)
end
% Inner extension. For |f| below the knee this goes negative and the clamp
% below sets it to 0 dB. It is never evaluated at f = 0, where 0 * -Inf
% would be NaN (the cause of red team finding RT-02).
a(lo) = c.att(1) + c.slope_in * (x(lo) - c.logf(1));
a(hi) = c.att(end) + c.slope * (x(hi) - c.logf(end));

a(a < 0) = 0;                       % no gain
end

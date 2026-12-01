function a = fdr_curve_level_rev1(c, f)
%FDR_CURVE_LEVEL_REV1 Attenuation (dB) of a curve model at offsets f.
%   a = fdr_curve_level_rev1(c, f) evaluates the curve from
%   fdr_make_curve_rev1 at offsets f (MHz, any size; symmetric about 0).
%   The level is linear in dB against log10(|f|) between breakpoints,
%   continues at c.slope beyond the outermost point and at c.slope_in
%   inside the innermost point, and is clamped at 0 dB (no gain).

arguments
    c (1,1) struct
    f double
end
x = log10(abs(f));                  % -Inf at f = 0, clamped below
a = zeros(size(f));
lo = x < c.logf(1);
hi = x > c.logf(end);
mid = ~lo & ~hi;
if numel(c.off) >= 2
    a(mid) = interp1(c.logf, c.att, x(mid), "linear");
else
    a(mid) = c.att(1);
end
a(lo) = c.att(1) + c.slope_in * (x(lo) - c.logf(1));
a(hi) = c.att(end) + c.slope * (x(hi) - c.logf(end));
a(a < 0 | isnan(a)) = 0;
end

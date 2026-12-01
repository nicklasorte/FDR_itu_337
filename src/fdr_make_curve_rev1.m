function c = fdr_make_curve_rev1(off, att, slope_db_dec, tag)
%FDR_MAKE_CURVE_REV1 Curve model used by fdr_sm337_vec_rev1.
%   c = fdr_make_curve_rev1(off, att, slope_db_dec, tag) takes a checked
%   curve (offsets descending to 0, attenuation ending at 0) and returns
%   a struct with the nonzero breakpoints in ascending order:
%     c.off, c.att, c.logf   breakpoints (MHz, dB, log10 MHz)
%     c.slope                attenuation increase per decade beyond the
%                            outermost point: abs(slope_db_dec), or the
%                            slope of the last two points when empty
%     c.slope_in             slope of the first two points, used inside
%                            the innermost point (clamped at 0 dB)

arguments
    off (1,:) double
    att (1,:) double
    slope_db_dec double = []
    tag (1,1) string = "curve"
end
if nargin < 3
    slope_db_dec = [];
end
if nargin < 4
    tag = "curve";
end
keep = off > 0;
c.off = fliplr(off(keep));
c.att = fliplr(att(keep));
c.logf = log10(c.off);
if isempty(slope_db_dec)
    if numel(c.off) < 2
        error("fdr337:needSlope", ...
            "%s curve has one breakpoint; give a slope.", tag);
    end
    c.slope = (c.att(end) - c.att(end-1)) / (c.logf(end) - c.logf(end-1));
else
    if ~(isscalar(slope_db_dec) && isfinite(slope_db_dec))
        error("fdr337:badSlope", "%s slope must be a finite scalar.", tag);
    end
    c.slope = abs(slope_db_dec);
end
if numel(c.off) >= 2
    c.slope_in = (c.att(2) - c.att(1)) / (c.logf(2) - c.logf(1));
else
    c.slope_in = c.slope;
end
end

function c = fdr_make_curve_rev1(off, att, slope_db_dec, tag)
%FDR_MAKE_CURVE_REV1 Build the curve model used by fdr_sm337_vec_rev1.
%
%   c = fdr_make_curve_rev1(off, att, slope_db_dec, tag)
%
%   Takes a checked curve (see fdr_check_curve_rev1: offsets descending to
%   0 MHz, attenuation ending at 0 dB) and returns a struct that
%   fdr_curve_level_rev1 can evaluate at any offset.
%
%   Inputs:
%     off           offsets (MHz), descending, ending at 0
%     att           attenuation (dB, positive), ending at 0
%     slope_db_dec  outer slope in dB per decade (sign ignored, so -60 and
%                   60 are the same), or [] to use the slope of the two
%                   outermost points
%     tag           label for messages, for example "TX"
%
%   Output struct c (the 0 MHz point is dropped; breakpoints ascending):
%     c.off       nonzero breakpoint offsets (MHz), ascending
%     c.att       attenuation at each breakpoint (dB)
%     c.logf      log10(c.off), cached for interpolation
%     c.slope     attenuation increase per decade beyond the outermost
%                 breakpoint (dB/decade, >= 0)
%     c.slope_in  attenuation increase per decade between the two innermost
%                 breakpoints; the level keeps this slope inside the
%                 innermost breakpoint until it reaches 0 dB
%     c.knee      offset (MHz) where that inner extension reaches 0 dB. The
%                 curve is flat at 0 dB inside it. Equals c.off(1) when the
%                 innermost breakpoint is already at 0 dB. At most 6
%                 decades inside the innermost breakpoint (else noPassband).
%     c.log_knee  log10(c.knee), kept exactly as computed
%     c.F         griddedInterpolant of attenuation (dB) against
%                 log10(offset). It holds the whole curve model: the knee
%                 (0 dB), the breakpoints, and a point 30 decades past the
%                 outermost breakpoint on the outer slope, with nearest-value
%                 extrapolation (0 dB inside the knee). One lookup evaluates
%                 any offset, which is what makes fdr_curve_level_rev1 fast.
%
%   Curve model (what fdr_curve_level_rev1 evaluates):
%
%     attenuation (dB)
%        ^                              ____ slope beyond outermost point
%        |                         ____/
%        |                 _______/      linear in dB vs log10(offset)
%        |           _____/              between breakpoints
%        |         /   <- slope_in, extended inward
%      0 +--------+---+---------------------------> log10(offset)
%        0 dB    knee  innermost breakpoint
%
%   Errors:
%     fdr337:needSlope    one nonzero breakpoint and no slope given
%     fdr337:badSlope     slope is not a finite real scalar
%     fdr337:noPassband   the innermost breakpoint is attenuated but the
%                         inner slope doesn't bring it to 0 dB within 6
%                         decades inside it (flat, rising, or nearly flat
%                         slope), so the curve has no real passband. Add a
%                         breakpoint where the attenuation reaches 0 dB (or
%                         a few dB) inside it. An innermost attenuation that
%                         is only rounding noise (about 1e-14 dB) is
%                         treated as 0 dB.
%
%   Warning:
%     fdr337:flatOuterSlope  outer slope is 0 dB/decade: the level never
%                         falls further, so FDR depends on f_lim_mhz.
%
%   See also fdr_check_curve_rev1, fdr_curve_level_rev1.

arguments
    off (1,:) double
    att (1,:) double
    slope_db_dec double = []
    tag (1,1) string = "curve"
end

% ---- Keep only the nonzero breakpoints, in ascending offset order. The
% ---- (0 MHz, 0 dB) point is implied: the level at 0 MHz is always 0 dB.
keep = off > 0;
c.off = fliplr(off(keep));
c.att = fliplr(att(keep));
c.logf = log10(c.off);

% ---- Outer slope: given, or from the two outermost breakpoints.
if isempty(slope_db_dec)
    if numel(c.off) < 2
        error("fdr337:needSlope", ...
            "%s curve has one nonzero breakpoint, so give an outer slope (dB/decade).", tag);
    end
    c.slope = (c.att(end) - c.att(end-1)) / (c.logf(end) - c.logf(end-1));
else
    if ~(isscalar(slope_db_dec) && isreal(slope_db_dec) && isfinite(slope_db_dec))
        error("fdr337:badSlope", "%s outer slope must be a finite real scalar (dB/decade).", tag);
    end
    c.slope = abs(slope_db_dec);        % sign ignored: -60 and 60 are the same
end
if c.slope < 0
    % Two outermost points with falling attenuation and no slope given: the
    % extension would make the level fall to 0 dB far out. Use 0 instead
    % of a negative slope, and warn below.
    c.slope = 0;
end
if c.slope == 0
    warning("fdr337:flatOuterSlope", ...
        "%s curve outer slope is 0 dB/decade; FDR then depends on f_lim_mhz. Give an outer slope.", tag);
end

% ---- Inner slope: between the two innermost breakpoints. With a single
% ---- nonzero breakpoint, the outer slope is the only slope available.
if numel(c.off) >= 2
    c.slope_in = (c.att(2) - c.att(1)) / (c.logf(2) - c.logf(1));
else
    c.slope_in = c.slope;
end

% ---- Knee: where the inner extension reaches 0 dB. Solve
% ---- att(1) + slope_in * (log10(knee) - logf(1)) = 0 for knee, so the knee
% ---- lies att(1)/slope_in decades inside the innermost breakpoint.
max_knee_decades = 6;                   % see fdr337:noPassband below
if c.att(1) > 0 && c.slope_in > 0
    knee_decades = c.att(1) / c.slope_in;
else
    knee_decades = Inf;                 % flat or rising: never reaches 0 dB
end
c.log_knee = c.logf(1) - knee_decades;    % log10(knee), used directly so
                                           % no 10^ / log10 round trip
if c.att(1) == 0
    c.knee = c.off(1);                  % already at 0 dB: flat inside
    c.log_knee = c.logf(1);
elseif c.log_knee >= c.logf(1)
    % att(1) is rounding noise (about 1e-14 dB): the knee rounds onto the
    % breakpoint itself. Treat the breakpoint as the 0 dB edge; a repeated
    % point would make griddedInterpolant fail (second red team review,
    % RT-12).
    c.knee = c.off(1);
    c.log_knee = c.logf(1);
elseif knee_decades <= max_knee_decades
    c.knee = 10 ^ c.log_knee;
else
    % The attenuation doesn't fall toward the center (flat or rising inner
    % slope), or falls so slowly that it reaches 0 dB more than 6 decades
    % inside the innermost breakpoint. Neither is a physical passband: a
    % flat slope never reaches the curve's own 0 dB on-tune point, and a
    % slope just above flat put the knee at 1e-270 MHz, built 200000+
    % nodes, or underflowed to 0 and crashed (red team RT-02, RT-13).
    % FDR_ModelII_vector_rev2 also errors on flat inner slopes.
    error("fdr337:noPassband", ...
        "%s curve: the innermost breakpoint (%g MHz) has %g dB attenuation, and " + ...
         "the attenuation inside it doesn't fall to 0 dB within %d decades " + ...
         "(inner slope %g dB/decade). Add a breakpoint inside %g MHz where the " + ...
         "attenuation is 0 dB or a few dB.", tag, c.off(1), c.att(1), ...
         max_knee_decades, c.slope_in, c.off(1));
end

% ---- One interpolant for the whole curve, in log10(offset):
% ----   knee (0 dB) -> breakpoints -> 30 decades out on the outer slope.
% ---- Linear interpolation between these points is exactly the curve model
% ---- above (inner extension, breakpoints, outer slope). Below the knee the
% ---- nearest value is 0 dB (passband); 30 decades past the last breakpoint
% ---- covers any physical offset. Built-ins considered: interp1 re-checks
% ---- its inputs on every call; griddedInterpolant is built once and reused.
x = c.logf;
a = c.att;
if c.log_knee < c.logf(1)
    x = [c.log_knee, x];                % knee: where the level reaches 0 dB
    a = [0, a];
end
far_decades = 30;
x = [x, c.logf(end) + far_decades];
a = [a, c.att(end) + c.slope * far_decades];
c.F = griddedInterpolant(x, a, "linear", "nearest");
end

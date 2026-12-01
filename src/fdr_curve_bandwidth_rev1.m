function bw_mhz = fdr_curve_bandwidth_rev1(c, a_db)
%FDR_CURVE_BANDWIDTH_REV1 Two-sided bandwidth (MHz) of a curve at a given attenuation.
%
%   bw_mhz = fdr_curve_bandwidth_rev1(c, a_db)
%
%   Returns twice the smallest offset at which the curve model c
%   (fdr_make_curve_rev1) reaches a_db of attenuation. With a_db = 3 this
%   is the 3 dB bandwidth, B_T for an emission mask or B_R for a receiver,
%   as used in Rec. ITU-R SM.337-6 eq. (6). Returns NaN when the curve
%   never reaches a_db (for example a flat outer slope below a_db).
%
%   Inputs:
%     c     curve struct from fdr_make_curve_rev1
%     a_db  attenuation (dB), positive
%
%   Method (exact): the curve is piecewise linear in dB against
%   log10(offset) between the points of its interpolant c.F (knee,
%   breakpoints, and a far point on the outer slope). The first of those
%   points at or above a_db ends the segment that contains the crossing,
%   and linear interpolation in log10(offset) inside that segment gives the
%   crossing exactly. Earlier versions searched a 20000-point grid, which
%   cost about 2 ms per call.
%   Built-ins considered: fzero needs a bracket and a function handle per
%   call; the segment search is exact and O(number of breakpoints).
%
%   See also fdr_curve_level_rev1, fdr_sm337_vec_rev1.

arguments
    c (1,1) struct
    a_db (1,1) {mustBeNumeric, mustBeReal, mustBePositive, mustBeFinite}
end
a_db = double(a_db);
x = c.F.GridVectors{1};             % log10(offset) of the curve's points
a = c.F.Values;                     % attenuation (dB) at those points
k = find(a >= a_db, 1);             % first point at or above a_db
if isempty(k)
    bw_mhz = NaN;                   % never reaches a_db
elseif k == 1
    % The first point is the knee (0 dB) or a 0 dB innermost breakpoint,
    % so it can only be >= a_db if a_db <= 0, which the validator rejects.
    % Kept for safety: the level is flat at a(1) inside the first point.
    bw_mhz = 2 * 10 ^ x(1);
else
    % Crossing inside segment [k-1, k], where a(k-1) < a_db <= a(k).
    xc = x(k-1) + (a_db - a(k-1)) * (x(k) - x(k-1)) / (a(k) - a(k-1));
    bw_mhz = 2 * 10 ^ xc;
end
end

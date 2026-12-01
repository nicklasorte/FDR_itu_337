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
%   Method: evaluates the level on a fine log grid that starts a decade
%   inside the knee (so the first point is at 0 dB), finds the first grid
%   point at or above a_db, and interpolates linearly in log10(offset)
%   between it and the point before, which is exact for this curve model.
%   Built-ins considered: fzero needs a sign change bracket per call and a
%   function handle; the grid search is simpler and vectorized.
%
%   See also fdr_curve_level_rev1, fdr_sm337_vec_rev1.

arguments
    c (1,1) struct
    a_db (1,1) double {mustBePositive, mustBeFinite}
end
% Grid from a decade inside the knee (level 0 dB) to a decade past the
% outermost breakpoint, 20000 points.
f_lo = min(c.knee, c.off(1)) / 10;
f_grid = logspace(log10(f_lo), log10(c.off(end)) + 1, 20000);
a = fdr_curve_level_rev1(c, f_grid);
k = find(a >= a_db, 1);             % first grid point at or above a_db
if isempty(k)
    bw_mhz = NaN;                   % never reaches a_db on the grid
else
    % a(1) is 0 dB, so k >= 2 and the bracket [k-1, k] exists.
    bw_mhz = 2 * 10 ^ interp1(a(k-1:k), log10(f_grid(k-1:k)), a_db);
end
end

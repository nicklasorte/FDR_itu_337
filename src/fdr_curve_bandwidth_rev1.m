function bw_mhz = fdr_curve_bandwidth_rev1(c, a_db)
%FDR_CURVE_BANDWIDTH_REV1 Two-sided bandwidth (MHz) of a curve at a_db attenuation.
%   bw_mhz = fdr_curve_bandwidth_rev1(c, a_db) returns twice the smallest
%   offset where the curve model c (fdr_make_curve_rev1) reaches a_db,
%   for example a_db = 3 for the 3 dB bandwidths B_T and B_R of
%   Rec. ITU-R SM.337-6 eq. (6). NaN when the curve never reaches a_db.

arguments
    c (1,1) struct
    a_db (1,1) double {mustBePositive}
end
f_grid = logspace(log10(c.off(1)) - 3, log10(c.off(end)) + 1, 20000);
a = fdr_curve_level_rev1(c, f_grid);
k = find(a >= a_db, 1);
if isempty(k)
    bw_mhz = NaN;
elseif k == 1
    bw_mhz = 2 * f_grid(1);
else
    bw_mhz = 2 * 10 ^ interp1(a(k-1:k), log10(f_grid(k-1:k)), a_db);
end
end

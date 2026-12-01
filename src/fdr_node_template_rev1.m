function t = fdr_node_template_rev1(c, f_lim_mhz, pts_per_decade)
%FDR_NODE_TEMPLATE_REV1 Integration nodes for one curve, centered at 0 MHz.
%
%   t = fdr_node_template_rev1(c, f_lim_mhz, pts_per_decade)
%
%   Returns a sorted column of unique integration nodes on
%   [-f_lim_mhz, f_lim_mhz] for the curve struct c (fdr_make_curve_rev1).
%   fdr_sm337_vec_rev1 integrates between consecutive nodes assuming the
%   level is linear in dB there, so every point where the curve's slope
%   changes must be a node. The template holds:
%
%     - 0 MHz, the window edges -f_lim_mhz and f_lim_mhz
%     - every breakpoint inside the window, both signs
%     - the knee c.knee (where the inner extension reaches 0 dB), both
%       signs. Without it, an attenuated innermost breakpoint left the
%       passband with no nodes and FDR came out up to 1.1 dB wrong (red
%       team review 2026-12-01, RT-01).
%     - a log-spaced fill, both signs, from a tenth of the smaller of the
%       knee and the innermost breakpoint out to f_lim_mhz, at
%       pts_per_decade points per decade
%
%   Inputs:
%     c               curve struct from fdr_make_curve_rev1
%     f_lim_mhz       half-width of the integration window (MHz)
%     pts_per_decade  fill density (points per decade of offset)
%
%   Built-ins considered: logspace builds the fill; unique sorts and drops
%   repeated nodes (a breakpoint that falls on a fill point).
%
%   See also fdr_sm337_vec_rev1.

arguments
    c (1,1) struct
    f_lim_mhz (1,1) double {mustBePositive, mustBeFinite}
    pts_per_decade (1,1) double {mustBePositive, mustBeFinite}
end
% Start the fill one decade inside the innermost feature of the curve.
f_min = min(c.knee, c.off(1)) / 10;
if f_min >= f_lim_mhz
    fill = [];                      % whole window is inside the passband
else
    n = max(2, ceil(pts_per_decade * log10(f_lim_mhz / f_min)));
    fill = logspace(log10(f_min), log10(f_lim_mhz), n);
end
% Breakpoints and knee inside the window (both signs).
b = [c.off, c.knee];
b = b(b < f_lim_mhz);
t = unique([0; fill(:); -fill(:); b(:); -b(:); -f_lim_mhz; f_lim_mhz]);
end

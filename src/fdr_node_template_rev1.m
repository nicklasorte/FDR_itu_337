function t = fdr_node_template_rev1(c, f_lim_mhz, pts_per_decade)
%FDR_NODE_TEMPLATE_REV1 Integration nodes for one curve, centered at 0.
%   t = fdr_node_template_rev1(c, f_lim_mhz, pts_per_decade) returns a
%   sorted column of unique nodes on [-f_lim_mhz, f_lim_mhz]: 0, the
%   curve's breakpoints inside the window (both signs), and a log-spaced
%   fill from a tenth of the innermost breakpoint to f_lim_mhz at
%   pts_per_decade points per decade (both signs).

arguments
    c (1,1) struct
    f_lim_mhz (1,1) double {mustBePositive}
    pts_per_decade (1,1) double {mustBePositive}
end
f_min = c.off(1) / 10;
n = max(2, ceil(pts_per_decade * log10(f_lim_mhz / f_min)));
fill = logspace(log10(f_min), log10(f_lim_mhz), n);
b = c.off(c.off < f_lim_mhz);
t = unique([0; fill(:); -fill(:); b(:); -b(:)]);
end

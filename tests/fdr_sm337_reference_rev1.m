function fdr_db = fdr_sm337_reference_rev1(tx_off, tx_att, rx_off, rx_att, delta_f, f_lim, tx_slope, rx_slope)
%FDR_SM337_REFERENCE_REV1 Test oracle: SM.337-6 eq. (2) by adaptive quadrature.
%   fdr_db = fdr_sm337_reference_rev1(tx_off, tx_att, rx_off, rx_att,
%   delta_f, f_lim, tx_slope, rx_slope) evaluates
%       FDR(df) = 10*log10( int P df / int P(f) |H(f + df)|^2 df )
%   on |f| <= f_lim with integral(), one separation at a time, using its
%   own curve evaluator (written separately from fdr_sm337_vec_rev1). Slow
%   and exact to the quadrature tolerance; use only in tests.
%   f_lim is a scalar window (MHz) for every separation, or a vector with
%   one window per element of delta_f (the default of fdr_sm337_vec_rev1
%   is per separation; pass its info.f_lim_mhz).
%   Slopes are attenuation increase per decade beyond the outermost point;
%   [] uses the last two points. A curve with one nonzero breakpoint uses
%   the outer slope inside it too, as the library does.

if nargin < 7, tx_slope = []; end
if nargin < 8, rx_slope = []; end
p = @(f) 10 .^ (-curve_db(tx_off, tx_att, tx_slope, f) / 10);
h2 = @(f) 10 .^ (-curve_db(rx_off, rx_att, rx_slope, f) / 10);
bt = [tx_off(tx_off > 0), knee(tx_off, tx_att, tx_slope)];
br = [rx_off(rx_off > 0), knee(rx_off, rx_att, rx_slope)];
if isscalar(f_lim)
    f_lim = repmat(f_lim, size(delta_f));
end
fdr_db = zeros(size(delta_f));
for k = 1:numel(delta_f)
    d = abs(delta_f(k));
    num = seg_integral(p, sort([-bt, 0, bt]), f_lim(k));
    wp = sort([-bt, 0, bt, -br - d, -d, br - d]);
    den = seg_integral(@(f) p(f) .* h2(f + d), wp, f_lim(k));
    fdr_db(k) = 10 * log10(num / den);
end
end

function q = seg_integral(fun, wp, f_lim)
% Sum of adaptive integrals between consecutive kinks of the integrand, so
% each call sees a smooth function (one call over the whole window can miss
% sub-kHz features next to a 60 MHz window).
e = unique([-f_lim, wp(wp > -f_lim & wp < f_lim), f_lim]);
q = 0;
for i = 1:numel(e) - 1
    q = q + integral(fun, e(i), e(i+1), "RelTol", 1e-10, "AbsTol", 0);
end
end

function a = curve_db(off, att, slope, f)
% Attenuation at |f|: linear in dB versus log10 offset between points,
% 0 dB inside the innermost point's passband, outer slope beyond.
x = abs(f);
o = off(end-1:-1:1);           % ascending nonzero offsets
v = att(end-1:-1:1);
if isempty(slope)
    s_out = max(0, (v(end) - v(end-1)) / log10(o(end) / o(end-1)));
else
    s_out = abs(slope);
end
if numel(o) >= 2
    s_in = (v(2) - v(1)) / log10(o(2) / o(1));
else
    s_in = s_out;                  % one breakpoint: outer slope inside too
end
% Passband ripple (library rule): innermost breakpoint below 3 dB whose
% inner extension doesn't reach 0 dB within 6 decades -> 0 dB inside it.
ripple = v(1) > 0 && v(1) < 3 && (s_in <= 0 || v(1) / s_in > 6);
a = zeros(size(x));
for i = 1:numel(x)
    if x(i) == 0
        a(i) = 0;
    elseif x(i) < o(1) && ripple
        a(i) = 0;
    elseif x(i) < o(1)
        a(i) = v(1) + s_in * log10(x(i) / o(1));
    elseif x(i) > o(end)
        a(i) = v(end) + s_out * log10(x(i) / o(end));
    else
        j = find(o <= x(i), 1, "last");
        if j == numel(o)
            a(i) = v(end);
        else
            t = log10(x(i) / o(j)) / log10(o(j+1) / o(j));
            a(i) = v(j) + t * (v(j+1) - v(j));
        end
    end
end
a = max(a, 0);
end

function k = knee(off, att, slope)
% Offset where the inner extension reaches 0 dB, as a quadrature waypoint
% (empty when the innermost breakpoint is already at 0 dB or for ripple).
f = fliplr(off(off > 0)); a = fliplr(att(off > 0));
if a(1) == 0
    k = [];
    return
end
if numel(f) >= 2
    s_in = (a(2) - a(1)) / log10(f(2) / f(1));
else
    s_in = abs(slope);
end
if s_in <= 0 || a(1) / s_in > 6
    k = [];
else
    k = f(1) * 10^(-a(1) / s_in);
end
end

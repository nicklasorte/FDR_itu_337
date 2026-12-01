function [fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1(tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, opts)
%FDR_SM337_VEC_REV1 Frequency dependent rejection, Rec. ITU-R SM.337-6 Annex 1 eq. (2), vectorized.
%   [fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1(tx_off_mhz,
%   tx_att_db, rx_off_mhz, rx_att_db, opts) returns
%
%       FDR(df) = 10*log10( int P(f) df / int P(f) |H(f + df)|^2 df )
%
%   for every frequency separation df in delta_f_mhz, where P is the
%   transmitter emission spectrum and |H|^2 the receiver selectivity, both
%   in power. FDR = OTR + OFR (eq. 3); OTR is FDR at df = 0.
%
%   Curves (same convention as FDR_ModelII_app and FDR_ModelII_vector_rev2):
%     tx_off_mhz, rx_off_mhz  one-sided offsets from center (MHz), strictly
%                             descending and ending at 0
%     tx_att_db, rx_att_db    positive attenuation (dB) at each offset,
%                             ending at 0
%   Between breakpoints the level is linear in dB against log10(|offset|).
%   Inside the innermost nonzero breakpoint the level continues at the slope
%   of the two innermost breakpoints, clamped at 0 dB (no gain); when the
%   innermost breakpoint is at 0 dB this is flat at 0 dB. Beyond the
%   outermost breakpoint it continues at opts.tx_slope_db_dec or
%   opts.rx_slope_db_dec (attenuation increase per decade, positive), or,
%   when empty, at the slope of the last two breakpoints. Both curves are
%   symmetric about center.
%
%   opts (struct, all fields optional):
%     delta_f_mhz      separations to evaluate (default 0:step_mhz:max
%                      breakpoint offset + 1 MHz). Negative values return
%                      the same FDR as their absolute value.
%     step_mhz         default grid step (default 1)
%     tx_slope_db_dec  default [] (extrapolate from the last two points)
%     rx_slope_db_dec  default []
%     f_lim_mhz        integration limit |f| <= f_lim_mhz (default 2 x
%                      (largest offset or separation + 1 MHz), the window
%                      FDR_ModelII_vector_rev2 uses)
%     pts_per_decade   log-spaced fill density (default 400)
%     max_matrix       largest node-by-separation block evaluated at once
%                      (default 2e7 elements)
%
%   Outputs:
%     fdr_db       FDR (dB), same size as delta_f_mhz (column)
%     delta_f_mhz  separations (MHz), column
%     otr_db       on-tune rejection, FDR at df = 0 (eq. 4)
%     info         struct: otr_approx_db (eq. 6 with K = 10), b_t_mhz and
%                  b_r_mhz (3 dB bandwidths), n_nodes, f_lim_mhz
%
%   Method: the integrals are evaluated on one nonuniform node set that holds every transmitter breakpoint, every
%   receiver breakpoint shifted by each separation, and a log-spaced fill
%   between them. Each segment between nodes integrates as an exponential
%   (linear in dB) with fdr_logtrap_rev1, which is exact across steep mask
%   steps such as a channel-edge drop of 50 dB in 0.1 MHz, where the
%   trapezoidal rule overcounts the power. The node set
%   resolves sub-kHz breakpoints (for example pulsed-radar emission masks)
%   without the millions of uniform samples that FDR_ModelII_vector_rev2
%   needs. All separations are evaluated as one matrix operation.
%   Built-ins considered: conv and xcorr need a uniform grid at the finest
%   breakpoint spacing; integral is exact but loops over separations;
%   trapz is linear between nodes and takes one x for all columns.
%
%   Source: Rec. ITU-R SM.337-6 (10/2008), Annex 1, eqs. (2) to (6),
%   https://www.itu.int/rec/R-REC-SM.337-6-200810-I/en
%   Ported from nicklasorte/2dot7_agent_retuning (branch fdr-sm337, commit
%   3f35f3c), itself ported from nicklasorte/Basic_Functions
%   FDR_ModelII_vector_rev2 (same curve convention and curve model).
%   Change from the 2dot7_agent_retuning copy: segment integration uses
%   fdr_logtrap_rev1 instead of the trapezoidal rule. The trapezoidal rule
%   read FDR up to 0.12 dB low at 75 to 90 MHz on the 7GHz_OOBE_FDR base
%   station mask (tests/test_fdr_workflow_rev1.m).

arguments
    tx_off_mhz (1,:) double {mustBeFinite, mustBeNonempty}
    tx_att_db (1,:) double {mustBeFinite, mustBeNonempty}
    rx_off_mhz (1,:) double {mustBeFinite, mustBeNonempty}
    rx_att_db (1,:) double {mustBeFinite, mustBeNonempty}
    opts (1,1) struct = struct()
end
if nargin < 5
    opts = struct();
end
opts = fdr_opts_rev1(opts);

[tx_off_mhz, tx_att_db] = fdr_check_curve_rev1(tx_off_mhz, tx_att_db, "TX");
[rx_off_mhz, rx_att_db] = fdr_check_curve_rev1(rx_off_mhz, rx_att_db, "RX");
tx = fdr_make_curve_rev1(tx_off_mhz, tx_att_db, opts.tx_slope_db_dec, "TX");
rx = fdr_make_curve_rev1(rx_off_mhz, rx_att_db, opts.rx_slope_db_dec, "RX");

% Separations
if isempty(opts.delta_f_mhz)
    df_max = max([tx_off_mhz, rx_off_mhz]) + 1;
    delta_f_mhz = (0:opts.step_mhz:df_max).';
else
    delta_f_mhz = opts.delta_f_mhz(:);
end
if any(~isfinite(delta_f_mhz))
    error("fdr337:badSeparation", "delta_f_mhz must be finite.");
end
df_abs = abs(delta_f_mhz);
[df_u, ~, i_u] = unique(df_abs);

% Integration window
if isempty(opts.f_lim_mhz)
    f_lim = 2 * (max([tx_off_mhz, rx_off_mhz, df_u.']) + 1);
else
    f_lim = opts.f_lim_mhz;
end

% Node templates. Each is log-spaced on both sides of its own center and
% holds that curve's breakpoints. Column k of the node matrix is the TX
% template (centered at 0) plus the RX template centered at -df(k), where
% |H(f + df)|^2 peaks, sorted and clamped to the window. Every column has
% the same length, so all separations integrate in one call.
tx_t = fdr_node_template_rev1(tx, f_lim, opts.pts_per_decade);
rx_t = fdr_node_template_rev1(rx, f_lim, opts.pts_per_decade);
p_t = 10 .^ (-fdr_curve_level_rev1(tx, tx_t) / 10);          % P(f) on its own template
num = fdr_logtrap_rev1(tx_t, p_t);               % eq. (2) numerator

den = zeros(numel(df_u), 1);
n_rows = numel(tx_t) + numel(rx_t) + 2;
n_per_block = max(1, floor(opts.max_matrix / n_rows));
for k0 = 1:n_per_block:numel(df_u)              % blocks only bound memory
    k = k0:min(k0 + n_per_block - 1, numel(df_u));
    nodes = [repmat([tx_t; -f_lim; f_lim], 1, numel(k)); rx_t - df_u(k).'];
    nodes = sort(min(max(nodes, -f_lim), f_lim), 1);
    p = 10 .^ (-fdr_curve_level_rev1(tx, nodes) / 10);               % P(f)
    h2 = 10 .^ (-fdr_curve_level_rev1(rx, nodes + df_u(k).') / 10);  % |H(f + df)|^2
    y = p .* h2;
    % Each column has its own nodes; segments integrate as exponentials
    % (linear in dB), which is exact across steep mask steps.
    den(k) = fdr_logtrap_rev1(nodes, y);
end
if any(den <= 0)
    error("fdr337:noCoupling", ...
        "Zero coupled power at some separation; widen f_lim_mhz.");
end
fdr_u = 10 * log10(num ./ den);
fdr_db = fdr_u(i_u);
fdr_db = fdr_db(:);

% On-tune rejection (eq. 4) and the eq. (6) approximation, K = 10
nodes0 = sort([tx_t; rx_t]);
otr_db = 10 * log10(num / fdr_logtrap_rev1(nodes0, ...
    10 .^ (-(fdr_curve_level_rev1(tx, nodes0) + fdr_curve_level_rev1(rx, nodes0)) / 10)));
info.b_t_mhz = fdr_curve_bandwidth_rev1(tx, 3);
info.b_r_mhz = fdr_curve_bandwidth_rev1(rx, 3);
info.otr_approx_db = max(0, 10 * log10(info.b_t_mhz / info.b_r_mhz));
info.n_nodes = n_rows;
info.f_lim_mhz = f_lim;
end

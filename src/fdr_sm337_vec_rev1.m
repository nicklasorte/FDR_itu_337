function [fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1(tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, opts)
%FDR_SM337_VEC_REV1 Frequency dependent rejection, Rec. ITU-R SM.337-6 Annex 1, vectorized.
%
%   [fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1(tx_off_mhz,
%       tx_att_db, rx_off_mhz, rx_att_db, opts)
%
%   Computes the frequency dependent rejection (FDR) of a receiver against
%   a transmitter for every frequency separation in one call:
%
%       FDR(df) = 10*log10( int P(f) df / int P(f) |H(f + df)|^2 df )
%
%   P(f) is the transmitter emission spectrum and |H(f)|^2 the receiver
%   selectivity, both in linear power and both normalized to 0 dB at
%   their peak. df is the separation between the transmitter and receiver
%   tuned frequencies (MHz). FDR is in dB and is nonnegative. Subtract it
%   from the co-channel interference level (SM.337-6 eq. 1):
%       I = Pt + Gt + Gr - Lb(d) - FDR(df)
%
%   FDR = OTR + OFR (eq. 3). The on-tune rejection OTR is FDR at df = 0
%   (eq. 4); the off-frequency rejection OFR(df) is FDR(df) - OTR.
%
%   ---------------------------------------------------------------------
%   INPUTS
%   ---------------------------------------------------------------------
%   tx_off_mhz  TX emission mask offsets from center (MHz), one-sided,
%               strictly descending, last value 0. Row or column.
%   tx_att_db   TX attenuation below the peak (dB, positive) at each
%               offset, last value 0.
%   rx_off_mhz  RX selectivity offsets (MHz), same rules.
%   rx_att_db   RX attenuation (dB), same rules.
%   opts        struct, every field optional (see fdr_opts_rev1):
%     delta_f_mhz      separations (MHz). Default 0 : step_mhz : (largest
%                      breakpoint offset + 1). Negative values give the same
%                      FDR as their absolute value. Any shape; outputs are
%                      columns in column-major order of the input.
%     step_mhz         step of the default grid (MHz). Default 1.
%     tx_slope_db_dec  TX outer slope (dB/decade, sign ignored). Default []
%                      = slope of the two outermost points.
%     rx_slope_db_dec  RX outer slope. Default [].
%     f_lim_mhz        integration window |f| <= f_lim_mhz (MHz) for all
%                      separations. Default [] = per separation,
%                      2 x (max(largest breakpoint offset, |df|) + 1 MHz),
%                      so FDR at one separation doesn't depend on which
%                      other separations are in the same call. A given
%                      window must cover the TX mask and the RX curve at
%                      the largest separation, or the call errors.
%     pts_per_decade   integration node density. Default 400.
%     max_matrix       largest node-by-separation block in memory.
%                      Default 2e7 elements. Doesn't change results.
%     max_separations  most separations allowed per call. Default 1e6.
%
%   Curve model, both curves (details in fdr_make_curve_rev1):
%     - linear in dB against log10(|offset|) between breakpoints
%     - beyond the outermost breakpoint, continues at the outer slope
%     - inside the innermost breakpoint, continues at the slope of the two
%       innermost breakpoints until it reaches 0 dB (the "knee"), then is
%       flat at 0 dB down to 0 MHz
%     - symmetric about center, never below 0 dB (no gain)
%
%   ---------------------------------------------------------------------
%   OUTPUTS
%   ---------------------------------------------------------------------
%   fdr_db       FDR (dB), column, one value per separation
%   delta_f_mhz  separations (MHz), column, as evaluated
%   otr_db       on-tune rejection (dB), eq. (4)
%   info         struct:
%     otr_approx_db  eq. (6) with K = 10: max(0, 10*log10(B_T/B_R)); NaN
%                    when either 3 dB bandwidth is undefined
%     b_t_mhz        TX 3 dB bandwidth (MHz), two-sided
%     b_r_mhz        RX 3 dB bandwidth (MHz), two-sided
%     n_nodes        integration nodes per separation
%     f_lim_mhz      integration window per separation (MHz), column, same
%                    order as delta_f_mhz
%
%   ---------------------------------------------------------------------
%   EXAMPLE
%   ---------------------------------------------------------------------
%     setup_fdr337_rev1();
%     [fdr_db, df] = fdr_sm337_vec_rev1([22 6.85 2.2 0.45 0.34 0], ...
%         [60 40 20 3 0 0], [24 16 3 1 0.5 0], [90 60 40 20 3 0], ...
%         struct("delta_f_mhz", 0:0.5:30));
%     plot(df, fdr_db); xlabel("\Deltaf (MHz)"); ylabel("FDR (dB)");
%
%   ---------------------------------------------------------------------
%   METHOD
%   ---------------------------------------------------------------------
%   Both integrals are evaluated on one nonuniform node set per
%   separation: every TX breakpoint and knee, every RX breakpoint and knee
%   shifted to -df (where |H(f + df)|^2 peaks), and a log-spaced fill
%   around each center. Every point where either curve's slope changes is
%   a node. Between nodes each curve is linear in dB against log10 of its
%   own offset, which is close to, but not exactly, linear in dB against f;
%   each segment is integrated as an exponential (linear in dB against f;
%   the rule of fdr_logtrap_rev1, applied to dB values by the local
%   function logtrap_db), which is exact across steep steps, and the log-spaced fill makes the
%   remaining curvature error small (0.0002 dB at the default density on
%   the test cases). This resolves sub-kHz breakpoints next to a window
%   of hundreds of MHz without a uniform grid, and all separations in a
%   block integrate as one matrix operation. The numerator uses the same
%   column of nodes as the denominator, so both use the same window.
%   Speed: the TX level at the TX nodes and the RX level at the RX nodes
%   are computed once; per separation only the cross terms are evaluated,
%   each curve is one griddedInterpolant lookup (fdr_make_curve_rev1), and
%   both integrals are taken from dB values directly (no logarithms).
%   Accuracy against an adaptive-quadrature oracle: better than 0.001 dB
%   on every test curve (docs/METHOD.md).
%   Built-ins considered: conv and xcorr need a uniform grid at the finest
%   breakpoint spacing; integral is exact but loops over separations;
%   trapz is linear between nodes and overcounts power across steep mask
%   steps (up to 0.12 dB on a 52 dB channel-edge step).
%
%   Errors (all fdr337:): see fdr_opts_rev1, fdr_check_curve_rev1,
%   fdr_make_curve_rev1, plus tooManySeparations, windowTooSmall, and
%   noCoupling.
%
%   Source: Rec. ITU-R SM.337-6 (10/2008), Annex 1, eqs. (1) to (6),
%   https://www.itu.int/rec/R-REC-SM.337-6-200810-I/en
%   Ported from a vectorized rewrite of nicklasorte/Basic_Functions
%   FDR_ModelII_vector_rev2 (same curve convention). Changes since the
%   port: exponential segment integration (fdr_logtrap_rev1), knee nodes,
%   per-separation default window, and the fixes from the red team review
%   of 2026-12-01 (reviews/red-team/2026-12-01-fdr-library.md).
%
%   See also fdr_modelii_compat_rev1, fdr_required_offset_rev1,
%   fdr_mask_from_psd_rev1, setup_fdr337_rev1.

arguments
    tx_off_mhz (1,:) {mustBeFinite, mustBeNonempty}
    tx_att_db (1,:) {mustBeFinite, mustBeNonempty}
    rx_off_mhz (1,:) {mustBeFinite, mustBeNonempty}
    rx_att_db (1,:) {mustBeFinite, mustBeNonempty}
    opts (1,1) struct = struct()
end

% ===================== 1. Check inputs, build curves =====================
opts = fdr_opts_rev1(opts);                         % defaults + type checks
[tx_off_mhz, tx_att_db] = fdr_check_curve_rev1(tx_off_mhz, tx_att_db, "TX");
[rx_off_mhz, rx_att_db] = fdr_check_curve_rev1(rx_off_mhz, rx_att_db, "RX");
tx = fdr_make_curve_rev1(tx_off_mhz, tx_att_db, opts.tx_slope_db_dec, "TX");
rx = fdr_make_curve_rev1(rx_off_mhz, rx_att_db, opts.rx_slope_db_dec, "RX");
max_off = max([tx_off_mhz, rx_off_mhz]);            % largest breakpoint (MHz)

% ===================== 2. Separations ====================================
if isempty(opts.delta_f_mhz)
    % Default grid. Count the points before building it, so a tiny step
    % fails fast instead of allocating hundreds of millions of values.
    df_max = max_off + 1;
    n_df = floor(df_max / opts.step_mhz) + 1;
    check_count(n_df, opts.max_separations);        % before allocating
    delta_f_mhz = (0:opts.step_mhz:df_max).';
    % The colon operator can include df_max within a tolerance, one more
    % point than the floor estimate (second red team review, RT-19).
    check_count(numel(delta_f_mhz), opts.max_separations);
else
    delta_f_mhz = opts.delta_f_mhz(:);              % any shape -> column
    check_count(numel(delta_f_mhz), opts.max_separations);
end
% FDR depends only on |df| (both curves are symmetric). Compute each
% distinct |df| once and map back with i_u.
[df_u, ~, i_u] = unique(abs(delta_f_mhz));

% ===================== 3. Integration window =============================
if isempty(opts.f_lim_mhz)
    % Per separation: wide enough for the TX mask, and for the RX curve
    % centered at -df. Matches FDR_ModelII_vector_rev2 for a single
    % separation, and doesn't change when other separations are added.
    f_lim_u = 2 * (max(max_off, df_u) + 1);
else
    % One window for every separation. It must contain the TX mask and the
    % RX curve at the largest separation; a smaller window drops coupled
    % power and returns FDR tens of dB too high (red team RT-03).
    need = max(max(tx_off_mhz), df_u(end) + max(rx_off_mhz));
    if opts.f_lim_mhz < need
        error("fdr337:windowTooSmall", ...
            "f_lim_mhz = %g MHz is smaller than the %g MHz needed to hold the TX " + ...
             "mask and the RX curve at |df| = %g MHz. Widen f_lim_mhz or leave it empty.", ...
            opts.f_lim_mhz, need, df_u(end));
    end
    f_lim_u = repmat(opts.f_lim_mhz, numel(df_u), 1);
end
f_lim_max = max(f_lim_u);

% ===================== 4. Node templates =================================
% Each template is centered at 0 MHz and spans the widest window. Column k
% of the node matrix below is the TX template plus the RX template shifted
% by -df(k), clamped to that separation's window. All columns have the
% same length, so a whole block integrates in one call.
tx_t = fdr_node_template_rev1(tx, f_lim_max, opts.pts_per_decade);
rx_t = fdr_node_template_rev1(rx, f_lim_max, opts.pts_per_decade);
n_tx = numel(tx_t);
n_rows = n_tx + numel(rx_t);

% Levels that don't depend on the separation, computed once: the TX level
% at its own template, and the RX level at its own template (the RX
% template shifted by -df sits where |H(f + df)|^2 is the RX level at the
% unshifted template). Only the cross terms change per separation.
a_tx_on_tx = level(tx, tx_t);                       % n_tx x 1, dB
a_rx_on_rx = level(rx, rx_t);                       % n_rx x 1, dB

% ===================== 5. Integrate, block by block ======================
num = zeros(numel(df_u), 1);                        % int P(f) df
den = zeros(numel(df_u), 1);                        % int P(f)|H(f+df)|^2 df
n_per_block = max(1, floor(opts.max_matrix / n_rows));
for k0 = 1:n_per_block:numel(df_u)                  % blocks only bound memory
    k = k0:min(k0 + n_per_block - 1, numel(df_u));
    nk = numel(k);
    df = df_u(k).';                                 % 1 x nk separations
    lim = f_lim_u(k).';                             % 1 x nk windows

    % Unsorted nodes: TX template rows on top, shifted RX template below.
    nodes = [repmat(tx_t, 1, nk); rx_t - df];
    % TX attenuation at every node (dB): known on the TX rows, evaluated on
    % the RX rows. RX attenuation |H(f+df)|^2 in dB: evaluated on the TX
    % rows at f + df, known on the RX rows.
    a_tx = [repmat(a_tx_on_tx, 1, nk); level(tx, rx_t - df)];
    a_rx = [level(rx, tx_t + df); repmat(a_rx_on_rx, 1, nk)];

    % Clamp to the window. A clamped node moves to the window edge, so its
    % levels become the levels at that edge. (Several nodes can collapse
    % onto an edge; the segments between them have zero width.)
    lo = nodes < -lim;
    hi = nodes > lim;
    if any(lo(:)) || any(hi(:))
        nodes = min(max(nodes, -lim), lim);
        out = lo | hi;
        a_tx = a_tx + out .* (level(tx, lim) - a_tx);          % TX is symmetric
        a_rx = a_rx + lo .* (level(rx, -lim + df) - a_rx) ...
                    + hi .* (level(rx,  lim + df) - a_rx);
    end

    % Sort each column and carry the levels along.
    [nodes, order] = sort(nodes, 1);
    idx = order + (0:nk-1) * n_rows;                % linear indices per column
    a_tx = a_tx(idx);
    a_rx = a_rx(idx);

    % Both integrals from dB directly: P is 10^(-a_tx/10) and the product
    % P |H|^2 is 10^(-(a_tx + a_rx)/10).
    num(k) = logtrap_db(nodes, a_tx);               % eq. (2) numerator
    den(k) = logtrap_db(nodes, a_tx + a_rx);        % eq. (2) denominator
end
if any(den <= 0)
    % Coupled power underflowed (FDR above about 3000 dB) or the curves
    % don't overlap inside the window.
    error("fdr337:noCoupling", ...
        "Zero coupled power at some separation (FDR above about 3000 dB); check the curves and window.");
end
fdr_u = 10 * log10(num ./ den);
fdr_db = fdr_u(i_u);                                % back to input order
fdr_db = fdr_db(:);

% ===================== 6. OTR and eq. (6) ================================
% On-tune rejection (eq. 4): FDR at df = 0 on the df = 0 window.
lim0 = 2 * (max_off + 1);
if ~isempty(opts.f_lim_mhz)
    lim0 = opts.f_lim_mhz;
end
nodes0 = sort(min(max([tx_t; rx_t], -lim0), lim0));
a_tx0 = level(tx, nodes0);
otr_db = 10 * log10(logtrap_db(nodes0, a_tx0) / logtrap_db(nodes0, a_tx0 + level(rx, nodes0)));

% Eq. (6) approximation with K = 10, from the 3 dB bandwidths. NaN (not
% 0) when a bandwidth is undefined (red team finding, numerics F7).
info.b_t_mhz = fdr_curve_bandwidth_rev1(tx, 3);
info.b_r_mhz = fdr_curve_bandwidth_rev1(rx, 3);
info.otr_approx_db = max(0, 10 * log10(info.b_t_mhz / info.b_r_mhz));
if isnan(info.b_t_mhz) || isnan(info.b_r_mhz)
    info.otr_approx_db = NaN;
end
info.n_nodes = n_rows;
info.f_lim_mhz = f_lim_u(i_u);
info.f_lim_mhz = info.f_lim_mhz(:);
end

function check_count(n, n_max)
% Error before allocating when a call asks for too many separations.
if n > n_max
    error("fdr337:tooManySeparations", ...
        "%d separations requested; the limit is %d (opts.max_separations). Use a coarser step.", ...
        n, n_max);
end
end

function a = level(c, f)
% Attenuation (dB) of curve c at offsets f: the body of
% fdr_curve_level_rev1 without its argument validation, for the hot loop.
a = c.F(log10(max(abs(f), realmin)));
end

function q = logtrap_db(x, a_db)
% Column-wise integral of y = 10^(-a_db/10) over nodes x (same size,
% columns sorted), exact when a_db is linear in x between nodes (the
% same rule as fdr_logtrap_rev1, written in dB). For a segment of width h
% whose ends differ by E = (ln 10 / 10) * |a2 - a1| nepers:
%
%   int y = h * y_max * (1 - exp(-E)) / E
%
% where y_max is the larger end. This is the same value as
% h*(y2 - y1)/ln(y2/y1), but it can't overflow (it starts from the larger
% end and only decays), expm1 keeps it accurate as E -> 0, and E = 0 (a
% flat segment) gives h * y. No branches or logical indexing, so the whole
% block is a few array operations.
c = log(10) / 10;
a1 = a_db(1:end-1, :);
a2 = a_db(2:end, :);
e = c * abs(a2 - a1);                               % E, nepers, >= 0
flat = (e == 0);
g = -expm1(-e) ./ (e + flat) + flat;                % (1 - exp(-E))/E, 1 at E = 0
seg = diff(x, 1, 1) .* exp(-c * min(a1, a2)) .* g;  % h * y_max * g
q = sum(seg, 1).';
end

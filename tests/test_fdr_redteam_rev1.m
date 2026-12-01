function tests = test_fdr_redteam_rev1
%TEST_FDR_REDTEAM_REV1 Regression tests for the red team review of 2026-12-01.
%   One or more tests per confirmed finding in
%   reviews/red-team/2026-12-01-fdr-library.md. Each test failed on commit
%   ef22cfa (before the fixes) and passes after them. Expected values are
%   worked out by hand or with the adaptive-quadrature oracle
%   (fdr_sm337_reference_rev1); the derivation is in the comments.
%   Run from the repository root:  runtests("tests")
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename("fullpath")));
tc.TestData.paths = path;
addpath(fullfile(root, "src"));
addpath(fullfile(root, "tests"));
addpath(fullfile(root, "tests", "legacy"));
tc.TestData.rx_off = [24 16 3 1 0.5 0];            % synthetic receiver
tc.TestData.rx_att = [90 60 40 20 3 0];
end

function teardownOnce(tc)
path(tc.TestData.paths);
end

% ------- RT-01: attenuated innermost breakpoint (knee not a node) -------
function test_rt01_single_breakpoint_closed_form(tc)
% TX: 26 dB at 0.5 MHz, 20 dB/decade outer slope, no other breakpoint.
% The inner extension reaches 0 dB at the knee f0 = 0.5*10^(-26/20) MHz;
% beyond it P(f) = (f/f0)^-2. On |f| <= L:
%   int P = 2*(f0 + int_f0^L f0^2/f^2 df) = 2*(2*f0 - f0^2/L)
% Before the fix the numerator was 21% low (FDR about 1 dB low).
f0 = 0.5 * 10^(-26/20);
o = struct("delta_f_mhz", 0, "tx_slope_db_dec", 20, "f_lim_mhz", 50);
td = tc.TestData;
[~, ~, otr] = fdr_sm337_vec_rev1([0.5 0], [26 0], td.rx_off, td.rx_att, o);
r = fdr_sm337_reference_rev1([0.5 0], [26 0], td.rx_off, td.rx_att, 0, 50, 20, []);
tc.verifyEqual(otr, r, "AbsTol", 1e-3);
% Check the closed form itself with integral(), so the oracle comparison
% above rests on a verified expression for the TX power.
num_exact = 2 * (2*f0 - f0^2/50);
p = @(f) 10 .^ (-max(0, 26 + 20*log10(abs(f)/0.5)) / 10);
tc.verifyEqual(2 * integral(p, 0, 50, "Waypoints", [f0 0.5], "RelTol", 1e-12), ...
    num_exact, "RelTol", 1e-8);                     % checks the derivation
end

function test_rt01_two_breakpoints_against_oracle(tc)
% Innermost breakpoint at 30 dB with a 20 dB/decade inner slope: the knee
% is at 10*10^(-30/20) = 0.316 MHz, below the old fill start of 1 MHz.
td = tc.TestData;
d = [0 0.5 2 5 10 20 40];
for tx = {{[100 10 0], [50 30 0]}, {[10 1 0], [30 20 0]}, {[100 10 0], [60 40 0]}}
    [f, ~, ~, info] = fdr_sm337_vec_rev1(tx{1}{1}, tx{1}{2}, td.rx_off, td.rx_att, ...
        struct("delta_f_mhz", d));
    r = fdr_sm337_reference_rev1(tx{1}{1}, tx{1}{2}, td.rx_off, td.rx_att, d, info.f_lim_mhz);
    tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end
end

function test_rt01_rx_role_and_fdr_nonnegative(tc)
% Same curve class as the receiver (OTR was 1 dB too high, the
% non-conservative direction), and FDR >= 0 everywhere.
[f, ~, otr, info] = fdr_sm337_vec_rev1([22 6.85 2.2 0.45 0.34 0], [60 40 20 3 0 0], ...
    [0.5 0], [26 0], struct("delta_f_mhz", 0:0.5:10, "rx_slope_db_dec", 20));
r = fdr_sm337_reference_rev1([22 6.85 2.2 0.45 0.34 0], [60 40 20 3 0 0], ...
    [0.5 0], [26 0], 0, info.f_lim_mhz(1), [], 20);
tc.verifyEqual(otr, r, "AbsTol", 1e-3);
tc.verifyGreaterThanOrEqual(f, -1e-9);
end

function test_rt01_knee_is_a_node(tc)
c = fdr_make_curve_rev1([100 10 0], [50 30 0], [], "TX");
tc.verifyEqual(c.knee, 10 * 10^(-30/20), "RelTol", 1e-12);
t = fdr_node_template_rev1(c, 200, 50);
tc.verifyTrue(any(abs(t - c.knee) < 1e-12) && any(abs(t + c.knee) < 1e-12));
tc.verifyLessThan(min(t(t > 0)), c.knee);          % fill starts inside the knee
end

% ------- RT-02: flat or rising inner slope -------
function test_rt02_flat_inner_slope_errors(tc)
td = tc.TestData;
tc.verifyError(@() fdr_sm337_vec_rev1([20 5 0], [45 45 0], td.rx_off, td.rx_att, ...
    struct("tx_slope_db_dec", -60)), "fdr337:noPassband");
tc.verifyError(@() fdr_modelii_compat_rev1(NaN, 10, [10 5 0], td.rx_off, [30 30 0], ...
    td.rx_att, -60, -60, 1), "fdr337:noPassband");
end

function test_rt02_rising_inner_slope_errors(tc)
% Nonmonotone mask (numerics F5): attenuation rises toward the center.
tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
    ["fdr337:nonMonotonicLevel", "fdr337:flatOuterSlope"]));
tc.verifyError(@() fdr_make_curve_rev1([10 5 0], [3 20 0], [], "TX"), "fdr337:noPassband");
end

function test_rt02_level_at_zero_is_zero(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], [], "TX");
tc.verifyEqual(fdr_curve_level_rev1(c, [0 1e-12 0.5 1]), [0 0 0 0]);
end

% ------- RT-03: window smaller than the curves -------
function test_rt03_small_window_errors(tc)
td = tc.TestData;
tx_off = [22 6.85 2.2 0.45 0.34 0]; tx_att = [60 40 20 3 0 0];
% |df| = 150 MHz needs at least 150 + 24 = 174 MHz.
tc.verifyError(@() fdr_sm337_vec_rev1(tx_off, tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 150], "f_lim_mhz", 100)), "fdr337:windowTooSmall");
tc.verifyError(@() fdr_sm337_vec_rev1(tx_off, tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 40, "f_lim_mhz", 3)), "fdr337:windowTooSmall");
f = fdr_sm337_vec_rev1(tx_off, tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 150], "f_lim_mhz", 174));    % exactly enough
tc.verifySize(f, [2 1]);
end

% ------- RT-04: required offset on a grid that doesn't start at 0 -------
function test_rt04_required_offset_first_point(tc)
d = (5:30).';
tc.verifyEqual(fdr_required_offset_rev1(d, 2*d, [5 10 11 60 61]), [5 5 5.5 30 Inf]);
tc.verifyEqual(fdr_required_offset_rev1((5:10).', [30 35 40 45 50 55].', [20 30 40 -Inf]), ...
    [5 5 7 5]);
end

% ------- RT-05: compat with positive slopes -------
function test_rt05_compat_positive_slope_warns(tc)
td = tc.TestData;
tx_off = [22 6.85 2.2 0.45 0.34 0]; tx_att = [60 40 20 3 0 0];
f_pos = tc.verifyWarning(@() fdr_modelii_compat_rev1(NaN, 7, tx_off, td.rx_off, ...
    tx_att, td.rx_att, 60, 60, 1), "fdr337:positiveSlope");
f_neg = fdr_modelii_compat_rev1(NaN, 7, tx_off, td.rx_off, tx_att, td.rx_att, -60, -60, 1);
tc.verifyEqual(f_pos, f_neg);                       % |slope| used either way
end

% ------- RT-06: char, complex, logical, and integer inputs -------
function test_rt06_option_types(tc)
td = tc.TestData;
call = @(o) fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, o);
bad = {struct("delta_f_mhz", '5'), struct("delta_f_mhz", 3+4i), ...
    struct("delta_f_mhz", true), struct("tx_slope_db_dec", '6'), ...
    struct("step_mhz", 1+1i), struct("step_mhz", Inf), struct("f_lim_mhz", Inf), ...
    struct("f_lim_mhz", '9'), struct("pts_per_decade", Inf), ...
    struct("max_matrix", NaN), struct("max_matrix", -1), struct("step_mhz", [1 2])};
for i = 1:numel(bad)
    tc.verifyError(@() call(bad{i}), "fdr337:badOption", sprintf("case %d", i));
end
f_int = call(struct("delta_f_mhz", int32([0 1 2])));      % integers are fine
f_dbl = call(struct("delta_f_mhz", [0 1 2]));
tc.verifyEqual(f_int, f_dbl);
end

function test_rt06_curve_and_requirement_types(tc)
td = tc.TestData;
tc.verifyError(@() fdr_sm337_vec_rev1('<2', '(0', td.rx_off, td.rx_att), "fdr337:badCurve");
tc.verifyError(@() fdr_sm337_vec_rev1([10 1 0], [40 0 0]*(1+1i), td.rx_off, td.rx_att), ...
    "fdr337:badCurve");
tc.verifyError(@() fdr_required_offset_rev1((0:5).', (0:5).'*10, '4'), "fdr337:badRequirement");
end

% ------- RT-07: too many separations -------
function test_rt07_size_guard(tc)
td = tc.TestData;
t0 = tic;
tc.verifyError(@() fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("step_mhz", 1e-7)), "fdr337:tooManySeparations");
tc.verifyLessThan(toc(t0), 2);                      % fails fast, no allocation
tc.verifyError(@() fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0:10, "max_separations", 5)), "fdr337:tooManySeparations");
end

% ------- RT-08: docs and messages -------
function test_rt08_too_short_curve(tc)
tc.verifyError(@() fdr_check_curve_rev1(0, 0, "TX"), "fdr337:tooShort");
end

function test_rt08_psd_rounding_tolerance(tc)
off = [0 1 2 10 20];
lev = [70.8 70.8000001 70.8 40 20];
tc.verifyError(@() fdr_mask_from_psd_rev1(off, lev), "fdr337:peakNotOnTune");
[o, a] = fdr_mask_from_psd_rev1(off, lev, 1e-3);
tc.verifyEqual(o, [20 10 2 1 0]);
tc.verifyEqual(a, [50.8 30.8 0 0 0], "AbsTol", 1e-9);
end

function test_rt08_matrix_separations_are_column_major(tc)
td = tc.TestData;
f = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 1; 2 3]));
g = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 2 1 3]));
tc.verifyEqual(f, g);
end

function test_rt08_flat_outer_slope_warns(tc)
td = tc.TestData;
tc.verifyWarning(@() fdr_sm337_vec_rev1([10 5 0], [0 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0)), "fdr337:flatOuterSlope");
end

% ------- Numerics F4: default window per separation -------
function test_f4_result_independent_of_other_separations(tc)
% FDR at 5 MHz used to change by 0.58 dB when 500 MHz was in the same call.
o1 = struct("delta_f_mhz", 5, "tx_slope_db_dec", 10, "rx_slope_db_dec", 60);
o2 = o1; o2.delta_f_mhz = [5 500];
f1 = fdr_sm337_vec_rev1([5 1 0], [20 0 0], [1 0.2 0], [40 0 0], o1);
f2 = fdr_sm337_vec_rev1([5 1 0], [20 0 0], [1 0.2 0], [40 0 0], o2);
tc.verifyEqual(f2(1), f1, "AbsTol", 1e-6);
end

function test_f4_default_window_value_closed_form(tc)
% Kills window-factor mutants (numerics M6): with shallow slopes the
% result depends on the window, so check it against the closed form at the
% documented default L = 2*(largest offset + 1). TX flat to f0 = 2 MHz then
% 20 dB/decade (a = 2); RX flat to g0 = 0.5 MHz then 40 dB/decade (c = 4).
f0 = 2; g0 = 0.5; a = 2; c = 4; m = a + c;
L = 2 * (10*f0 + 1);                                % largest offset 20 MHz
num = 2 * (f0 + f0^a * (f0^(1-a) - L^(1-a)) / (a - 1));
mid = g0^c * (g0^(1-c) - f0^(1-c)) / (c - 1);
last = f0^a * g0^c * (f0^(1-m) - L^(1-m)) / (m - 1);
otr_exact = 10 * log10(num / (2 * (g0 + mid + last)));
[f, ~, otr] = fdr_sm337_vec_rev1([10*f0 f0 0], [20 0 0], [10*g0 g0 0], [40 0 0], ...
    struct("delta_f_mhz", 0));
tc.verifyEqual(f, otr_exact, "AbsTol", 1e-4);
tc.verifyEqual(otr, otr_exact, "AbsTol", 1e-4);
end

function test_f4_compat_window_closed_form(tc)
% Kills numerics M13: the compat window is 2*end, end = largest offset + 1.
f0 = 2; g0 = 0.5; a = 2; c = 4; m = a + c;
L = 2 * (10*f0 + 1);
num = 2 * (f0 + f0^a * (f0^(1-a) - L^(1-a)) / (a - 1));
mid = g0^c * (g0^(1-c) - f0^(1-c)) / (c - 1);
last = f0^a * g0^c * (f0^(1-m) - L^(1-m)) / (m - 1);
otr_exact = 10 * log10(num / (2 * (g0 + mid + last)));
[f, ~, ~, ~, d] = fdr_modelii_compat_rev1(NaN, 0, [10*f0 f0 0], [10*g0 g0 0], ...
    [20 0 0], [40 0 0], [], [], 1);
tc.verifyEqual(f(d == 0), otr_exact, "AbsTol", 1e-4);
end

% ------- Numerics F7: eq. (6) approximation with an undefined bandwidth -------
function test_f7_otr_approx_nan(tc)
% TX flat at 2 dB beyond 1 MHz (0 dB/decade outer slope) never reaches
% 3 dB, so B_T is undefined. (With any positive slope the exact bandwidth
% search finds the crossing, however far out.)
td = tc.TestData;
tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("fdr337:flatOuterSlope"));
[~, ~, ~, info] = fdr_sm337_vec_rev1([10 1 0], [2 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0, "tx_slope_db_dec", 0));
tc.verifyTrue(isnan(info.b_t_mhz));
tc.verifyTrue(isnan(info.otr_approx_db));
end

function test_bandwidth_exact_far_crossing(tc)
% 2 dB at 10 MHz, then 0.5 dB/decade: reaches 3 dB two decades out, at
% 1000 MHz, so B_T = 2000 MHz exactly (hand-derived: 2 + 0.5*log10(f/10) = 3).
c = fdr_make_curve_rev1([10 1 0], [2 0 0], 0.5, "TX");
tc.verifyEqual(fdr_curve_bandwidth_rev1(c, 3), 2000, "RelTol", 1e-12);
end

% ------- Second review, RT-12: rounding-noise innermost attenuation -------
function test_rt12_rounding_noise_att1(tc)
% att(1) = 3.55e-15 dB put the knee on the breakpoint in floating point and
% griddedInterpolant failed ("Sample points must be unique").
c = fdr_make_curve_rev1([30 10.5 0], [20 3.55e-15 0], [], "TX");
tc.verifyEqual(c.knee, 10.5);
td = tc.TestData;
f_noise = fdr_sm337_vec_rev1([30 10.5 0], [20 3.55e-15 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 10]));
f_zero = fdr_sm337_vec_rev1([30 10.5 0], [20 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 10]));
tc.verifyEqual(f_noise, f_zero, "AbsTol", 1e-9);   % noise changes nothing
end

% ------- Second review, RT-13: inner slope just above flat -------
function test_rt13_nearly_flat_inner_slope_errors(tc)
% 45 dB at 5 MHz falling 0.08 dB/decade inward: the knee underflowed to
% 0 MHz and griddedInterpolant crashed; at 0.17 dB/decade it sat at
% 2.4e-270 MHz with 217869 template nodes. Both now error noPassband.
td = tc.TestData;
tc.verifyError(@() fdr_sm337_vec_rev1([20 5 0], [45 44.95 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0)), "fdr337:noPassband");
tc.verifyError(@() fdr_make_curve_rev1([20 5 0], [45 44.9 0], [], "TX"), "fdr337:noPassband");
end

function test_rt13_six_decade_limit_boundary(tc)
% 60 dB at 1 MHz, outer slope 10 dB/decade, single breakpoint: the knee is
% exactly 6 decades in (allowed). 61 dB is 6.1 decades (error).
c = fdr_make_curve_rev1([1 0], [60 0], 10, "TX");
tc.verifyEqual(c.knee, 1e-6, "RelTol", 1e-12);
tc.verifyError(@() fdr_make_curve_rev1([1 0], [61 0], 10, "TX"), "fdr337:noPassband");
end

% ------- Second review, RT-15: falling outermost points, no slope -------
function test_rt15_negative_inferred_slope_warns_and_clamps(tc)
% RX [30 20 5 1 0]/[50 55 30 3 0]: attenuation falls from 55 to 50 dB
% between 20 and 30 MHz. The outer slope is clamped to 0 (FDR then tends to
% the 50 dB plateau) and the warning says so. FDR_ModelII_vector_rev2 kept
% the falling slope and gave 26.6 dB at 200 MHz (documented difference).
tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("fdr337:nonMonotonicLevel"));
c = tc.verifyWarning(@() fdr_make_curve_rev1([30 20 5 1 0], [50 55 30 3 0], [], "RX"), ...
    "fdr337:flatOuterSlope");
tc.verifyEqual(c.slope, 0);
[msg, ~] = lastwarn;
tc.verifySubstring(msg, "falling attenuation");
end

% ------- Second review, RT-16: passband ripple accepted -------
function test_rt16_passband_ripple_mask_runs(tc)
% PSD peaking at 0 MHz with 0.1-0.4 dB in-band ripple: att at 10 MHz is
% 0.2 dB and at 20 MHz 0.1 dB (falling outward). It used to error
% noPassband; now it runs with fdr337:passbandRipple, the region inside
% 10 MHz is 0 dB, and it matches the oracle (same rule).
[o, a] = fdr_mask_from_psd_rev1([0 10 20 40 49 50 60 100], ...
    [70.8 70.6 70.7 70.5 70.4 40 20 10]);
tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("fdr337:nonMonotonicLevel"));
opts = struct("delta_f_mhz", [0 30 60 120], "tx_slope_db_dec", -60);
td = tc.TestData;
f = tc.verifyWarning(@() fdr_sm337_vec_rev1(o, a, td.rx_off, td.rx_att, opts), ...
    "fdr337:passbandRipple");
w = warning("off", "fdr337:passbandRipple"); restore = onCleanup(@() warning(w));
[~, ~, ~, info] = fdr_sm337_vec_rev1(o, a, td.rx_off, td.rx_att, opts);
r = fdr_sm337_reference_rev1(o, a, td.rx_off, td.rx_att, opts.delta_f_mhz, ...
    info.f_lim_mhz, -60, []);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
c = fdr_make_curve_rev1(o, a, -60, "TX");
tc.verifyEqual(fdr_curve_level_rev1(c, [0 5 9.99]), [0 0 0], "AbsTol", 1e-12);
end

function test_rt16_three_db_boundary(tc)
% 3 dB or more with a flat inner slope is still noPassband.
tc.verifyError(@() fdr_make_curve_rev1([20 5 0], [3 3 0], -60, "TX"), "fdr337:noPassband");
w = warning("off", "fdr337:passbandRipple"); restore = onCleanup(@() warning(w));
c = fdr_make_curve_rev1([20 5 0], [2.99 2.99 0], -60, "TX");
tc.verifyLessThan(c.knee, 5);
end

% ------- Second review, RT-17: char and logical outside opts -------
function test_rt17_char_logical_rejected_everywhere(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], [], "TX");
tc.verifyError(@() fdr_required_offset_rev1('0123', [0 2 4 6], 4), "MATLAB:validators:mustBeNumeric");
tc.verifyError(@() fdr_required_offset_rev1([0 1 2], 'abc', 98), "MATLAB:validators:mustBeNumeric");
tc.verifyError(@() fdr_mask_from_psd_rev1([0 1], [0 0.5], '1'), "MATLAB:validators:mustBeNumeric");
tc.verifyError(@() fdr_mask_from_psd_rev1([false true], [0 -3]), "MATLAB:validators:mustBeNumeric");
tc.verifyError(@() fdr_make_curve_rev1([10 1 0], [40 0 0], '6', "TX"), "fdr337:badSlope");
tc.verifyError(@() fdr_curve_level_rev1(c, '5'), "MATLAB:validators:mustBeNumeric");
tc.verifyError(@() fdr_curve_bandwidth_rev1(c, '3'), "MATLAB:validators:mustBeNumeric");
end

% ------- Second review, RT-18: integer, single, sparse, vector slopes -------
function test_rt18_numeric_classes_become_double(tc)
td = tc.TestData;
base = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, struct("step_mhz", 1));
f1 = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, struct("step_mhz", int32(1)));
[f2, d2, otr2] = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("step_mhz", single(1), "f_lim_mhz", single(60)));
f3 = fdr_sm337_vec_rev1(sparse([10 1 0]), sparse([40 0 0]), td.rx_off, td.rx_att, struct("step_mhz", 1));
tc.verifyEqual(f1, base);
tc.verifyClass(f2, "double"); tc.verifyClass(d2, "double"); tc.verifyClass(otr2, "double");
tc.verifyEqual(f3, base);
tc.verifyError(@() fdr_modelii_compat_rev1(NaN, 1, [10 1 0], td.rx_off, [40 0 0], td.rx_att, ...
    [-60 -60], [], 1), "fdr337:badSlope");
end

% ------- Second review, RT-19: default-grid size guard counts exactly -------
function test_rt19_default_grid_count_exact(tc)
% Largest offset 2.3 MHz, step 0.1: 0:0.1:3.3 has 34 points (the floor
% estimate said 33, and 34 values came back with max_separations = 33).
tc.verifyError(@() fdr_sm337_vec_rev1([2.3 1 0], [40 3 0], [2.3 1 0], [40 3 0], ...
    struct("step_mhz", 0.1, "max_separations", 33)), "fdr337:tooManySeparations");
[~, d] = fdr_sm337_vec_rev1([2.3 1 0], [40 3 0], [2.3 1 0], [40 3 0], ...
    struct("step_mhz", 0.1, "max_separations", 34));
tc.verifyNumElements(d, 34);
end

% ------- Second review, RT-20: compat keeps the size guard -------
function test_rt20_compat_size_guard(tc)
td = tc.TestData;
% end = 25 MHz, step 2e-5 MHz -> 2.5e6 separations > 1e6
t0 = tic;
tc.verifyError(@() fdr_modelii_compat_rev1(NaN, 1, [10 1 0], td.rx_off, [40 0 0], ...
    td.rx_att, -60, -60, 2e-5), "fdr337:tooManySeparations");
tc.verifyLessThan(toc(t0), 5);
end

% ------- Second review, RT-21: shallow outer slope warns -------
function test_rt21_shallow_slope_warns(tc)
tc.verifyWarning(@() fdr_make_curve_rev1([10 1 0], [40 0 0], 1e-9, "TX"), "fdr337:shallowOuterSlope");
tc.verifyWarning(@() fdr_make_curve_rev1([10 1 0], [40 0 0], 10, "TX"), "fdr337:shallowOuterSlope");
tc.verifyWarningFree(@() fdr_make_curve_rev1([10 1 0], [40 0 0], 10.5, "TX"));
% The CLAUDE.md noPassband fix example runs warning-free with a slope.
td = tc.TestData;
tc.verifyWarningFree(@() fdr_sm337_vec_rev1([20 5.001 5 0], [45 45 0 0], td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 10], "tx_slope_db_dec", -60)));
end

% ------- Second review, RT-22: compat warns once -------
function test_rt22_compat_nonmonotonic_warns_once(tc)
% A rippled TX curve used to raise fdr337:nonMonotonicLevel twice (compat
% checked the curves, then fdr_sm337_vec_rev1 checked them again). evalc
% captures the warning text shown in the Command Window.
td = tc.TestData; %#ok<NASGU> used inside evalc
w = warning("on", "fdr337:nonMonotonicLevel"); restore = onCleanup(@() warning(w));
out = evalc("fdr_modelii_compat_rev1(NaN, 1, [10 5 1 0], td.rx_off, [40 50 3 0], td.rx_att, -60, -60, 1);");
tc.verifyEqual(count(out, "not nonincreasing"), 1);
end

% ------- Second review, RT-23: empty option fields mean the default -------
function test_rt23_empty_fields_are_defaults(tc)
td = tc.TestData;
f_def = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att);
f_emp = fdr_sm337_vec_rev1([10 1 0], [40 0 0], td.rx_off, td.rx_att, ...
    struct("step_mhz", [], "pts_per_decade", [], "max_matrix", [], ...
    "max_separations", [], "f_lim_mhz", [], "delta_f_mhz", []));
tc.verifyEqual(f_emp, f_def);
end

% ------- Second review, mutation M7: default window grows with |df| -------
function test_m7_default_window_follows_separation(tc)
% Separations beyond every offset: the default window must be
% 2 x (|df| + 1) there, and FDR must match the oracle on those windows.
td = tc.TestData;
d = [0 10 50 150];
[f, ~, ~, info] = fdr_sm337_vec_rev1([22 6.85 2.2 0.45 0.34 0], [60 40 20 3 0 0], ...
    td.rx_off, td.rx_att, struct("delta_f_mhz", d));
tc.verifyEqual(info.f_lim_mhz, 2 * (max(24, d(:)) + 1));
r = fdr_sm337_reference_rev1([22 6.85 2.2 0.45 0.34 0], [60 40 20 3 0 0], ...
    td.rx_off, td.rx_att, d, info.f_lim_mhz);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end

% ------- Second review, RT-24: compat leaves the warning state unchanged -------
function test_rt24_compat_restores_warning_state(tc)
% compat silences curve warnings while it builds trans_mask; it used to
% restore only one of the three, leaving shallowOuterSlope and
% passbandRipple off for the rest of the session.
td = tc.TestData;
before = warning;
fdr_modelii_compat_rev1(NaN, 1, [10 1 0], td.rx_off, [40 0 0], td.rx_att, -60, -60, 1);
tc.verifyEqual(warning, before);
end

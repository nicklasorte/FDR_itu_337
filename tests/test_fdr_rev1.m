function tests = test_fdr_rev1
%TEST_FDR_REV1 Unit tests for src/fdr (Rec. ITU-R SM.337-6 FDR).
%   Run from the repository root:  runtests("tests")
%   One group of tests per function. The SM.337 checks are:
%     - eq. (2) against fdr_sm337_reference_rev1 (adaptive quadrature)
%     - eq. (2) against a closed form for power-law curves
%     - eq. (4) on-tune rejection and the eq. (6) approximation, K = 10
%     - eq. (3) FDR = OTR + OFR, with OFR equal to the emission mask for a
%       narrow receiver
%   The eq. (6) pulse case (K = 20) isn't checked: it applies to pulse
%   spectra, not to emission masks, and the language versions of
%   SM.337-6 differ on K for non-coherent signals.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename("fullpath")));
tc.TestData.paths = path;
addpath(genpath(fullfile(root, "src")));
addpath(fullfile(root, "tests"));
addpath(fullfile(root, "tests", "legacy"));      % FDR_ModelII_vector_rev2 oracle
% Synthetic test curves (not system data). tx_a is a typical pulsed-radar
% emission mask; tx_subkhz has sub-kHz inner breakpoints that a uniform
% grid can't resolve; rx is a representative receiver selectivity.
tc.TestData.tx_a_off = [22 6.85 2.2 0.45 0.34 0];
tc.TestData.tx_a_att = [60 40 20 3 0 0];
tc.TestData.tx_subkhz_off = [16.775 4.84 1.395 0.000486 0.000119237 0];
tc.TestData.tx_subkhz_att = [60 40 20 3 0 0];
tc.TestData.rx_off = [24 16 3 1 0.5 0];
tc.TestData.rx_att = [90 60 40 20 3 0];
end

function teardownOnce(tc)
path(tc.TestData.paths);
end

% ---------------- fdr_opts_rev1 ----------------
function test_opts_defaults(tc)
o = fdr_opts_rev1(struct());
tc.verifyEqual(o.step_mhz, 1);
tc.verifyEqual(o.pts_per_decade, 400);
tc.verifyEmpty(o.delta_f_mhz);
tc.verifyEmpty(o.f_lim_mhz);
tc.verifyEqual(o.max_matrix, 2e7);
end

function test_opts_keeps_given(tc)
o = fdr_opts_rev1(struct("step_mhz", 0.25, "f_lim_mhz", 80));
tc.verifyEqual(o.step_mhz, 0.25);
tc.verifyEqual(o.f_lim_mhz, 80);
end

function test_opts_errors(tc)
tc.verifyError(@() fdr_opts_rev1(struct("stepmhz", 1)), "fdr337:unknownOption");
tc.verifyError(@() fdr_opts_rev1(struct("step_mhz", 0)), "fdr337:badOption");
tc.verifyError(@() fdr_opts_rev1(struct("pts_per_decade", 2)), "fdr337:badOption");
tc.verifyError(@() fdr_opts_rev1(struct("f_lim_mhz", -1)), "fdr337:badOption");
end

% ---------------- fdr_check_curve_rev1 ----------------
function test_check_curve_returns_rows(tc)
[o, a] = fdr_check_curve_rev1([2; 1; 0], [20; 3; 0], "TX");
tc.verifySize(o, [1 3]);
tc.verifySize(a, [1 3]);
end

function test_check_curve_errors(tc)
tc.verifyError(@() fdr_check_curve_rev1([2 1 0], [20 0], "TX"), "fdr337:lengthMismatch");
tc.verifyError(@() fdr_check_curve_rev1([2 1 0.1], [20 3 0], "TX"), "fdr337:notEndingAtZero");
tc.verifyError(@() fdr_check_curve_rev1([2 1 0], [20 3 1], "TX"), "fdr337:notEndingAtZero");
tc.verifyError(@() fdr_check_curve_rev1([1 2 0], [20 3 0], "TX"), "fdr337:offsetsNotDescending");
tc.verifyError(@() fdr_check_curve_rev1([2 2 0], [20 3 0], "TX"), "fdr337:offsetsNotDescending");
tc.verifyError(@() fdr_check_curve_rev1([2 1 0], [-20 3 0], "TX"), "fdr337:negativeLevel");
end

function test_check_curve_warns_nonmonotonic(tc)
tc.verifyWarning(@() fdr_check_curve_rev1([3 2 1 0], [20 30 3 0], "RX"), ...
    "fdr337:nonMonotonicLevel");
end

% ---------------- fdr_make_curve_rev1 ----------------
function test_make_curve_fields(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], [], "TX");
tc.verifyEqual(c.off, [1 10]);
tc.verifyEqual(c.att, [0 40]);
tc.verifyEqual(c.slope, 40, "AbsTol", 1e-12);       % last two points
tc.verifyEqual(c.slope_in, 40, "AbsTol", 1e-12);
end

function test_make_curve_given_slope(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], -60, "TX");
tc.verifyEqual(c.slope, 60);                        % sign-insensitive
end

function test_make_curve_errors(tc)
tc.verifyError(@() fdr_make_curve_rev1([1 0], [0 0], [], "TX"), "fdr337:needSlope");
tc.verifyError(@() fdr_make_curve_rev1([10 1 0], [40 0 0], Inf, "TX"), "fdr337:badSlope");
end

% ---------------- fdr_curve_level_rev1 ----------------
function test_level_breakpoints_and_interp(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], [], "TX");
tc.verifyEqual(fdr_curve_level_rev1(c, [1 10 sqrt(10)]), [0 40 20], "AbsTol", 1e-12);
end

function test_level_symmetric_flat_and_extrapolated(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], 60, "TX");
tc.verifyEqual(fdr_curve_level_rev1(c, [-3 3]), fdr_curve_level_rev1(c, [3 -3]));
tc.verifyEqual(fdr_curve_level_rev1(c, [0 0.1 -0.5]), [0 0 0]);   % passband
tc.verifyEqual(fdr_curve_level_rev1(c, 100), 100, "AbsTol", 1e-12);   % 40 + 60
end

function test_level_keeps_shape(tc)
c = fdr_make_curve_rev1([10 1 0], [40 0 0], [], "TX");
f = rand(4, 5) * 20;
tc.verifySize(fdr_curve_level_rev1(c, f), [4 5]);
tc.verifyGreaterThanOrEqual(fdr_curve_level_rev1(c, f), 0);
end

% ---------------- fdr_curve_bandwidth_rev1 ----------------
function test_bandwidth_3db(tc)
c = fdr_make_curve_rev1(tc.TestData.tx_a_off, tc.TestData.tx_a_att, [], "TX");
tc.verifyEqual(fdr_curve_bandwidth_rev1(c, 3), 0.9, "RelTol", 1e-3);     % 2 x 0.45
tc.verifyEqual(fdr_curve_bandwidth_rev1(c, 20), 4.4, "RelTol", 1e-3);    % 2 x 2.2
end

function test_bandwidth_never_reached(tc)
c = tc.verifyWarning(@() fdr_make_curve_rev1([10 1 0], [5 0 0], 0, "TX"), ...
    "fdr337:flatOuterSlope");                          % flat at 5 dB beyond 10
tc.verifyTrue(isnan(fdr_curve_bandwidth_rev1(c, 30)));
end

% ---------------- fdr_node_template_rev1 ----------------
function test_template_contents(tc)
c = fdr_make_curve_rev1(tc.TestData.tx_a_off, tc.TestData.tx_a_att, [], "TX");
t = fdr_node_template_rev1(c, 30, 100);
tc.verifyTrue(iscolumn(t));
tc.verifyTrue(issorted(t));
tc.verifyEqual(numel(unique(t)), numel(t));
tc.verifyEqual(min(t), -30, "AbsTol", 1e-9);
tc.verifyEqual(max(t), 30, "AbsTol", 1e-9);
tc.verifyTrue(all(ismember([0 0.34 -0.34 6.85 -22], t)));
end

function test_template_drops_outside_breakpoints(tc)
c = fdr_make_curve_rev1(tc.TestData.tx_a_off, tc.TestData.tx_a_att, [], "TX");
t = fdr_node_template_rev1(c, 10, 50);
tc.verifyLessThanOrEqual(max(abs(t)), 10 + 1e-9);
tc.verifyFalse(any(abs(t) == 22));
end

% ---------------- fdr_sm337_vec_rev1: SM.337-6 checks ----------------
function test_eq2_against_reference(tc)
d = [0 0.25 0.5 1 2 3 5 8 12 20 30];
td = tc.TestData;
[f, ~, ~, info] = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", d));
r = fdr_sm337_reference_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, d, info.f_lim_mhz);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end

function test_eq2_subkhz_breakpoints(tc)
td = tc.TestData;
d = [0 3 6 9 12 18];
t0 = tic;
[f, ~, ~, info] = fdr_sm337_vec_rev1(td.tx_subkhz_off, td.tx_subkhz_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", d));
tc.verifyLessThan(toc(t0), 5);          % FDR_ModelII_vector_rev2 needs ~6e6 samples here
r = fdr_sm337_reference_rev1(td.tx_subkhz_off, td.tx_subkhz_att, td.rx_off, td.rx_att, d, info.f_lim_mhz);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end

function test_eq2_closed_form_power_law(tc)
% TX flat to f0 then st dB/decade; RX flat to g0 then sr dB/decade. With
% P = min(1,(f/f0)^-a) and |H|^2 = min(1,(f/g0)^-c), eq. (2) at df = 0 has
% a closed form on |f| <= L.
f0 = 2; g0 = 0.5; st = 60; sr = 80; L = 50;
a = st / 10; c = sr / 10; m = a + c;
num = 2 * (f0 + f0^a * (f0^(1-a) - L^(1-a)) / (a - 1));
mid = g0^c * (g0^(1-c) - f0^(1-c)) / (c - 1);            % g0 < f0
last = f0^a * g0^c * (f0^(1-m) - L^(1-m)) / (m - 1);
otr_exact = 10 * log10(num / (2 * (g0 + mid + last)));
[f, ~, otr] = fdr_sm337_vec_rev1([10*f0 f0 0], [st 0 0], [10*g0 g0 0], [sr 0 0], ...
    struct("delta_f_mhz", 0, "f_lim_mhz", L));
tc.verifyEqual(f, otr_exact, "AbsTol", 1e-3);
tc.verifyEqual(otr, otr_exact, "AbsTol", 1e-3);
end

function test_eq6_otr_approximation(tc)
% Near-rectangular curves (200 dB/decade skirts): OTR -> 10*log10(B_T/B_R)
% for B_R < B_T and -> 0 for B_R > B_T (eq. 6, K = 10)
f0 = 1;
for g = [0.125 0.25 0.5 4]
    [~, ~, otr, info] = fdr_sm337_vec_rev1([10*f0 f0 0], [200 0 0], [10*g g 0], [200 0 0], ...
        struct("delta_f_mhz", 0));
    tc.verifyEqual(otr, max(0, 10*log10(f0/g)), "AbsTol", 0.02);
    tc.verifyEqual(info.otr_approx_db, max(0, 10*log10(info.b_t_mhz/info.b_r_mhz)), "AbsTol", 1e-9);
end
end

function test_eq3_ofr_equals_mask_for_narrow_rx(tc)
td = tc.TestData;
d = [1 2.2 4 6.85 15 22];
[f, ~, otr] = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, [0.01 0.001 0], [200 0 0], ...
    struct("delta_f_mhz", [0 d]));
c = fdr_make_curve_rev1(td.tx_a_off, td.tx_a_att, [], "TX");
tc.verifyEqual(f(1), otr, "AbsTol", 1e-9);
tc.verifyEqual(f(2:end) - otr, fdr_curve_level_rev1(c, d).', "AbsTol", 0.01);
end

% ---------------- fdr_sm337_vec_rev1: properties ----------------
function test_properties(tc)
td = tc.TestData;
[f, d] = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, ...
    struct("step_mhz", 0.5));
tc.verifyGreaterThanOrEqual(f, -1e-9);                 % |H|^2 <= 1
tc.verifyGreaterThanOrEqual(diff(f), -1e-9);           % nondecreasing in |df|
tc.verifyEqual(d(1), 0);
tc.verifyEqual(d(end), 25, "AbsTol", 1e-9);            % default max offset + 1
end

function test_symmetric_and_duplicates(tc)
td = tc.TestData;
f = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [-5 5 2 -2 5]));
tc.verifyEqual(f(1), f(2));
tc.verifyEqual(f(3), f(4));
tc.verifyEqual(f(2), f(5));
end

function test_blocks_do_not_change_result(tc)
td = tc.TestData;
o = struct("delta_f_mhz", 0:1:20);
f1 = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, o);
o.max_matrix = 1;                                      % one separation per block
f2 = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, o);
tc.verifyEqual(f1, f2, "AbsTol", 1e-10);
end

function test_converged_in_node_density(tc)
td = tc.TestData;
o = struct("delta_f_mhz", [0 1 3 10]);
f1 = fdr_sm337_vec_rev1(td.tx_subkhz_off, td.tx_subkhz_att, td.rx_off, td.rx_att, o);
o.pts_per_decade = 4000;
f2 = fdr_sm337_vec_rev1(td.tx_subkhz_off, td.tx_subkhz_att, td.rx_off, td.rx_att, o);
tc.verifyEqual(f1, f2, "AbsTol", 1e-3);
end

function test_wider_rx_gives_zero_otr(tc)
[~, ~, otr] = fdr_sm337_vec_rev1([10 1 0], [200 0 0], [100 10 0], [200 0 0], ...
    struct("delta_f_mhz", 0));
tc.verifyEqual(otr, 0, "AbsTol", 0.01);
end

function test_vec_errors(tc)
td = tc.TestData;
tc.verifyError(@() fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 NaN])), "fdr337:badOption");
tc.verifyError(@() fdr_sm337_vec_rev1([1 2 0], [3 0 0], td.rx_off, td.rx_att), ...
    "fdr337:offsetsNotDescending");
end

function test_against_fdr_modelii_vector_rev2(tc)
% Cross-check with FDR_ModelII_vector_rev2 (tests/legacy) on a case its
% uniform grid can handle.
tc.assumeTrue(exist("FDR_ModelII_vector_rev2", "file") == 2, ...
    "FDR_ModelII_vector_rev2 not on the path");
td = tc.TestData;
[f_old, ~, ~, ~, d_old] = FDR_ModelII_vector_rev2(NaN, 0, td.tx_a_off, td.rx_off, ...
    td.tx_a_att, td.rx_att, [], [], 1);
o = struct("delta_f_mhz", d_old(:), "f_lim_mhz", 2 * max(abs(d_old)));
f_new = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, o);
tc.verifyEqual(f_new, f_old(:), "AbsTol", 0.05);
end

% ---------------- fdr_required_offset_rev1 ----------------
function test_required_offset_interpolates(tc)
d = (0:5)';
f = [0 10 20 30 40 50]';
tc.verifyEqual(fdr_required_offset_rev1(d, f, 25), 2.5, "AbsTol", 1e-12);
tc.verifyEqual(fdr_required_offset_rev1(d, f, [0 -3 60]), [0 0 Inf]);
end

function test_required_offset_uses_right_envelope(tc)
d = (0:4)';
f = [0 30 10 40 50]';                  % dip at 2 MHz: 30 dB doesn't hold beyond 1
tc.verifyEqual(fdr_required_offset_rev1(d, f, 30), 2 + 20/30, "AbsTol", 1e-12);
end

function test_required_offset_on_fdr_curve(tc)
td = tc.TestData;
[f, d] = fdr_sm337_vec_rev1(td.tx_a_off, td.tx_a_att, td.rx_off, td.rx_att, ...
    struct("step_mhz", 0.1));
dr = fdr_required_offset_rev1(d, f, 40);
tc.verifyGreaterThanOrEqual(interp1(d, f, dr), 40 - 1e-6);
tc.verifyLessThan(interp1(d, f, dr - 0.1), 40);
end

function test_required_offset_errors(tc)
tc.verifyError(@() fdr_required_offset_rev1([0 1 1]', [0 1 2]', 1), "fdr337:notIncreasing");
tc.verifyError(@() fdr_required_offset_rev1(0, 0, 1), "fdr337:badCurve");
end

% ---------------- fdr_sm337_reference_rev1 (test oracle) ----------------
function test_reference_closed_form(tc)
f0 = 2; g0 = 0.5; st = 60; sr = 80; L = 50;
a = st / 10; c = sr / 10; m = a + c;
num = 2 * (f0 + f0^a * (f0^(1-a) - L^(1-a)) / (a - 1));
mid = g0^c * (g0^(1-c) - f0^(1-c)) / (c - 1);
last = f0^a * g0^c * (f0^(1-m) - L^(1-m)) / (m - 1);
otr_exact = 10 * log10(num / (2 * (g0 + mid + last)));
r = fdr_sm337_reference_rev1([10*f0 f0 0], [st 0 0], [10*g0 g0 0], [sr 0 0], 0, L);
tc.verifyEqual(r, otr_exact, "AbsTol", 1e-6);
end

% ---------------- fdr_logtrap_rev1 ----------------
function test_logtrap_exact_for_exponential(tc)
% A 52 dB drop over 0.1 MHz, linear in dB: exact with two nodes
x = [50; 50.1];
y = 10 .^ (-[0; 52] / 10);
k = 52 / 10 * log(10) / 0.1;                        % decay rate (1/MHz)
exact = (1 - exp(-k * 0.1)) / k;
tc.verifyEqual(fdr_logtrap_rev1(x, y), exact, "RelTol", 1e-12);
tc.verifyGreaterThan(trapz(x, y) / exact, 5);       % trapezoid overcounts
end

function test_logtrap_constant_and_linear_limits(tc)
x = (0:0.5:3).';
tc.verifyEqual(fdr_logtrap_rev1(x, 2 * ones(size(x))), 6, "AbsTol", 1e-12);
tc.verifyEqual(fdr_logtrap_rev1(x, exp(x)), exp(3) - 1, "RelTol", 1e-12);
end

function test_logtrap_columns_own_nodes(tc)
x = [0 0; 1 2; 2 4];
y = ones(3, 2);
tc.verifyEqual(fdr_logtrap_rev1(x, y), [2; 4], "AbsTol", 1e-12);
tc.verifyEqual(fdr_logtrap_rev1((0:2).', ones(3, 2)), [2; 2], "AbsTol", 1e-12);
end

function test_logtrap_zero_values_fall_back(tc)
tc.verifyEqual(fdr_logtrap_rev1([0; 1; 2], [0; 1; 0]), 1, "AbsTol", 1e-12);
end

function test_logtrap_errors_and_single_node(tc)
tc.verifyError(@() fdr_logtrap_rev1(ones(3, 2), ones(2, 2)), "fdr337:sizeMismatch");
tc.verifyEqual(fdr_logtrap_rev1([1 2], [3 4]), [0; 0]);
end

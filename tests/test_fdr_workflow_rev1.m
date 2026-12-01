function tests = test_fdr_workflow_rev1
%TEST_FDR_WORKFLOW_REV1 Tests for the OOBE-mask workflow and legacy compatibility.
%   Covers fdr_mask_from_psd_rev1 and fdr_modelii_compat_rev1, and checks
%   both against the legacy FDR_ModelII_vector_rev2 (tests/legacy) on
%   synthetic curves and on the 7 GHz base station OOBE example from
%   nicklasorte/7GHz_OOBE_FDR init_test_oobe_fdr_rev4.
%   Run from the repository root:  runtests("tests")
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename("fullpath")));
tc.TestData.paths = path;
addpath(fullfile(root, "src"));
addpath(fullfile(root, "tests"));
addpath(fullfile(root, "tests", "legacy"));
% Synthetic test curves (not system data)
tc.TestData.tx_off = [22 6.85 2.2 0.45 0.34 0];
tc.TestData.tx_att = [60 40 20 3 0 0];
tc.TestData.rx_off = [24 16 3 1 0.5 0];
tc.TestData.rx_att = [90 60 40 20 3 0];
% 7 GHz example: OOBE mask and the placeholder RX of init_test_oobe_fdr_rev4
[off, eirp] = fixture_7ghz_oobe_mask_rev1();
[tc.TestData.bs_off, tc.TestData.bs_att] = fdr_mask_from_psd_rev1(off, eirp);
tc.TestData.rx7_off = fliplr([0 25 26 28 40 50]);
tc.TestData.rx7_att = fliplr([0 0.1 3 6 40 60]);
tc.TestData.sep7 = abs(7350 - 7475);              % 125 MHz
end

function teardownOnce(tc)
path(tc.TestData.paths);
end

% ---------------- fdr_mask_from_psd_rev1 ----------------
function test_mask_normalizes_and_flips(tc)
[o, a] = fdr_mask_from_psd_rev1([0 1 2 5], [10 10 -3 -30]);
tc.verifyEqual(o, [5 2 1 0]);
tc.verifyEqual(a, [40 13 0 0]);
end

function test_mask_any_order_and_columns(tc)
[o, a] = fdr_mask_from_psd_rev1([5; 0; 2; 1], [-30; 10; -3; 10]);
tc.verifyEqual(o, [5 2 1 0]);
tc.verifyEqual(a, [40 13 0 0]);
end

function test_mask_matches_legacy_normalization(tc)
% Same result as the normalize-and-fliplr lines in init_test_oobe_fdr_rev4
[off, eirp] = fixture_7ghz_oobe_mask_rev1();
legacy_off = fliplr(off.');
legacy_att = fliplr(abs(eirp.' - max(eirp)));
tc.verifyEqual(tc.TestData.bs_off, legacy_off);
tc.verifyEqual(tc.TestData.bs_att, legacy_att, "AbsTol", 1e-12);
end

function test_mask_output_is_valid_curve(tc)
[o, a] = fdr_check_curve_rev1(tc.TestData.bs_off, tc.TestData.bs_att, "TX");
tc.verifyEqual(o(end), 0);
tc.verifyEqual(a(end), 0);
end

function test_mask_errors(tc)
tc.verifyError(@() fdr_mask_from_psd_rev1([0 1], [0 1 2]), "fdr337:lengthMismatch");
tc.verifyError(@() fdr_mask_from_psd_rev1([1 2], [0 -3]), "fdr337:noOnTune");
tc.verifyError(@() fdr_mask_from_psd_rev1([0 1 1], [0 -3 -4]), "fdr337:duplicateOffset");
tc.verifyError(@() fdr_mask_from_psd_rev1([0 1 2], [0 3 -10]), "fdr337:peakNotOnTune");
tc.verifyError(@() fdr_mask_from_psd_rev1([0 1 2], [0 NaN -10]), "MATLAB:validators:mustBeFinite");
tc.verifyError(@() fdr_mask_from_psd_rev1([0 -1], [0 -3]), "MATLAB:validators:mustBeNonnegative");
end

% ---------------- fdr_modelii_compat_rev1 ----------------
function test_compat_output_shapes(tc)
td = tc.TestData;
[f, ED, VD, otr, d, s, tm] = fdr_modelii_compat_rev1(NaN, 7, td.tx_off, td.rx_off, ...
    td.tx_att, td.rx_att, [], [], 0.5);
tc.verifyTrue(iscolumn(f));
tc.verifyTrue(isrow(d));
tc.verifyEqual(numel(f), numel(d));
tc.verifyEqual(d(1), -25);                         % -(max offset 24 + 1)
tc.verifyEqual(d(end), 25);
tc.verifyEqual(otr, min(f));
tc.verifyEqual(s, f(d == 7));
tc.verifySize(ED, [2*numel(td.tx_off) - 1, 2]);
tc.verifySize(VD, [2*numel(td.rx_off) - 1, 2]);
tc.verifyLessThanOrEqual(VD(:, 2), 0);             % legacy sign convention
tc.verifyGreaterThanOrEqual(ED(:, 2), 0);
tc.verifySize(tm, [numel(d), 2]);
tc.verifyLessThanOrEqual(tm(:, 2), 0);
end

function test_compat_large_separation_extends_grid(tc)
td = tc.TestData;
[~, ~, ~, ~, d] = fdr_modelii_compat_rev1(NaN, 60, td.tx_off, td.rx_off, ...
    td.tx_att, td.rx_att, [], [], 1);
tc.verifyEqual(d(end), 60);
end

function test_compat_matches_legacy_synthetic(tc)
td = tc.TestData;
args = {NaN, 7, td.tx_off, td.rx_off, td.tx_att, td.rx_att, -60, -60, 1};
[f_old, ED_old, VD_old, otr_old, d_old, s_old, tm_old] = FDR_ModelII_vector_rev2(args{:});
[f_new, ED_new, VD_new, otr_new, d_new, s_new, tm_new] = fdr_modelii_compat_rev1(args{:});
tc.verifyEqual(d_new, d_old);
tc.verifyEqual(ED_new, ED_old);
tc.verifyEqual(VD_new, VD_old);
tc.verifyEqual(f_new, f_old, "AbsTol", 0.05);
tc.verifyEqual(otr_new, otr_old, "AbsTol", 0.05);
tc.verifyEqual(s_new, s_old, "AbsTol", 0.05);
tc.verifyEqual(tm_new, tm_old, "AbsTol", 1e-9);
end

function test_compat_matches_legacy_7ghz_oobe(tc)
% The 7GHz_OOBE_FDR example: base station OOBE mask against the
% placeholder RX, -60 dB/decade outer slopes, 125 MHz separation.
td = tc.TestData;
sep = td.sep7;
calc = ceil(sep * 1.25);                            % as in init_test_oobe_fdr_rev4
args = {NaN, calc, td.bs_off, td.rx7_off, td.bs_att, td.rx7_att, -60, -60, 1};
t0 = tic;
[f_old, ~, ~, otr_old, d_old] = FDR_ModelII_vector_rev2(args{:});
t_old = toc(t0);
t0 = tic;
[f_new, ~, ~, otr_new, d_new] = fdr_modelii_compat_rev1(args{:});
t_new = toc(t0);
tc.log(1, sprintf("7 GHz OOBE: legacy %.2f s, new %.2f s", t_old, t_new));
tc.verifyEqual(d_new, d_old);
tc.verifyEqual(f_new, f_old, "AbsTol", 0.05);
tc.verifyEqual(otr_new, otr_old, "AbsTol", 0.05);
% FDR at the 125 MHz separation, the number the legacy script reports
tc.verifyEqual(f_new(d_new == sep), f_old(d_old == sep), "AbsTol", 0.05);
end

function test_7ghz_exact_separation_matches_oracle(tc)
% fdr_sm337_vec_rev1 at exactly 125 MHz against the adaptive-quadrature
% oracle, on the 2 x span window the legacy script uses.
td = tc.TestData;
sep = td.sep7;
end_freq = max([max(td.rx7_off) + 1, max(td.bs_off) + 1, ceil(sep * 1.25)]);
o = struct("delta_f_mhz", [0 sep], "f_lim_mhz", 2 * end_freq, ...
    "tx_slope_db_dec", -60, "rx_slope_db_dec", -60);
f = fdr_sm337_vec_rev1(td.bs_off, td.bs_att, td.rx7_off, td.rx7_att, o);
r = fdr_sm337_reference_rev1(td.bs_off, td.bs_att, td.rx7_off, td.rx7_att, ...
    [0 sep], 2 * end_freq, -60, -60);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end

function test_compat_errors(tc)
td = tc.TestData;
tc.verifyError(@() fdr_modelii_compat_rev1(NaN, 1, td.tx_off, td.rx_off, ...
    td.tx_att, td.rx_att, [], [], 0), "fdr337:badStep");
tc.verifyError(@() fdr_modelii_compat_rev1(NaN, 1, [1 2 0], td.rx_off, ...
    [3 0 0], td.rx_att), "fdr337:offsetsNotDescending");
end

function tests = test_fdr_api_rev1
%TEST_FDR_API_REV1 Tests for the public interface of FDR_itu_337.
%   Covers setup_fdr337_rev1, the example script, input shapes, default
%   grids and windows, and the info output of fdr_sm337_vec_rev1. The
%   SM.337-6 equation checks are in test_fdr_rev1.
%   Run from the repository root:  runtests("tests")
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.root = fileparts(fileparts(mfilename("fullpath")));
tc.TestData.paths = path;
addpath(fullfile(tc.TestData.root, "tests"));
% Synthetic test curves (not system data)
tc.TestData.tx_off = [22 6.85 2.2 0.45 0.34 0];
tc.TestData.tx_att = [60 40 20 3 0 0];
tc.TestData.rx_off = [24 16 3 1 0.5 0];
tc.TestData.rx_att = [90 60 40 20 3 0];
end

function teardownOnce(tc)
path(tc.TestData.paths);
end

% ---------------- setup_fdr337_rev1 ----------------
function test_setup_adds_src_and_returns_root(tc)
addpath(tc.TestData.root);
root = setup_fdr337_rev1();
tc.verifyEqual(string(root), string(tc.TestData.root));
tc.verifyEqual(exist("fdr_sm337_vec_rev1", "file"), 2);
p = strsplit(path, pathsep);
tc.verifyTrue(any(strcmp(p, fullfile(tc.TestData.root, "src"))));
end

function test_setup_is_idempotent(tc)
addpath(tc.TestData.root);
setup_fdr337_rev1();
n1 = numel(strsplit(path, pathsep));
setup_fdr337_rev1();
tc.verifyEqual(numel(strsplit(path, pathsep)), n1);
end

% ---------------- example script ----------------
function test_example_runs(tc)
f = fullfile(tc.TestData.root, "examples", "example_fdr_basic_rev1.m"); %#ok<NASGU> used by evalc
out = evalc("run(f)");
tc.verifySubstring(out, "OTR (eq. 4)");
tc.verifySubstring(out, "Separation for FDR >= 40 dB");
close all;
end

% ---------------- fdr_sm337_vec_rev1 interface ----------------
function test_column_and_row_inputs_match(tc)
td = tc.TestData;
o = struct("delta_f_mhz", [0 2 5 10]);
f_row = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, o);
f_col = fdr_sm337_vec_rev1(td.tx_off(:), td.tx_att(:), td.rx_off(:), td.rx_att(:), o);
tc.verifyEqual(f_col, f_row);
end

function test_outputs_are_columns(tc)
td = tc.TestData;
[f, d] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", [0 1 2]));
tc.verifyTrue(iscolumn(f));
tc.verifyTrue(iscolumn(d));
tc.verifyEqual(d, [0; 1; 2]);
end

function test_default_grid_and_window(tc)
td = tc.TestData;
[~, d, ~, info] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, ...
    struct("step_mhz", 2));
tc.verifyEqual(d, (0:2:25).');                      % 0 : step : max offset + 1
% Per separation, 2 x (max(largest offset 24, |df|) + 1); every df here
% is <= 24 MHz, so every window is 50 MHz.
tc.verifyEqual(info.f_lim_mhz, repmat(2 * (24 + 1), numel(d), 1));
end

function test_otr_equals_fdr_at_zero(tc)
td = tc.TestData;
[f, ~, otr] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0));
tc.verifyEqual(f, otr, "AbsTol", 1e-6);
end

function test_info_fields(tc)
td = tc.TestData;
[~, ~, ~, info] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0));
for name = ["otr_approx_db", "b_t_mhz", "b_r_mhz", "n_nodes", "f_lim_mhz"]
    tc.verifyTrue(isfield(info, name), name);
end
tc.verifyEqual(info.b_t_mhz, 0.9, "RelTol", 1e-3);  % 2 x 0.45 MHz
tc.verifyEqual(info.b_r_mhz, 1.0, "RelTol", 1e-3);  % 2 x 0.5 MHz (3 dB point)
end

function test_given_f_lim_is_used(tc)
td = tc.TestData;
[~, ~, ~, info] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, ...
    struct("delta_f_mhz", 0, "f_lim_mhz", 80));
tc.verifyEqual(info.f_lim_mhz, 80);
end

function test_outer_slope_option_changes_far_fdr(tc)
% A steeper RX outer slope can only raise FDR far from tune.
td = tc.TestData;
o = struct("delta_f_mhz", 40, "f_lim_mhz", 100);
f_default = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, o);
o.rx_slope_db_dec = 200;
f_steep = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.rx_off, td.rx_att, o);
tc.verifyGreaterThan(f_steep, f_default);
end

function test_identical_tx_rx_small_otr(tc)
% Same curve for TX and RX: OTR is positive (the RX cuts the TX skirts)
% but small, and FDR is nonnegative everywhere.
td = tc.TestData;
[f, ~, otr] = fdr_sm337_vec_rev1(td.tx_off, td.tx_att, td.tx_off, td.tx_att, ...
    struct("delta_f_mhz", 0:0.5:10));
tc.verifyGreaterThanOrEqual(otr, 0);
tc.verifyLessThan(otr, 3);
tc.verifyGreaterThanOrEqual(f, -1e-9);
end

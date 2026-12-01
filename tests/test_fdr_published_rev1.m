function tests = test_fdr_published_rev1
%TEST_FDR_PUBLISHED_REV1 FDR checks taken from other organizations' published methods.
%   Each test reproduces a closed form or input convention that someone
%   else published, so the library is checked against sources outside
%   this repository:
%
%     1. 3GPP TR 36.942 (E-UTRA RF system scenarios), adjacent channel
%        interference ratio: ACIR = 1 / (1/ACLR + 1/ACS), in linear terms.
%        For two equal-bandwidth channels with flat in-channel spectra,
%        transmitter leakage ACLR across the adjacent channel and receiver
%        rejection ACS outside its channel, FDR at one channel spacing is
%        the ACIR (plus small terms this test computes exactly).
%        https://www.etsi.org/deliver/etsi_TR/136900_136999/136942/15.00.00_60/tr_136942v150000p.pdf
%
%     2. NTIA Technical Memorandum 09-461 (5 GHz RLAN/radar model), FDR.m:
%        co-channel FDR = max(0, 10*log10(B_tx / B_rx)), the same as
%        Rec. ITU-R SM.337-6 eq. (6) with K = 10.
%        https://its.ntia.gov/publications/download/tm_09-461_0.pdf
%
%     3. NTIA Report 15-516 (Behm, DeMinco, Riley, Vu, 2015) gives
%        emission spectra and receiver selectivity as -3, -20, and -60 dB
%        bandwidths, and states OTR ~ 10*log10(B_r/B_i) when B_r <= B_i.
%        The test turns curves in that format into the library's
%        one-sided convention (halve each bandwidth) and checks OTR, the
%        quadrature oracle, and the narrow-transmitter limit, where FDR
%        approaches the receiver selectivity at the separation.
%        https://www.govinfo.gov/content/pkg/GOVPUB-C60-PURL-gpo88211/pdf/GOVPUB-C60-PURL-gpo88211.pdf
%
%   All curves here are synthetic examples in each source's format, not
%   system data.
%   Run from the repository root:  runtests("tests")
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(mfilename("fullpath")));
tc.TestData.paths = path;
addpath(fullfile(root, "src"));
addpath(fullfile(root, "tests"));
end

function teardownOnce(tc)
path(tc.TestData.paths);
end

% ---------------- 1. 3GPP TR 36.942 ACIR ----------------
function [off, att] = stepped_curve(edges_mhz, levels_db, step_mhz)
% Stepped mask in the library convention. edges_mhz are ascending one-sided
% channel edges (MHz); levels_db(i) is the attenuation (dB) from
% edges_mhz(i) out to edges_mhz(i+1). Each step rises over step_mhz, so
% the curve stays strictly descending in offset as the library requires.
off = 0;
att = 0;
for i = 1:numel(edges_mhz)
    prev = att(end);
    off = [off, edges_mhz(i), edges_mhz(i) + step_mhz]; %#ok<AGROW> tiny, test only
    att = [att, prev, levels_db(i)];                    %#ok<AGROW>
end
off = fliplr(off);
att = fliplr(att);
end

function test_acir_3gpp_equal_bandwidths(tc)
% The 300 dB plateaus use a 0 dB/decade outer slope on purpose.
tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("fdr337:flatOuterSlope"));
% Two 10 MHz channels at 10 MHz spacing. TX: 0 dB in channel, ACLR dB
% across the adjacent channel (5-15 MHz), 300 dB beyond. RX: 0 dB in
% channel, ACS dB from 5 to 25 MHz, 300 dB beyond.
b = 10;                                   % channel bandwidth (MHz)
d = 1e-9;                                 % step width (MHz)
for pair = [45 33; 45 45; 30 50].'        % [ACLR; ACS] in dB, examples
    aclr = pair(1); acs = pair(2);
    [tx_off, tx_att] = stepped_curve([b/2, 3*b/2, 100], [aclr, 300, 300], d);
    [rx_off, rx_att] = stepped_curve([b/2, 5*b/2, 100], [acs, 300, 300], d);
    o = struct("delta_f_mhz", b, "tx_slope_db_dec", 0, "rx_slope_db_dec", 0);
    f = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, o);
    a = 10^(-aclr/10); s = 10^(-acs/10);
    % Exact for these masks (hand-derived). Each step holds about
    % d/ln(10^(L/10)) MHz of power, about 1e-10 MHz here, so the steps and
    % the 300 dB regions change FDR by less than 1e-5 dB. (With d = 1e-6
    % MHz the steps alone moved FDR by 0.001 dB at ACLR = ACS = 45 dB.)
    %   numerator   = b (channel) + 2*b*a (both leakage bands)
    %   denominator = b*a (TX leakage in RX channel)
    %               + b*s (TX channel in RX ACS region)
    %               + b*a*s (TX far leakage band in RX ACS region)
    exact = 10*log10((b + 2*b*a) / (b*a + b*s + b*a*s));
    acir = -10*log10(a + s);              % 3GPP TR 36.942 ACIR
    tc.verifyEqual(f, exact, "AbsTol", 1e-3, sprintf("ACLR %g, ACS %g", aclr, acs));
    tc.verifyEqual(f, acir, "AbsTol", 0.01, sprintf("ACIR, ACLR %g, ACS %g", aclr, acs));
end
end

% ---------------- 2. NTIA TM 09-461 FDR.m ----------------
function test_tm09461_cochannel(tc)
% Near-rectangular curves: flat to B/2, then 2000 dB/decade. FDR.m in TM
% 09-461 gives max(0, 10*log10(Btx/Brx)), which assumes rectangular
% filters. Skirt power is about (B/2)/(n-1) per side for a slope of 10*n
% dB/decade, so with 300 dB/decade skirts and Btx = Brx = 10 MHz the true
% OTR is 0.074 dB, not 0. At 2000 dB/decade it is about 0.011 dB.
for bw = [20 1; 1 20; 10 10; 40 2.5].'        % [Btx; Brx] (MHz)
    btx = bw(1); brx = bw(2);
    [~, ~, otr] = fdr_sm337_vec_rev1([5*btx, btx/2, 0], [2000, 0, 0], ...
        [5*brx, brx/2, 0], [2000, 0, 0], struct("delta_f_mhz", 0));
    expected = max(0, 10*log10(btx/brx));     % TM 09-461 FDR.m
    tc.verifyEqual(otr, expected, "AbsTol", 0.05, sprintf("Btx %g, Brx %g", btx, brx));
end
end

% ---------------- 3. NTIA Report 15-516 filter-point format ----------------
function [off, att] = from_filter_points(bw_mhz)
% bw_mhz: two-sided -3, -20, -60 dB bandwidths (MHz), the format of
% NTIA Report 15-516 Tables 1 and 2. Returns the one-sided library curve.
% Inside half the 3 dB bandwidth the level follows the slope between the
% 3 dB and 20 dB points, clamped at 0 dB (library curve model).
off = [bw_mhz(3), bw_mhz(2), bw_mhz(1)] / 2;
off = [off, 0];
att = [60, 20, 3, 0];
end

function test_ntia1516_filter_points_against_oracle(tc)
% Narrow emission (-3/-20/-60 dB bandwidths 0.2/0.6/4.5 MHz) into a wide
% receiver (27/35/50 MHz), filter-point format of NTIA Report 15-516.
[tx_off, tx_att] = from_filter_points([0.2 0.6 4.5]);
[rx_off, rx_att] = from_filter_points([27 35 50]);
d = [0 5 10 13.5 15 17.5 20 25 30];
[f, ~, ~, info] = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, ...
    struct("delta_f_mhz", d));
r = fdr_sm337_reference_rev1(tx_off, tx_att, rx_off, rx_att, d, info.f_lim_mhz);
tc.verifyEqual(f, r(:), "AbsTol", 1e-3);
end

function test_ntia1516_otr_when_rx_wider(tc)
% B_r > B_i: the receiver passes the whole emission, OTR ~ 0 dB.
[tx_off, tx_att] = from_filter_points([0.2 0.6 4.5]);
[rx_off, rx_att] = from_filter_points([27 35 50]);
[~, ~, otr] = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, ...
    struct("delta_f_mhz", 0));
tc.verifyEqual(otr, 0, "AbsTol", 0.01);
end

function test_ntia1516_otr_when_rx_narrower(tc)
% B_r <= B_i: OTR ~ 10*log10(B_i/B_r) (NTIA Report 15-516 p. 17, the
% same as SM.337-6 eq. 6). Real skirts make it approximate, so the check
% is within 1 dB, and the exact value comes from the oracle.
[tx_off, tx_att] = from_filter_points([8.0 11.0 16.0]);   % wide emission
[rx_off, rx_att] = from_filter_points([0.95 2.0 5.0]);    % narrow IF
[~, ~, otr, info] = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, ...
    struct("delta_f_mhz", 0));
tc.verifyEqual(otr, 10*log10(8.0/0.95), "AbsTol", 1.0);
r = fdr_sm337_reference_rev1(tx_off, tx_att, rx_off, rx_att, 0, info.f_lim_mhz);
tc.verifyEqual(otr, r, "AbsTol", 1e-3);
end

function test_ntia1516_narrow_tx_tracks_rx_selectivity(tc)
% A very narrow transmitter samples the receiver response: OFR(df) is the
% RX attenuation at df (mirror of the eq. 3 narrow-receiver check).
[rx_off, rx_att] = from_filter_points([27 35 50]);
d = [15 17.5 20 22.5 25];
[f, ~, otr] = fdr_sm337_vec_rev1([0.01 0.001 0], [200 0 0], rx_off, rx_att, ...
    struct("delta_f_mhz", [0 d]));
rx = fdr_make_curve_rev1(rx_off, rx_att, [], "RX");
tc.verifyEqual(f(2:end) - otr, fdr_curve_level_rev1(rx, d).', "AbsTol", 0.01);
end

function [off_mhz, eirp_dbm_mhz] = fixture_7ghz_oobe_mask_rev1()
%FIXTURE_7GHZ_OOBE_MASK_REV1 Base station EIRP/OOBE mask from 7GHz_OOBE_FDR.
%   [off_mhz, eirp_dbm_mhz] = fixture_7ghz_oobe_mask_rev1() returns the
%   boresight EIRP PSD (dBm/MHz) against offset from center (MHz) that
%   calc_oobe_7ghz_rev1 in nicklasorte/7GHz_OOBE_FDR (commit b439332)
%   computes for the inputs in init_test_oobe_fdr_rev4: 100 MHz carrier at
%   7350 MHz, OOBE -13 dBm/MHz to 20 MHz past the edge and -30 dBm/MHz
%   beyond, 37.5 dBm per transceiver. Same arithmetic, without the file
%   output and plot. Tests only.

B = 100; fc = 7350; P_TRX = 37.5;
edge1 = fc + B/2;
oobeSeg = [edge1, edge1 + 20, -13; edge1 + 20, Inf, -30];
N_TRX = 128; G_elem = 6.4; N_elem_sub = 6; MN = 64;
rhoBP = [0 1; 0.5 1; 1.0 0.125; 1.5 0.063; 2.5 0];
dfMax = B * 2.5; dfStep = 1; epsF = 0.1;

P_inband_psd = P_TRX + 10*log10(N_TRX) - 10*log10(B);
A_sub = G_elem + 10*log10(N_elem_sub);
bnd = [fc + B/2; oobeSeg(:,1); oobeSeg(:,2)];
bnd = bnd(isfinite(bnd) & bnd >= fc & bnd < fc + dfMax);
df = unique([(0:dfStep:dfMax).'; bnd - fc + epsF]);
f = fc + df;
rho = interp1(rhoBP(:,1), rhoBP(:,2), abs(df)/B, "linear", 0);
G = A_sub + 10*log10(1 + rho*(MN - 1));
Pc = nan(size(df));
Pc(df <= B/2) = P_inband_psd;
for k = 1:size(oobeSeg, 1)
    idx = (df > B/2) & (f > oobeSeg(k,1)) & (f <= oobeSeg(k,2));
    Pc(idx) = oobeSeg(k,3);
end
off_mhz = round(df, 6);
eirp_dbm_mhz = round(Pc + G, 2);
end

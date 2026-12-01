%EXAMPLE_FDR_BASIC_REV1 FDR curve and required separation for one TX/RX pair.
%   Run from the repository root:  run("examples/example_fdr_basic_rev1.m")
%   The curves are synthetic, for illustration only.

root = fileparts(fileparts(mfilename("fullpath")));
run(fullfile(root, "setup_fdr337_rev1.m"));

% Transmitter emission mask: offsets (MHz) descending to 0, attenuation
% (dB) at each offset, ending at (0 MHz, 0 dB).
tx_off_mhz = [22 6.85 2.2 0.45 0.34 0];
tx_att_db  = [60 40   20  3    0    0];

% Receiver selectivity, same convention.
rx_off_mhz = [24 16 3  1  0.5 0];
rx_att_db  = [90 60 40 20 3   0];

% FDR at 0 to 30 MHz separation in 0.25 MHz steps
opts = struct("delta_f_mhz", 0:0.25:30);
[fdr_db, delta_f_mhz, otr_db, info] = fdr_sm337_vec_rev1( ...
    tx_off_mhz, tx_att_db, rx_off_mhz, rx_att_db, opts);

fprintf("OTR (eq. 4): %.2f dB; eq. (6) approximation: %.2f dB\n", ...
    otr_db, info.otr_approx_db);
fprintf("3 dB bandwidths: B_T = %.3f MHz, B_R = %.3f MHz\n", ...
    info.b_t_mhz, info.b_r_mhz);

% Smallest separation that gives at least 40 dB of FDR
df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, 40);
fprintf("Separation for FDR >= 40 dB: %.3f MHz\n", df_req_mhz);

if usejava("desktop")                  % plot only in an interactive session
    figure;
    plot(delta_f_mhz, fdr_db, "LineWidth", 1.5);
    grid on;
    xlabel("Frequency separation \Deltaf (MHz)");
    ylabel("FDR (dB)");
    title("FDR, Rec. ITU-R SM.337-6 Annex 1 eq. (2)");
    xline(df_req_mhz, "--", "FDR = 40 dB");
end

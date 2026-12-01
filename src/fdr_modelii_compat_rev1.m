function [FDR_dB, ED, VD, OTR, DeltaFreq, single_fdr_loss, trans_mask] = fdr_modelii_compat_rev1(app, freq_sep, array_tx_rf, array_rx_if, array_tx_mask, array_rx_insert_loss, TXSlope, RXSlope, Delta_Freq_Step)
%FDR_MODELII_COMPAT_REV1 Drop-in replacement for FDR_ModelII_vector_rev2.
%   [FDR_dB, ED, VD, OTR, DeltaFreq, single_fdr_loss, trans_mask] =
%   fdr_modelii_compat_rev1(app, freq_sep, array_tx_rf, array_rx_if,
%   array_tx_mask, array_rx_insert_loss, TXSlope, RXSlope, Delta_Freq_Step)
%   takes the same inputs and returns the same outputs as
%   FDR_ModelII_vector_rev2 (nicklasorte/Basic_Functions and
%   nicklasorte/7GHz_OOBE_FDR), but computes FDR with fdr_sm337_vec_rev1.
%   Replace the function name in an existing script; nothing else changes.
%
%   Inputs (same as FDR_ModelII_vector_rev2):
%     app                   unused; kept for call compatibility
%     freq_sep              separation (MHz) for single_fdr_loss
%     array_tx_rf, array_tx_mask        TX offsets (MHz, descending to 0)
%                                       and attenuation (dB, positive, ending 0)
%     array_rx_if, array_rx_insert_loss RX offsets and attenuation, same rules
%     TXSlope, RXSlope      outer slope (dB/decade, sign ignored) or [] to
%                           extrapolate from the last two points
%     Delta_Freq_Step       output grid step (MHz), default 1
%
%   Outputs (same as FDR_ModelII_vector_rev2):
%     FDR_dB           FDR (dB) on DeltaFreq, column
%     ED               two-sided TX mask [offset MHz, attenuation dB (+)]
%     VD               two-sided RX selectivity [offset MHz, -attenuation dB]
%     OTR              min(FDR_dB)
%     DeltaFreq        -end:step:end (MHz), row, where end = max(largest
%                      TX or RX offset + 1, |freq_sep|)
%     single_fdr_loss  FDR at the DeltaFreq point nearest freq_sep. For the
%                      exact value at freq_sep, call fdr_sm337_vec_rev1 with
%                      opts.delta_f_mhz = freq_sep.
%     trans_mask       [DeltaFreq', -TX attenuation'] (dB, <= 0)
%
%   The integration window is |f| <= 2*end, the same as
%   FDR_ModelII_vector_rev2. Results agree with it to its discretization
%   error; fdr_sm337_vec_rev1 doesn't need a uniform grid, so it's faster
%   and more accurate on masks with closely spaced breakpoints.

arguments
    app %#ok<INUSA> unused, kept for call compatibility
    freq_sep (1,1) double {mustBeFinite}
    array_tx_rf double {mustBeVector, mustBeFinite}
    array_rx_if double {mustBeVector, mustBeFinite}
    array_tx_mask double {mustBeVector, mustBeFinite}
    array_rx_insert_loss double {mustBeVector, mustBeFinite}
    TXSlope double = []
    RXSlope double = []
    Delta_Freq_Step double = 1
end
if isempty(Delta_Freq_Step)
    Delta_Freq_Step = 1;
end
if ~(isscalar(Delta_Freq_Step) && Delta_Freq_Step > 0)
    error("fdr337:badStep", "Delta_Freq_Step must be a positive scalar (MHz).");
end

[tx_off, tx_att] = fdr_check_curve_rev1(array_tx_rf, array_tx_mask, "TX");
[rx_off, rx_att] = fdr_check_curve_rev1(array_rx_if, array_rx_insert_loss, "RX");

end_freq = max([max(rx_off) + 1, max(tx_off) + 1, abs(freq_sep)]);
DeltaFreq = -end_freq:Delta_Freq_Step:end_freq;

opts = struct("delta_f_mhz", DeltaFreq, "f_lim_mhz", 2 * end_freq, ...
    "tx_slope_db_dec", TXSlope, "rx_slope_db_dec", RXSlope);
FDR_dB = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, opts);

OTR = min(FDR_dB);
[~, k] = min(abs(DeltaFreq - freq_sep));
single_fdr_loss = FDR_dB(k);

ED = [[-tx_off, flip(tx_off(1:end-1))].', [tx_att, flip(tx_att(1:end-1))].'];
VD = [[-rx_off, flip(rx_off(1:end-1))].', -[rx_att, flip(rx_att(1:end-1))].'];

tx = fdr_make_curve_rev1(tx_off, tx_att, TXSlope, "TX");
trans_mask = [DeltaFreq.', -fdr_curve_level_rev1(tx, DeltaFreq).'];
end

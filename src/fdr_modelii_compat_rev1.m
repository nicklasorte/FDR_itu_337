function [FDR_dB, ED, VD, OTR, DeltaFreq, single_fdr_loss, trans_mask] = fdr_modelii_compat_rev1(app, freq_sep, array_tx_rf, array_rx_if, array_tx_mask, array_rx_insert_loss, TXSlope, RXSlope, Delta_Freq_Step)
%FDR_MODELII_COMPAT_REV1 Drop-in replacement for FDR_ModelII_vector_rev2.
%
%   [FDR_dB, ED, VD, OTR, DeltaFreq, single_fdr_loss, trans_mask] =
%       fdr_modelii_compat_rev1(app, freq_sep, array_tx_rf, array_rx_if,
%       array_tx_mask, array_rx_insert_loss, TXSlope, RXSlope,
%       Delta_Freq_Step)
%
%   Takes the inputs of FDR_ModelII_vector_rev2 (nicklasorte/Basic_Functions
%   and nicklasorte/7GHz_OOBE_FDR) and returns its seven outputs with the
%   same sizes, orientations, and sign conventions, but computes FDR with
%   fdr_sm337_vec_rev1. To move an old script over, replace the function
%   name. Results agree with FDR_ModelII_vector_rev2 to its discretization
%   error (0.003 dB on the 7GHz_OOBE_FDR example) and are closer to the
%   exact integral.
%
%   Differences from FDR_ModelII_vector_rev2 (each one is a bug or a
%   dangerous input in the old function):
%     - Positive slopes. The old function applied TXSlope = +60 as an
%       attenuation DEcrease of 60 dB/decade beyond the last point (a
%       spectrum that rises again), with a warning. This function always
%       uses an attenuation increase of |slope| and raises the warning
%       fdr337:positiveSlope, so a sign typo can't flip the roll-off.
%     - Masks whose innermost breakpoint is attenuated with a flat inner
%       slope: the old function errored inside griddedInterpolant; this
%       one errors with fdr337:noPassband and says how to fix the mask.
%     - Seven inputs (no RXSlope) are accepted, meaning RXSlope = [].
%
%   Inputs (same as FDR_ModelII_vector_rev2):
%     app                   unused (App Designer handle); kept so old calls work
%     freq_sep              separation (MHz) for single_fdr_loss
%     array_tx_rf           TX offsets (MHz), descending, ending at 0
%     array_rx_if           RX offsets (MHz), descending, ending at 0
%     array_tx_mask         TX attenuation (dB, positive), ending at 0
%     array_rx_insert_loss  RX attenuation (dB, positive), ending at 0
%     TXSlope, RXSlope      outer slope (dB/decade), or [] to extrapolate
%                           from the two outermost points. Use negative
%                           values such as -60, as the old scripts do.
%     Delta_Freq_Step       output grid step (MHz), default 1
%
%   Outputs (same as FDR_ModelII_vector_rev2):
%     FDR_dB           FDR (dB) on DeltaFreq, column
%     ED               two-sided TX mask, [offset MHz, attenuation dB (+)]
%     VD               two-sided RX selectivity, [offset MHz, -attenuation dB]
%     OTR              min(FDR_dB), as in the old function
%     DeltaFreq        -end : step : end (MHz), row, where
%                      end = max(largest TX or RX offset + 1, |freq_sep|)
%     single_fdr_loss  FDR at the DeltaFreq point nearest freq_sep. For the
%                      exact value at freq_sep, call fdr_sm337_vec_rev1 with
%                      opts.delta_f_mhz = freq_sep.
%     trans_mask       [DeltaFreq', -TX attenuation'] (dB, <= 0)
%
%   Window: |f| <= 2*end for every separation, the same as the old function.
%
%   See also fdr_sm337_vec_rev1.

arguments
    app %#ok<INUSA> unused, kept for call compatibility
    freq_sep (1,1) double {mustBeFinite}
    array_tx_rf {mustBeVector, mustBeFinite}
    array_rx_if {mustBeVector, mustBeFinite}
    array_tx_mask {mustBeVector, mustBeFinite}
    array_rx_insert_loss {mustBeVector, mustBeFinite}
    TXSlope double = []
    RXSlope double = []
    Delta_Freq_Step double = 1
end
% ---- Output grid step, as in the old function (empty means 1 MHz).
if isempty(Delta_Freq_Step)
    Delta_Freq_Step = 1;
end
if ~(isscalar(Delta_Freq_Step) && isfinite(Delta_Freq_Step) && Delta_Freq_Step > 0)
    error("fdr337:badStep", "Delta_Freq_Step must be a positive finite scalar (MHz).");
end

% ---- Positive slopes: the old function took the sign literally.
if (~isempty(TXSlope) && TXSlope > 0) || (~isempty(RXSlope) && RXSlope > 0)
    warning("fdr337:positiveSlope", ...
        ["A positive outer slope is used as an attenuation increase of |slope| dB/decade. " ...
         "FDR_ModelII_vector_rev2 used it as a decrease; use negative slopes, such as -60."]);
end

% ---- Check the curves (row vectors out, errors on bad input).
[tx_off, tx_att] = fdr_check_curve_rev1(array_tx_rf, array_tx_mask, "TX");
[rx_off, rx_att] = fdr_check_curve_rev1(array_rx_if, array_rx_insert_loss, "RX");

% ---- Separation grid and window, exactly as in the old function.
end_freq = max([max(rx_off) + 1, max(tx_off) + 1, abs(freq_sep)]);
DeltaFreq = -end_freq:Delta_Freq_Step:end_freq;

% ---- FDR on that grid with one fixed window, |f| <= 2*end.
opts = struct("delta_f_mhz", DeltaFreq, "f_lim_mhz", 2 * end_freq, ...
    "tx_slope_db_dec", TXSlope, "rx_slope_db_dec", RXSlope, ...
    "max_separations", max(1e6, numel(DeltaFreq)));
FDR_dB = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, opts);

% ---- The remaining outputs, in the old function's conventions.
OTR = min(FDR_dB);                              % old definition: curve minimum
[~, k] = min(abs(DeltaFreq - freq_sep));        % nearest grid point
single_fdr_loss = FDR_dB(k);

% Two-sided curves: mirror the one-sided points about 0 MHz. ED carries
% positive attenuation; VD carries negative (old function's convention).
ED = [[-tx_off, flip(tx_off(1:end-1))].', [tx_att, flip(tx_att(1:end-1))].'];
VD = [[-rx_off, flip(rx_off(1:end-1))].', -[rx_att, flip(rx_att(1:end-1))].'];

% On-tune TX mask sampled on DeltaFreq, in dB below the peak (<= 0). The
% curve warnings were already raised by fdr_sm337_vec_rev1; don't repeat.
w = warning("off", "fdr337:flatOuterSlope");
restore = onCleanup(@() warning(w)); %#ok<NASGU> restores the warning state on exit
tx = fdr_make_curve_rev1(tx_off, tx_att, TXSlope, "TX");
trans_mask = [DeltaFreq.', -fdr_curve_level_rev1(tx, DeltaFreq).'];
end

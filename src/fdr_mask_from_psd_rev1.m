function [off_mhz, att_db] = fdr_mask_from_psd_rev1(offset_mhz, level_db, tol_db)
%FDR_MASK_FROM_PSD_REV1 Turn a PSD or EIRP mask (absolute levels) into an FDR curve.
%
%   [off_mhz, att_db] = fdr_mask_from_psd_rev1(offset_mhz, level_db)
%   [off_mhz, att_db] = fdr_mask_from_psd_rev1(offset_mhz, level_db, tol_db)
%
%   Converts a one-sided spectrum given as absolute levels, for example
%   EIRP PSD in dBm/MHz against offset from the channel center in MHz,
%   into the curve convention of fdr_sm337_vec_rev1:
%
%     off_mhz  offsets (MHz), strictly descending, ending at 0 (row)
%     att_db   attenuation below the on-tune level (dB, positive),
%              ending at 0 (row)
%
%   att_db = level at 0 MHz - level_db. This is the normalize-and-flip
%   step in 7GHz_OOBE_FDR init_test_oobe_fdr_rev4. FDR uses only the shape
%   of the spectrum, so the absolute level drops out.
%
%   Inputs:
%     offset_mhz  one-sided offsets (MHz): nonnegative, unique, any order,
%                 must include 0
%     level_db    level at each offset (any dB unit), finite
%     tol_db      optional, default 0. A level above the on-tune level by
%                 up to tol_db (rounding noise, such as 70.8000001 next to
%                 70.8) is treated as equal to it. Larger excesses error.
%
%   Errors (instead of silently fixing the mask):
%     fdr337:lengthMismatch   inputs differ in length
%     fdr337:noOnTune         no 0 MHz offset
%     fdr337:duplicateOffset  repeated offsets
%     fdr337:peakNotOnTune    some level is more than tol_db above the
%                             level at 0 MHz, so the curve can't be
%                             attenuation below an on-tune peak
%   Non-finite levels (for example NaN gaps between the channel edge and
%   the first OOBE segment) fail the MATLAB mustBeFinite validator: fill
%   or remove them first.
%
%   Example:
%     [off, att] = fdr_mask_from_psd_rev1([0 50 50.1 70 70.1 250], ...
%         [70.8 70.8 19.2 19.2 2.2 2.2]);
%     fdr_db = fdr_sm337_vec_rev1(off, att, rx_off, rx_att, ...
%         struct("delta_f_mhz", 125, "tx_slope_db_dec", -60));
%
%   See also fdr_sm337_vec_rev1.

arguments
    offset_mhz {mustBeNumeric, mustBeReal, mustBeVector, mustBeFinite, mustBeNonnegative}
    level_db {mustBeNumeric, mustBeReal, mustBeVector, mustBeFinite}
    tol_db (1,1) {mustBeNumeric, mustBeReal, mustBeNonnegative, mustBeFinite} = 0
end
% mustBeNumeric rejects char and logical (a char tol_db '1' would be 49 dB).
offset_mhz = double(full(offset_mhz(:).'));
level_db = double(full(level_db(:).'));
tol_db = double(tol_db);
if numel(offset_mhz) ~= numel(level_db)
    error("fdr337:lengthMismatch", ...
        "offset_mhz and level_db differ in length (%d and %d).", ...
        numel(offset_mhz), numel(level_db));
end
if ~any(offset_mhz == 0)
    error("fdr337:noOnTune", "offset_mhz must include the on-tune point, 0 MHz.");
end
if numel(unique(offset_mhz)) ~= numel(offset_mhz)
    error("fdr337:duplicateOffset", "offset_mhz has repeated values.");
end

% Attenuation relative to the on-tune level.
level_0 = level_db(offset_mhz == 0);
att = level_0 - level_db;
excess = -min(att);                     % how far the highest level is above on-tune
if excess > tol_db
    error("fdr337:peakNotOnTune", ...
        "The level at 0 MHz is %.6g dB below the peak; the curve must peak at " + ...
         "0 MHz. If this is rounding noise, pass tol_db >= %.6g.", excess, excess);
end
att = max(att, 0);                      % rounding noise within tol_db -> 0 dB

% Library convention: offsets descending to 0.
[off_mhz, order] = sort(offset_mhz, "descend");
att_db = att(order);
end

function [off_mhz, att_db] = fdr_mask_from_psd_rev1(offset_mhz, level_db)
%FDR_MASK_FROM_PSD_REV1 Turn a PSD or EIRP mask into an FDR curve.
%   [off_mhz, att_db] = fdr_mask_from_psd_rev1(offset_mhz, level_db)
%   converts a one-sided spectrum given as absolute levels (for example
%   EIRP PSD in dBm/MHz against offset from center in MHz) into the curve
%   convention of fdr_sm337_vec_rev1:
%
%     off_mhz  offsets (MHz), strictly descending, ending at 0 (row)
%     att_db   positive attenuation below the peak (dB), ending at 0 (row)
%
%   att_db = max(level_db) - level_db, so the peak level is 0 dB. This is
%   the normalize-and-flip step in 7GHz_OOBE_FDR init_test_oobe_fdr_rev4.
%
%   Inputs:
%     offset_mhz  one-sided offsets (MHz), nonnegative, unique, any order,
%                 and must include 0
%     level_db    level (dB-based unit) at each offset, finite
%
%   Errors (instead of silently fixing the mask):
%     fdr337:lengthMismatch   inputs differ in length
%     fdr337:noOnTune         no 0 MHz offset
%     fdr337:duplicateOffset  repeated offsets
%     fdr337:peakNotOnTune    level at 0 MHz is below the peak, so the
%                             curve can't end at (0 MHz, 0 dB)
%   Non-finite levels (for example NaN gaps between the channel edge and
%   the first OOBE segment) fail the mustBeFinite check: fill or remove
%   them before calling.

arguments
    offset_mhz double {mustBeVector, mustBeFinite, mustBeNonnegative}
    level_db double {mustBeVector, mustBeFinite}
end
offset_mhz = offset_mhz(:).';
level_db = level_db(:).';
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

att = max(level_db) - level_db;
[off_mhz, order] = sort(offset_mhz, "descend");
att_db = att(order);
if att_db(end) ~= 0
    error("fdr337:peakNotOnTune", ...
        "The level at 0 MHz is %.6g dB below the peak; the curve must end at (0 MHz, 0 dB).", ...
        att_db(end));
end
end

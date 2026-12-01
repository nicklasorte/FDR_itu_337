function [off, att] = fdr_check_curve_rev1(off, att, tag)
%FDR_CHECK_CURVE_REV1 Check one emission mask or receiver selectivity curve.
%
%   [off, att] = fdr_check_curve_rev1(off, att, tag)
%
%   Checks that a curve follows the library convention and returns it as
%   two row vectors. It errors on anything that would give a wrong but
%   finite FDR later, so that problems surface here with a clear message.
%
%   Curve convention (shared with FDR_ModelII_app and
%   FDR_ModelII_vector_rev2):
%     off  one-sided offsets from the channel center (MHz), strictly
%          descending, last value exactly 0. Example: [22 6.85 2.2 0.45 0]
%     att  attenuation below the peak (dB, positive) at each offset, last
%          value exactly 0. Example: [60 40 20 3 0]
%   tag   label for error messages, for example "TX" or "RX".
%
%   Errors (identifier: meaning):
%     fdr337:badCurve              not real numeric (char, logical, complex)
%     fdr337:lengthMismatch        off and att differ in length
%     fdr337:tooShort              fewer than two points (needs at least
%                                  one nonzero offset plus the 0 point)
%     fdr337:notEndingAtZero       last point isn't (0 MHz, 0 dB)
%     fdr337:offsetsNotDescending  offsets aren't strictly descending
%     fdr337:negativeLevel         an attenuation is negative (a gain)
%   NaN, Inf, and empty inputs fail the MATLAB validators
%   (MATLAB:validators:mustBeFinite, mustBeNonempty).
%
%   Warning:
%     fdr337:nonMonotonicLevel     attenuation rises toward the center
%                                  somewhere. Allowed (some measured masks
%                                  have ripples) but usually a typo.
%
%   See also fdr_make_curve_rev1, fdr_sm337_vec_rev1.

arguments
    off {mustBeFinite, mustBeNonempty}
    att {mustBeFinite, mustBeNonempty}
    tag (1,1) string = "curve"
end

% Reject char, logical, and complex input. Without this check, a char
% vector such as '60' would become the numbers [54 48] with no warning.
if ~isnumeric(off) || ~isreal(off) || ~isnumeric(att) || ~isreal(att)
    error("fdr337:badCurve", ...
        "%s curve: offsets and attenuations must be real numbers (not char, logical, or complex).", tag);
end

% Work with double row vectors whatever the input orientation or class.
off = double(full(off(:).'));
att = double(full(att(:).'));

if numel(off) ~= numel(att)
    error("fdr337:lengthMismatch", ...
        "%s curve: offsets (%d values) and attenuations (%d values) differ in length.", ...
        tag, numel(off), numel(att));
end
if numel(off) < 2
    error("fdr337:tooShort", ...
        "%s curve needs at least one nonzero offset plus the on-tune point (0 MHz, 0 dB).", tag);
end
if off(end) ~= 0 || att(end) ~= 0
    error("fdr337:notEndingAtZero", ...
        "%s curve must end at the on-tune point (0 MHz, 0 dB); it ends at (%g MHz, %g dB).", ...
        tag, off(end), att(end));
end
if any(diff(off) >= 0)
    error("fdr337:offsetsNotDescending", ...
        "%s curve offsets must be strictly descending to 0 (largest first, no repeats).", tag);
end
if any(att < 0)
    error("fdr337:negativeLevel", ...
        "%s curve attenuation must be positive dB below the peak; a negative value is a gain.", tag);
end
% Attenuation should not rise toward the center. diff(att) > 0 means an
% inner point has more attenuation than the point outside it.
if any(diff(att) > 0)
    warning("fdr337:nonMonotonicLevel", ...
        "%s curve attenuation is not nonincreasing toward 0 MHz; check the point order.", tag);
end
end

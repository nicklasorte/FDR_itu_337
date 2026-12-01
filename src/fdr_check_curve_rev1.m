function [off, att] = fdr_check_curve_rev1(off, att, tag)
%FDR_CHECK_CURVE_REV1 Check one emission or selectivity curve.
%   [off, att] = fdr_check_curve_rev1(off, att, tag) errors unless off is a
%   strictly descending vector of offsets (MHz) ending at 0 and att is the
%   matching positive attenuation (dB) ending at 0. Warns when the
%   attenuation isn't nonincreasing toward 0. Returns row vectors. tag
%   ("TX" or "RX") labels the messages.

arguments
    off double {mustBeFinite, mustBeNonempty}
    att double {mustBeFinite, mustBeNonempty}
    tag (1,1) string = "curve"
end
if nargin < 3
    tag = "curve";
end
off = off(:).';
att = att(:).';
if numel(off) ~= numel(att)
    error("fdr337:lengthMismatch", ...
        "%s curve: offsets and attenuations differ in length.", tag);
end
if off(end) ~= 0 || att(end) ~= 0
    error("fdr337:notEndingAtZero", ...
        "%s curve must end at the on-tune point (0 MHz, 0 dB).", tag);
end
if numel(off) < 2 || any(diff(off) >= 0)
    error("fdr337:offsetsNotDescending", ...
        "%s curve offsets must be strictly descending to 0.", tag);
end
if any(att < 0)
    error("fdr337:negativeLevel", ...
        "%s curve attenuation must be positive dB.", tag);
end
if any(diff(att) > 0)
    warning("fdr337:nonMonotonicLevel", ...
        "%s curve attenuation is not nonincreasing toward 0.", tag);
end
end

function df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, fdr_req_db)
%FDR_REQUIRED_OFFSET_REV1 Smallest frequency separation whose FDR meets a requirement.
%
%   df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, fdr_req_db)
%
%   Inverts an FDR curve. A link budget gives the FDR it needs, for example
%       fdr_req_db = I_received_cochannel - I_allowed      (dB)
%   and this returns the smallest separation df on the curve such that FDR
%   meets fdr_req_db at df AND at every larger separation on the curve.
%   The second condition matters when the curve has a local dip (a ripple
%   in a measured mask): a separation just before the dip doesn't count.
%
%   Inputs:
%     delta_f_mhz  separations (MHz), nonnegative, strictly increasing,
%                  at least two points (for example the second output of
%                  fdr_sm337_vec_rev1 on a fine grid such as 0:0.1:100)
%     fdr_db       FDR (dB) at those separations
%     fdr_req_db   required FDR (dB), any size; Inf and -Inf allowed
%
%   Output (same size as fdr_req_db):
%     df_req_mhz   required separation (MHz). Between grid points the
%                  value is interpolated linearly, so use a grid finer than
%                  the precision you need.
%                    = delta_f_mhz(1) when the first point on the curve
%                      already meets the requirement. (This is 0 only when
%                      the curve starts at 0 MHz; earlier versions returned
%                      0 for any curve, red team RT-04.)
%                    = Inf when no separation on the curve meets it
%
%   Example:
%     [f, d] = fdr_sm337_vec_rev1(tx_off, tx_att, rx_off, rx_att, ...
%         struct("delta_f_mhz", 0:0.1:60));
%     df_req = fdr_required_offset_rev1(d, f, 45);   % MHz for FDR >= 45 dB
%
%   Errors: fdr337:badCurve, fdr337:notIncreasing, fdr337:badRequirement.
%
%   See also fdr_sm337_vec_rev1.

arguments
    delta_f_mhz (:,1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeNonnegative}
    fdr_db (:,1) {mustBeNumeric, mustBeReal, mustBeFinite}
    fdr_req_db {mustBeNonNan}
end
% Reject char/logical/complex requirements: '40' would become [52 48].
if ~isnumeric(fdr_req_db) || ~isreal(fdr_req_db)
    error("fdr337:badRequirement", "fdr_req_db must be real numbers (dB).");
end
fdr_req_db = double(full(fdr_req_db));
delta_f_mhz = double(full(delta_f_mhz));        % char/logical rejected above
fdr_db = double(full(fdr_db));
if numel(delta_f_mhz) ~= numel(fdr_db) || numel(delta_f_mhz) < 2
    error("fdr337:badCurve", ...
        "delta_f_mhz and fdr_db need the same length, at least 2 points.");
end
if any(diff(delta_f_mhz) <= 0)
    error("fdr337:notIncreasing", "delta_f_mhz must be strictly increasing.");
end

% Envelope from the right: env(i) is the smallest FDR at separation i or
% beyond, that is, the FDR that is guaranteed from delta_f_mhz(i) out.
% It is nondecreasing, so the first point where env >= r is the answer.
env = flipud(cummin(flipud(fdr_db)));

df_req_mhz = zeros(size(fdr_req_db));
for i = 1:numel(fdr_req_db)                 % few requirements: a loop is clear
    r = fdr_req_db(i);
    if env(1) >= r
        df_req_mhz(i) = delta_f_mhz(1);     % first evaluated point already meets it
    elseif env(end) < r
        df_req_mhz(i) = Inf;                % never met on this curve
    else
        k = find(env >= r, 1);              % first point that meets it (k >= 2)
        % Linear interpolation between the bracketing points. env can be
        % flat (equal values) only where env < r on the left, so the
        % bracket env(k-1) < r <= env(k) has distinct ends.
        df_req_mhz(i) = interp1(env(k-1:k), delta_f_mhz(k-1:k), r);
    end
end
end

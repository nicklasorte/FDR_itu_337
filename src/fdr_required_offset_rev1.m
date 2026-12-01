function df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, fdr_req_db)
%FDR_REQUIRED_OFFSET_REV1 Smallest separation whose FDR meets a requirement.
%   df_req_mhz = fdr_required_offset_rev1(delta_f_mhz, fdr_db, fdr_req_db)
%   inverts an FDR curve: given the FDR a link budget needs (for example
%   FDR_req = I_received - I_allowed, in dB), it returns, for each
%   required FDR in fdr_req_db, the smallest separation df >= 0 such that FDR >= fdr_req_db at df and
%   at every larger separation on the curve, interpolated linearly between
%   grid points. Returns 0 when the on-tune FDR already meets the
%   requirement and Inf when no separation on the curve does.
%
%   delta_f_mhz  separations (MHz), nonnegative, strictly increasing
%   fdr_db       FDR (dB) at those separations
%   fdr_req_db   required FDR (dB), any size

arguments
    delta_f_mhz (:,1) double {mustBeFinite, mustBeNonnegative}
    fdr_db (:,1) double {mustBeFinite}
    fdr_req_db double {mustBeNonNan}
end
if numel(delta_f_mhz) ~= numel(fdr_db) || numel(delta_f_mhz) < 2
    error("fdr337:badCurve", ...
        "delta_f_mhz and fdr_db need the same length, at least 2.");
end
if any(diff(delta_f_mhz) <= 0)
    error("fdr337:notIncreasing", "delta_f_mhz must be strictly increasing.");
end

% Envelope from the right: the FDR that holds at df and beyond
env = flipud(cummin(flipud(fdr_db)));
df_req_mhz = zeros(size(fdr_req_db));
for i = 1:numel(fdr_req_db)
    r = fdr_req_db(i);
    if env(1) >= r
        df_req_mhz(i) = 0;
    elseif env(end) < r
        df_req_mhz(i) = Inf;
    else
        k = find(env >= r, 1);             % first point that meets it
        df_req_mhz(i) = interp1(env(k-1:k), delta_f_mhz(k-1:k), r);
    end
end
end

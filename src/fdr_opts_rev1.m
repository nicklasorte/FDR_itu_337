function opts = fdr_opts_rev1(opts)
%FDR_OPTS_REV1 Fill and check the options of fdr_sm337_vec_rev1.
%   opts = fdr_opts_rev1(opts) adds the default for every missing field and
%   errors on unknown fields or a bad step. Defaults:
%     delta_f_mhz [], step_mhz 1, tx_slope_db_dec [], rx_slope_db_dec [],
%     f_lim_mhz [], pts_per_decade 400, max_matrix 2e7.

arguments
    opts (1,1) struct = struct()
end
if nargin < 1
    opts = struct();
end
def = struct("delta_f_mhz", [], "step_mhz", 1, "tx_slope_db_dec", [], ...
    "rx_slope_db_dec", [], "f_lim_mhz", [], "pts_per_decade", 400, ...
    "max_matrix", 2e7);
names = fieldnames(def);
extra = setdiff(fieldnames(opts), names);
if ~isempty(extra)
    error("fdr337:unknownOption", "Unknown option: %s", extra{1});
end
for i = 1:numel(names)
    if ~isfield(opts, names{i})
        opts.(names{i}) = def.(names{i});
    end
end
if ~(isnumeric(opts.step_mhz) && isscalar(opts.step_mhz) && opts.step_mhz > 0)
    error("fdr337:badStep", "step_mhz must be a positive scalar.");
end
if ~(isnumeric(opts.pts_per_decade) && isscalar(opts.pts_per_decade) && opts.pts_per_decade >= 10)
    error("fdr337:badDensity", "pts_per_decade must be a scalar >= 10.");
end
if ~isempty(opts.f_lim_mhz) && ~(isscalar(opts.f_lim_mhz) && opts.f_lim_mhz > 0)
    error("fdr337:badLimit", "f_lim_mhz must be empty or a positive scalar.");
end
end

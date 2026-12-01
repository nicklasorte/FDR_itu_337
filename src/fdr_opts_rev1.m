function opts = fdr_opts_rev1(opts)
%FDR_OPTS_REV1 Fill in defaults and check every option of fdr_sm337_vec_rev1.
%
%   opts = fdr_opts_rev1(opts)
%
%   Takes the (possibly partial) options struct passed to
%   fdr_sm337_vec_rev1, adds the default for every missing field, checks
%   every field's type and value, and returns the completed struct. It
%   errors on an unknown field name (a typo such as "stepmhz" would
%   otherwise be ignored silently) and on any value of the wrong type,
%   including char and complex values, which MATLAB would otherwise
%   convert to numbers without warning (char '5' is the number 53).
%
%   Fields and defaults (a missing or empty field takes its default):
%     delta_f_mhz      []    Separations (MHz) to evaluate. Empty means
%                            0 : step_mhz : (largest breakpoint offset + 1).
%                            Real numeric, finite. Integer types are
%                            converted to double.
%     step_mhz         1     Step (MHz) of the default separation grid.
%                            Real, finite, positive scalar.
%     tx_slope_db_dec  []    TX outer slope (dB/decade, sign ignored). Empty
%                            means "use the slope of the last two points".
%     rx_slope_db_dec  []    RX outer slope, same rules.
%     f_lim_mhz        []    Integration window |f| <= f_lim_mhz (MHz).
%                            Empty means 2 x (largest offset or separation
%                            + 1 MHz). Real, finite, positive scalar.
%     pts_per_decade   400   Density of the log-spaced integration nodes.
%                            Real, finite scalar >= 10.
%     max_matrix       2e7   Largest node-by-separation block (elements)
%                            held in memory at once. Real, finite, >= 1.
%                            Changes memory use, never results.
%     max_separations  1e6   Largest number of separations allowed in one
%                            call. Guards against a tiny step_mhz that would
%                            run for hours or exhaust memory.
%
%   Errors: fdr337:unknownOption, fdr337:badOption (wrong type or value).
%
%   See also fdr_sm337_vec_rev1.

arguments
    opts (1,1) struct = struct()
end

% ---- Defaults. Keep this list in step with README.md and the help of
% ---- fdr_sm337_vec_rev1.
def = struct( ...
    "delta_f_mhz", [], ...
    "step_mhz", 1, ...
    "tx_slope_db_dec", [], ...
    "rx_slope_db_dec", [], ...
    "f_lim_mhz", [], ...
    "pts_per_decade", 400, ...
    "max_matrix", 2e7, ...
    "max_separations", 1e6);

% ---- Reject unknown fields, so a misspelled option fails loudly.
names = fieldnames(def);
extra = setdiff(fieldnames(opts), names);
if ~isempty(extra)
    error("fdr337:unknownOption", ...
        "Unknown option ""%s"". Valid options: %s.", extra{1}, strjoin(names, ", "));
end

% ---- Fill in the defaults for missing or empty fields. An empty value
% ---- means "use the default" for every field (for delta_f_mhz that is the
% ---- default grid, so a separation list filtered to empty does not mean
% ---- "no separations").
for i = 1:numel(names)
    if ~isfield(opts, names{i}) || isempty(opts.(names{i}))
        opts.(names{i}) = def.(names{i});
    end
end

% ---- Check each field. check_real_number (below) rejects char, logical,
% ---- complex, NaN, and Inf; the extra conditions are per field.
if ~isempty(opts.delta_f_mhz)
    check_real_number(opts.delta_f_mhz, "delta_f_mhz", false);
end
check_real_number(opts.step_mhz, "step_mhz", true);
if opts.step_mhz <= 0
    error("fdr337:badOption", "step_mhz must be positive (got %g).", opts.step_mhz);
end
for name = ["tx_slope_db_dec", "rx_slope_db_dec"]
    if ~isempty(opts.(name))
        check_real_number(opts.(name), name, true);
    end
end
if ~isempty(opts.f_lim_mhz)
    check_real_number(opts.f_lim_mhz, "f_lim_mhz", true);
    if opts.f_lim_mhz <= 0
        error("fdr337:badOption", "f_lim_mhz must be positive (got %g).", opts.f_lim_mhz);
    end
end
check_real_number(opts.pts_per_decade, "pts_per_decade", true);
if opts.pts_per_decade < 10
    error("fdr337:badOption", "pts_per_decade must be >= 10 (got %g).", opts.pts_per_decade);
end
check_real_number(opts.max_matrix, "max_matrix", true);
if opts.max_matrix < 1
    error("fdr337:badOption", "max_matrix must be >= 1 (got %g).", opts.max_matrix);
end
check_real_number(opts.max_separations, "max_separations", true);
if opts.max_separations < 1
    error("fdr337:badOption", "max_separations must be >= 1 (got %g).", opts.max_separations);
end

% ---- Every numeric option as full double: int32, single, and sparse
% ---- values otherwise propagate into the outputs or fail later with
% ---- MATLAB:mixedClasses (second red team review, RT-18).
for i = 1:numel(names)
    if isnumeric(opts.(names{i}))
        opts.(names{i}) = double(full(opts.(names{i})));
    end
end
end

function check_real_number(v, name, must_be_scalar)
% Error unless v is a real, finite, non-char, non-logical numeric value
% (a scalar when must_be_scalar is true). Built-ins considered: mustBeReal,
% mustBeFinite, and mustBeNumeric raise MATLAB:validators:* identifiers;
% this keeps one fdr337:badOption identifier for every option problem.
if ~isnumeric(v) || ~isreal(v) || any(~isfinite(v(:))) || isempty(v)
    error("fdr337:badOption", ...
        "%s must be a real, finite number (not char, logical, complex, NaN, or Inf).", name);
end
if must_be_scalar && ~isscalar(v)
    error("fdr337:badOption", "%s must be a scalar.", name);
end
end

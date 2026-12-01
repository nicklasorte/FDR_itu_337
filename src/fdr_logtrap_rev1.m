function q = fdr_logtrap_rev1(x, y)
%FDR_LOGTRAP_REV1 Column-wise integral of a positive function that is linear in dB between nodes.
%
%   q = fdr_logtrap_rev1(x, y)
%
%   Integrates each column of y over the nodes in the same column of x and
%   returns a column vector with one integral per column.
%
%   Inputs:
%     x  nodes. Same size as y, each column sorted ascending (columns may
%        hold different nodes). A single column vector x is used for every
%        column of y. Repeated nodes (zero-width segments) are fine.
%     y  function values at the nodes, >= 0 (linear power in this library)
%
%   Between two nodes the function is taken as exponential in x, that is,
%   linear in dB, so each segment integrates exactly:
%
%       int_{x1}^{x2} y dx = h * (y2 - y1) / ln(y2 / y1),   h = x2 - x1
%
%   This is exact for a mask level that changes linearly in dB across the
%   segment, including a steep step such as a 50 dB drop over 0.1 MHz at a
%   channel edge, where the trapezoidal rule h*(y1 + y2)/2 counts about six
%   times the true power. Segments where y1 = y2 (within 1e-9 in ln) or
%   where either end is 0 use the trapezoidal rule, which is exact or the
%   correct limit there.
%
%   Built-ins considered: trapz takes one x vector for all columns and is
%   linear between nodes; integral needs a function handle per column.
%
%   See also fdr_sm337_vec_rev1.

arguments
    x double
    y double
end
if iscolumn(x) && ~iscolumn(y)
    x = repmat(x, 1, size(y, 2));               % one node set for all columns
end
if ~isequal(size(x), size(y))
    error("fdr337:sizeMismatch", "x and y must be the same size.");
end
if size(x, 1) < 2
    q = zeros(size(y, 2), 1);                   % fewer than 2 nodes: no area
    return
end
h = diff(x, 1, 1);                              % segment widths
y1 = y(1:end-1, :);                             % left values
y2 = y(2:end, :);                               % right values
seg = h .* (y1 + y2) / 2;                       % trapezoid (fallback)
lr = log(y2 ./ y1);                             % ln of the ratio
use = y1 > 0 & y2 > 0 & abs(lr) > 1e-9;         % exponential segments
seg(use) = h(use) .* (y2(use) - y1(use)) ./ lr(use);
q = sum(seg, 1).';
end

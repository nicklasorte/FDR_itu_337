function q = fdr_logtrap_rev1(x, y)
%FDR_LOGTRAP_REV1 Column-wise integral of a positive function, exponential between nodes.
%   q = fdr_logtrap_rev1(x, y) integrates each column of y over the nodes
%   in the same column of x and returns a column with one value per
%   column. x and y are the same size; each column of x is sorted
%   ascending and may hold its own nodes. A column vector x is applied to
%   every column of y.
%
%   Between nodes, y is taken as exponential in x (linear in dB), so each
%   segment integrates exactly to h*(y2 - y1)/ln(y2/y1). This is exact for
%   a mask level that is linear in dB across a segment, including steep
%   steps such as a 50 dB drop over 0.1 MHz at a channel edge, where the
%   trapezoidal rule overcounts the power. Segments with y1 = y2, or where
%   either end is 0, use the trapezoidal rule.
%
%   Built-ins considered: trapz takes one x vector for all columns and is
%   linear between nodes; integral needs a function handle per column.

arguments
    x double
    y double
end
if iscolumn(x) && ~iscolumn(y)
    x = repmat(x, 1, size(y, 2));
end
if ~isequal(size(x), size(y))
    error("fdr337:sizeMismatch", "x and y must be the same size.");
end
if size(x, 1) < 2
    q = zeros(size(y, 2), 1);
    return
end
h = diff(x, 1, 1);
y1 = y(1:end-1, :);
y2 = y(2:end, :);
seg = h .* (y1 + y2) / 2;                       % trapezoid fallback
lr = log(y2 ./ y1);
use = y1 > 0 & y2 > 0 & abs(lr) > 1e-9;
seg(use) = h(use) .* (y2(use) - y1(use)) ./ lr(use);
q = sum(seg, 1).';
end

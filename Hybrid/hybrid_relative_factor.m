function T = hybrid_relative_factor(G,free)
% Changes of a covariance factor G relative to the covariance matrix (columns: those of the lower triangular F, by columns; rows: those of the elements of G).
% A change of G is R*F, and of size 1 it is as large as the covariance matrix itself: F has the size 1 when X = F+F' has a root of the sum of squares of 1. R is the factor
% of G*G' with a tenth of the variances added to the diagonal: relative to a matrix that is nearly singular every change would be large, also those that matter for nothing else.
%   free   the elements of G that may change (default: all). The columns are then changes of the same size that leave the others as they are, the rows those of these elements
n = size(G,1); S = G*G'; R = chol(S+diag(.1*diag(S)+1e-10*max(diag(S))),'lower'); low = tril(true(n)); [i,j] = find(low); T = zeros(numel(i));
for k = 1:numel(i), F = zeros(n); F(i(k),j(k)) = sqrt(.5)+(.5-sqrt(.5))*(i(k) == j(k)); change = R*F; T(:,k) = change(low); end
if nargin > 1 && ~all(free), T = T(free,:)*null(T(~free,:)); end
end

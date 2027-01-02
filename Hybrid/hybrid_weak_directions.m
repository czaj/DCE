function [H,weak,errors] = hybrid_weak_directions(b,H,free,random,errors,weights,flat)
% Directions in the covariance matrix of correlated coefficients that the data do not determine.
%
%   [H,weak,errors] = hybrid_weak_directions(b,H,free,random,errors,weights,flat)
%
%   b        parameters: the K means, the lower triangular covariance factor G by columns, others
%   H        Hessian of minus the log-likelihood (all parameters). Comes back with the curvature in these directions raised
%   free     the parameters that H holds
%   random   K x 1: coefficients that vary (the others have no elements in G)
%   errors   simulation error of H from every set of draws (cell array), with its weights; may be left out. Comes back without
%            the part that belongs to the raised curvatures
%   weak     Directions   in the columns, for all parameters (the other parameters take their best values). Their part of the inverse of H is Directions*Directions'
%            Curvature    before it was raised
%
% With many correlated coefficients the estimated matrix is often nearly singular: a coefficient has next to no random part besides what
% the others explain, and the data do not tell how much this is, nor how it is correlated with the rest of another coefficient. The curvature of the
% likelihood is close to zero in such a direction, sometimes negative, and may be smaller than its simulation error: then the Hessian is not
% positive definite, or its inverse is arbitrary, also for the parameters that the data determine well.
%
% A change of G is measured relative to the covariance matrix: of size 1 it is as large as the matrix itself (hybrid_relative_factor.m).
% A curvature is raised when it is below twice what the simulation error alone shows as the largest curvature in the directions in which it is less than 1 (and there the
% standard error of a change is larger than the matrix itself). It is raised to this limit, which is between 0.01 and 1. What depends on these
% directions gets no standard error (importance_results.m, importance_weak.m).
%
% Nothing is raised when a curvature is further below zero than one and a half times this simulation error explains, and than -0.1: this is not a maximum, and nothing gets a
% standard error, unless flat is true: the likelihood was seen to change by less than 0.5 along the lowest curvature (alongLowest in hybrid_importance.m). (With -0.1 a change as large as the matrix itself adds 0.05 to the log-likelihood. The estimates are not closer to the maximum than that: atSolution in hybrid_importance.m.)
P = numel(b); K = numel(random); weak = struct('Directions',zeros(P,0),'Curvature',zeros(0,1)); if nargin < 5, errors = {}; weights = []; end, if nargin < 7, flat = false; end
[row,column] = find(tril(true(K))); element = K+find(random(row) & random(column)); free = free(:) ~= 0; if nnz(random) < 2, return, end
G = zeros(K); G(sub2ind([K K],row,column)) = b(K+(1:numel(row))); T = hybrid_relative_factor(G(random,random),free(element)); element = element(free(element)); m = numel(element);
other = free; other(element) = false; A = T'*H(element,element)*T; L = zeros(0,m);
if any(other)
    [C,flag] = chol(H(other,other)); if flag, return, end
    B = H(other,element)*T; L = C\(C'\B); A = A-B'*L; % with the best values of the other parameters
end
[Q,curvature] = eig((A+A')/2,'vector'); low = curvature < 1; if ~any(low), return, end
Q = Q(:,low); curvature = curvature(low); D = zeros(P,nnz(low)); D(element,:) = T*Q; D(other,:) = -L*Q;
noise = 0;
if ~isempty(errors) % how large the simulation error alone makes the largest curvature of so many directions: the errors of the sets with changing signs
    n = numel(curvature); signs = hadamard(2^nextpow2(max(numel(errors),8))); each = zeros(n*n,numel(errors)); for k = 1:numel(errors), each(:,k) = reshape(weights(k)*(D'*errors{k}*D),[],1); end
    for k = 2:size(signs,1), x = reshape(each*signs(k,1:numel(errors))',n,n); noise = noise+max(abs(eig((x+x')/2)))/(size(signs,1)-1); end
end
limit = min(1,max(.01,2*noise)); low = curvature < .999*limit; if (curvature(1) < -max(1.5*noise,.1) && ~flat) || ~any(low), return, end
Q = Q(:,low); curvature = curvature(low); D = D(:,low)/sqrt(limit); up = T'\Q; change = up*((limit-curvature).*up'); H(element,element) = H(element,element)+(change+change')/2; weak.Directions = D; weak.Curvature = curvature;
for k = 1:numel(errors), errors{k}(element,element) = errors{k}(element,element)-limit*up*(D'*errors{k}*D)*up'; end
end

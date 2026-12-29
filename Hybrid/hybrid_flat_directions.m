function [flat,basis] = hybrid_flat_directions(b,H,free,K,information,noise)
% Directions in which the factor of the covariance matrix of the coefficients can be turned with no change in the likelihood.
%
%   [flat,basis] = hybrid_flat_directions(b,H,free,K,information,noise)
%
%   b            parameters: the K means, the lower triangular covariance factor by columns, others
%   H            Hessian of minus the log-likelihood (all parameters)
%   free         the parameters that H holds
%   K            number of correlated coefficients (0: nothing to look for)
%   information  sum over the respondents of the squares and products of their scores
%   noise        the part of it that comes from the simulation
%
%   flat   the directions, in the columns; empty when there are none
%   basis  directions, in the columns, that span what is left: the covariance matrix of the estimates is
%          basis*inv(basis'*H*basis)*basis'. Without a flat direction: the free parameters
%
% The likelihood depends on the factor only through the covariance matrix. Where the random part that is left for a
% coefficient after the ones before it is small, its column of the factor and a later column can be turned into each
% other with next to no change in that matrix: the data do not tell how the small random part is correlated with that of
% the later coefficient. The exact likelihood has no curvature in this direction. The simulated one is rough there, and at
% a maximum, which is a peak of this roughness, it can even seem well determined. The scores tell: without the part that
% comes from the simulation they have no information on the angle of the turn. What stays the same when the columns are
% turned, the standard deviations of the coefficients and the other parameters, has standard errors all the same.
%
% A turn counts as flat when the information on its angle, without the part that comes from the simulation, is below 1 (a
% standard error of more than one radian) or below this part, while the size of what is turned has a standard error of
% less than a half of itself.
P = numel(b); free = logical(free(:)); at = find(free); flat = zeros(P,0); basis = eye(P); basis = basis(:,free);
if K < 2 || ~any(free) || any(diag(H(free,free)) <= 0), return, end
[row,column] = find(tril(true(K))); place = sub2ind([K K],row,column); element = K+(1:numel(row))';
number = zeros(K); number(place) = element; G = zeros(K); G(place) = b(element);
turns = zeros(P,0);
for j = 1:K-1
    for k = j+1:K % columns j and k, from row k down: above it the turned factor would not be triangular
        turn = zeros(P,1); turn(number(k:K,j)) = -G(k:K,k); turn(number(k:K,k)) = G(k:K,j);
        if any(turn(~free)) || ~any(turn), continue, end
        turns(:,end+1) = turn; %#ok<AGROW>
    end
end
if isempty(turns), return, end
unit = ones(P,1); size_ = vecnorm(G,2,2); unit(element(size_(row) > 0)) = size_(row(size_(row) > 0)); % the rows of the factor have the length 1
turns = unit.*orth(turns./unit); % turns by one radian (root of the sum of squares over the rows)
[mix,angle] = eig(symmetric(turns'*(information-noise)*turns),'vector');
for m = 1:numel(angle)
    turn = turns*mix(:,m);
    if angle(m) > max(1,turn'*noise*turn), continue, end
    size_ = zeros(P,1); size_(element) = b(element).*(abs(turn(element)) > .05*max(abs(turn)));
    if size_'*information*size_ > 4, flat(:,end+1) = turn; end %#ok<AGROW>
end
if isempty(flat), return, end
% the angles are held: one parameter for every direction is left out, and the others move at right angles to the turns
unit = unit(free); F = orth(flat(free,:)./unit); out = false(size(at)); left = F;
for j = 1:size(F,2)
    [~,k] = max(sum(left.^2,2)); out(k) = true; r = left(k,:)/norm(left(k,:)); left = left-(left*r')*r;
end
clear_ = eye(numel(at))-F*F';
basis = zeros(P,nnz(~out)); basis(at,:) = unit.*clear_(:,~out)./unit(~out)';
end

function A = symmetric(A)
A = (A+A')/2;
end

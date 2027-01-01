function [H,weak,errors] = hybrid_flat_directions(b,H,free,random,errors,information,noise)
% Directions in which the factor of the covariance matrix of correlated coefficients can be turned with no change in the likelihood.
%
%   [H,weak,errors] = hybrid_flat_directions(b,H,free,random,errors,information,noise)
%
%   b            parameters: the K means, the lower triangular covariance factor by columns, others
%   H            Hessian of minus the log-likelihood (all parameters) from differences of the scores. Comes back with these directions apart from all others
%   free         the parameters that H holds
%   random       K x 1: coefficients that vary
%   errors       simulation error of H from every set of draws (cell array). Comes back without the part that belongs to these directions
%   information  sum over the respondents of the squares and products of their scores
%   noise        the part of it that comes from the simulation
%   weak         Directions, Curvature: as in hybrid_weak_directions.m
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
% less than a half of itself. What the Hessian has there is noise: the other directions are taken at right angles to the turn, and its own
% curvature is set to that of a standard error as large as the covariance matrix.
P = numel(b); K = numel(random); free = logical(free(:)); weak = struct('Directions',zeros(P,0),'Curvature',zeros(0,1)); flat = zeros(P,0);
[row,column] = find(tril(true(K))); place = sub2ind([K K],row,column); element = K+(1:numel(row))'; mine = random(row) & random(column); in = element(mine & free(element));
if nnz(random) < 2 || any(diag(H(free,free)) <= 0), return, end
number = zeros(K); number(place) = element; G = zeros(K); G(place) = b(element); turns = zeros(P,0);
for j = 1:K-1
    for k = j+1:K % columns j and k, from row k down: above it the turned factor would not be triangular
        turn = zeros(P,1); turn(number(k:K,j)) = -G(k:K,k); turn(number(k:K,k)) = G(k:K,j);
        if ~any(turn(~free)) && any(turn), turns(:,end+1) = turn; end %#ok<AGROW>
    end
end
if isempty(turns), return, end
unit = ones(P,1); size_ = vecnorm(G,2,2); unit(element(size_(row) > 0)) = size_(row(size_(row) > 0)); % the rows of the factor have the length 1
turns = unit.*orth(turns./unit); % turns by one radian (root of the sum of squares over the rows)
A = turns'*(information-noise)*turns; [mix,angle] = eig((A+A')/2,'vector');
for m = 1:numel(angle)
    turn = turns*mix(:,m);
    if angle(m) > max(1,turn'*noise*turn), continue, end
    size_ = zeros(P,1); size_(element) = b(element).*(abs(turn(element)) > .05*max(abs(turn)));
    if size_'*information*size_ > 4, flat(:,end+1) = turn; end %#ok<AGROW>
end
if isempty(flat), return, end
T = hybrid_relative_factor(G(random,random),free(element(mine))); Q = orth(T\flat(in,:)); f = size(Q,2); Q = [Q,null(Q')]; M = eye(P); M(in,in) = T*Q; apart = in(1:f); inverse = M; inverse(in,in) = Q'/T; % in these coordinates the turns are the first parameters
change = @(H,own) inverse'*separate(M'*H*M,apart,own)*inverse; H = change(H,1); H = (H+H')/2; for k = 1:numel(errors), errors{k} = change(errors{k},0); end
weak.Directions = M(:,apart); weak.Curvature = zeros(f,1);
end

function H = separate(H,apart,own)
H(apart,:) = 0; H(:,apart) = 0; H(apart,apart) = own*eye(numel(apart));
end

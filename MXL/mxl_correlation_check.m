function check = mxl_correlation_check(INPUT,EstimOpt,b,among)
%MXL_CORRELATION_CHECK  Can the data determine the correlations of the random coefficients of a mixed logit? Before the model with FullCov = 1 is estimated.
%
%   check = mxl_correlation_check(Results.MXL_d)          after the estimation with independent coefficients (FullCov = 0)
%   check = mxl_correlation_check(INPUT,EstimOpt,b)       when a survey is planned: INPUT.Xa, without choices (Y), and EstimOpt (NAlt, NCT, NP, Dist, WTP_space) as for DataCleanDCE and MXL,
%                                                         b: assumed means and standard deviations of the coefficients
%   ... = mxl_correlation_check(INPUT,EstimOpt,b,among)   only the correlations among these coefficients (EstimOpt.Correlated)
%
% MXL and HMXL call it before every estimation with correlated coefficients (EstimOpt.CorrelationCheck, DRAWS.md). b has the order of Results.MXL_d.bhat: means, standard deviations, and where
% there are any, the effects of the covariates of the means (INPUT.Xm) and of the scale (INPUT.Xs).
%
% A model with K correlated coefficients has K*(K+1)/2 elements in their covariance matrix. In theory the choices identify them, but a respondent with a few choice tasks says something
% about a few directions only, and the data often say next to nothing about many of the elements. The estimated matrix is then nearly singular, and the standard errors of the means that depend on
% it are missing or wrong.
%
% The check makes a fast approximate estimate S of the matrix from the choices (mxl_fast_estimate.m). Every respondent is then taken for an estimate of his or her coefficients with the information M of
% the choice tasks: W = inv(S+inv(M)) is the information on the means, and trace(W*A*W*B)/2 that on two changes A and B of S. For a change as large as the matrix itself (hybrid_relative_factor.m) the
% information is 1 when the standard error of the change has this size too. A direction counts as undetermined when it is below 1. Without choices, these are simulated from the assumed means and standard
% deviations with random correlations, a few times.
%
%   check   Coefficients   the random coefficients whose correlations were looked at
%           Elements       number of elements of their covariance matrix
%           Undetermined   directions that the data do not determine (without choices the median over the simulated data sets)
%           Range          lowest and highest number over the simulated data sets; [] with choices
%           Supported      are the data enough for all of them
%           Correlated     with choices: the coefficients whose correlations the data can determine, for EstimOpt.Correlated
%           UndeterminedLeft   the same number as Undetermined, for these
%           SE             expected standard error of every correlation when there are no others (K x K); a correlation lies between -1 and 1
%           SD, Correlations   the standard deviations and correlations that were used; with choices a rough estimate, not for reporting
SETS = 5; % simulated data sets
if nargin == 1, R = INPUT; INPUT = R.INPUT; EstimOpt = R.EstimOpt; b = R.bhat; end, if nargin < 4, among = []; end
[D,sd,W] = prepare(INPUT,EstimOpt,b(:)); K = numel(sd); N = size(D.X,3); choices = any(D.Y(:) > 0);
most = 15; if D.WTP_space > 0, most = 4; end, limit = @(q) min(most,.6*q*(q+1)/2); % with q coefficients at most so many undetermined directions, from simulations (DRAWS.md). In WTP space the means depend more on the covariance matrix
if any(~ismember(D.Dist,[-1 0 1])), error('MXL:CorrelationCheck','The check of the correlations needs constant, normal or lognormal coefficients (EstimOpt.Dist -1, 0 or 1).'), end
if ~choices, D.random = D.random(sd(D.random) > 0); end, random = D.random; n = numel(random); set = (1:n)'; if ~isempty(among), set = find(ismember(random,among)); end % places among the random coefficients
check = struct('Coefficients',random(set)','Elements',numel(set)*(numel(set)+1)/2,'Undetermined',0,'Range',[],'Supported',true,'Correlated',random(set)','UndeterminedLeft',0,'SE',nan(K),'SD',sd','Correlations',nan(K)); if numel(set) < 2, return, end

large = max(100,min([2000,max(800,round(128000/n^2)),round(3e5/size(D.X,1))])); if N > large % some of the respondents of a large sample
    who = round(linspace(1,N,large)); W = W(who)*(sum(W)/sum(W(who))); for f = {'Y','there','scale','means'}, D.(f{1}) = D.(f{1})(:,who); end, D.X = D.X(:,:,who); N = large;
end
if choices
    [S,M] = mxl_fast_estimate(D,sd(random),W,pattern(set)); s = sqrt(diag(S)); check.SD(random) = s; R = S./(s*s'); R(~pattern(set)) = 0; check.Correlations(random,random) = R; count = undetermined(set);
else
    stream = RandStream('mt19937ar','Seed',20270101); numbers = zeros(1,SETS); s = sd(random);
    for h = 1:SETS
        C = eye(n); C(set,set) = randomCorrelation(numel(set),stream); D.Y = simulated(D,diag(s)*chol(C+1e-10*eye(n),'lower'),stream); [S,M] = mxl_fast_estimate(D,sd(random),W,pattern(set)); s = sqrt(diag(S)); numbers(h) = undetermined(set); s = sd(random);
    end
    count = median(numbers); check.Range = [min(numbers) max(numbers)]; b = D.means; b(random,:) = b(random,:)+s.*randn(stream,n,N); M = information(D,b);
end
check.Undetermined = count; check.Supported = count <= limit(numel(set)); if choices, check.UndeterminedLeft = count; else, check.UndeterminedLeft = NaN; end
F = weighted(eye(n)); v = reshape(W,1,1,N); for i = 1:n, for j = 1:n, if i ~= j, check.SE(random(i),random(j)) = 1/sqrt(sum(v.*(F(i,i,:).*F(j,j,:)+F(i,j,:).^2))); end, end, end
if ~choices, if ~check.Supported, check.Correlated = []; end, return, end

while count > limit(numel(set)) && numel(set) > 2 % leave out the coefficient without which the fewest directions are undetermined
    [~,without] = undetermined(set); [~,k] = min(without); set(k) = []; count = undetermined(set);
    if count <= limit(numel(set)), [S,M] = mxl_fast_estimate(D,S.*pattern(set),W,pattern(set),60); s = sqrt(diag(S)); count = undetermined(set); end % the same after an estimate without the other correlations
end
if count > limit(numel(set)), set = zeros(0,1); count = 0; end
check.Correlated = random(set)'; check.UndeterminedLeft = count;

    function linked = pattern(set), linked = logical(eye(n)); linked(set,set) = true; end
    function F = weighted(C) % (C+M^-1)^-1 for every respondent, in units of the standard deviations
        F = M.*(s*s'); F = pagemrdivide(F,eye(n)+pagemtimes(C,F)); F = (F+pagetranspose(F))/2;
    end
    function [number,without] = undetermined(set)
        % directions in the covariance matrix of these coefficients when the others are independent, and what would be left without each of them: the lack of information, as a part of all directions
        q = numel(set); C = eye(n); C(set,set) = S(set,set)./(s(set)*s(set)'); F = weighted(C); F = reshape(F(set,set,:),q*q,N); C = C(set,set);
        Q = (F.*W(:)')*F'; Q = reshape(permute(reshape(Q,q,q,q,q),[1 3 2 4]),q*q,q*q); number = nnz(curvature(C,Q) < 1); % Q: sum of kron(W,W)
        if nargout > 1, without = zeros(q,1); for k = 1:q, in = true(q,1); in(k) = false; H = curvature(C(in,in),Q(in & in',in & in')); without(k) = mean(1-min(max(H,0),1)); end, end
    end
end

function H = curvature(C,Q)
% the information on the elements of a covariance matrix C, in the units of hybrid_relative_factor.m
q = size(C,1); G = chol(C+1e-10*eye(q),'lower'); T = hybrid_relative_factor(G); low = tril(true(q)); A = zeros(q*q,nnz(low)); for e = 1:nnz(low), g = zeros(q); g(low) = T(:,e); g = g*G'; A(:,e) = reshape(g+g',[],1); end
H = A'*Q*A/2; H = eig((H+H')/2);
end

function Y = simulated(D,G,stream)
% choices of every respondent, with coefficients that have the covariance factor G
[Q,K,N] = size(D.X); b = D.means; b(D.random,:) = b(D.random,:)+G*randn(stream,numel(D.random),N); b(D.Dist == 1,:) = exp(min(b(D.Dist == 1,:),50)); Y = zeros(Q,N);
for k = 1:N
    x = D.X(:,:,k); v = zeros(Q,1); if D.WTP_space == 0, v = x*b(:,k); end, for c = K-D.WTP_space+1:K, of = find(D.WTP_matrix == c); v = v+b(c,k)*(x(:,c)+x(:,of)*b(of,k)); end
    v = D.scale(:,k).*v-log(-log(rand(stream,Q,1))); v(~D.there(:,k)) = -inf; v = reshape(v,D.NAlt,[]); Y(:,k) = reshape(v == max(v,[],1) & isfinite(v),Q,1);
end
end

function M = information(D,b)
% the information of the choice tasks of every respondent on the random coefficients, that of a multinomial logit at the coefficients b
[Q,K,N] = size(D.X); n = numel(D.random); M = zeros(n,n,N); logs = D.Dist(:) == 1; b(logs,:) = exp(min(b(logs,:),50));
for k = 1:N
    x = D.X(:,:,k); Z = x; v = x*b(:,k); if D.WTP_space > 0, v = zeros(Q,1); end
    for c = K-D.WTP_space+1:K, of = find(D.WTP_matrix == c); u = x(:,c)+x(:,of)*b(of,k); v = v+b(c,k)*u; Z(:,of) = x(:,of)*b(c,k); Z(:,c) = u; end % a monetary coefficient multiplies the others
    Z(:,logs) = Z(:,logs).*b(logs,k)'; Z = D.scale(:,k).*Z(:,D.random); v = D.scale(:,k).*v; v(~D.there(:,k)) = -inf; v = reshape(v,D.NAlt,[]); p = exp(v-max(v,[],1)); p = p./sum(p,1); p(isnan(p)) = 0;
    m = reshape(sum(reshape(Z.*p(:),D.NAlt,[],n),1),[],n); M(:,:,k) = Z'*(Z.*p(:))-m'*m;
end
end

function [D,sd,W] = prepare(INPUT,E,b)
% the data in the form of mxl_fast_estimate.m, from the forms in which the user gives them and MXL and HMXL keep them, and the options that DataCleanDCE and MXL fill in
Q = E.NAlt*E.NCT; N = E.NP; D = struct('NAlt',E.NAlt,'WTP_space',0,'WTP_matrix',[]);
if isfield(INPUT,'Xa'), D.X = permute(reshape(INPUT.Xa,Q,N,[]),[1 3 2]); else, D.X = INPUT.XXa; end, K = size(D.X,2);
D.Y = zeros(Q,N); if isfield(INPUT,'Y') && ~isempty(INPUT.Y), D.Y = reshape(double(INPUT.Y),Q,N); elseif isfield(INPUT,'YY'), D.Y = double(INPUT.YY); end
D.there = ~isnan(D.Y) & reshape(~any(isnan(D.X),2),Q,N); D.Y(~D.there) = 0; D.X = D.X.*reshape(D.there,Q,1,N); D.X(isnan(D.X)) = 0;
D.Dist = zeros(1,K); if isfield(E,'Dist') && ~isempty(E.Dist), D.Dist = zeros(1,K)+reshape(E.Dist,1,[]); end
if isfield(E,'WTP_space') && E.WTP_space > 0
    D.WTP_space = E.WTP_space; others = K-E.WTP_space; D.WTP_matrix = others+repelem(1:E.WTP_space,others/E.WTP_space); if isfield(E,'WTP_matrix') && ~isempty(E.WTP_matrix), D.WTP_matrix = E.WTP_matrix; end
end
W = ones(N,1); if isfield(INPUT,'W') && numel(INPUT.W) == N, W = INPUT.W(:); end
m = zeros(0,N); if isfield(INPUT,'XXm'), m = INPUT.XXm; elseif isfield(INPUT,'Xm'), m = INPUT.Xm; end % covariates of the means, covariates x respondents; the average where they vary between choice tasks
if size(m,1) == Q*N, m = m'; elseif ndims(m) == 3, m = permute(m,[2 1 3]); end, H = size(m,1); if isempty(m), H = 0; elseif numel(m) > H*N, m = reshape(mean(reshape(m,H,Q,N),2,'omitnan'),H,N); end
D.means = repmat(b(1:K),1,N); if H > 0, D.means = D.means+reshape(b(2*K+(1:K*H)),K,H)*m; end
D.scale = ones(Q,N); if isfield(INPUT,'Xs') && ~isempty(INPUT.Xs), D.scale = reshape(exp(INPUT.Xs*b(K*(2+H)+(1:size(INPUT.Xs,2)))),Q,N); D.scale(~D.there) = 0; end
sd = abs(b(K+(1:K))); sd(D.Dist == -1) = 0; D.random = find(D.Dist(:) ~= -1);
end

function C = randomCorrelation(n,stream)
% A correlation matrix, all of them equally likely (Lewandowski, Kurowicka and Joe 2009): from partial correlations
C = eye(n); P = zeros(n); a = 1+(n-1)/2;
for k = 1:n-1
    a = a-.5;
    for i = k+1:n
        P(k,i) = 2*betaDraw(stream,a)-1; p = P(k,i);
        for l = k-1:-1:1, p = p*sqrt((1-P(l,i)^2)*(1-P(l,k)^2))+P(l,i)*P(l,k); end
        C(k,i) = p; C(i,k) = p;
    end
end
end

function u = betaDraw(stream,a)
% symmetric beta distribution with the parameter a (a multiple of 1/2), from normal draws: x/(x+y) with two chi-square variates with 2*a degrees of freedom
d = round(2*a); x = sum(randn(stream,1,d).^2); y = sum(randn(stream,1,d).^2); u = x/(x+y);
end

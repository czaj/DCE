function fit = hybrid_importance(args,W,s)
% HMXL estimated again with importance-sampled draws (EstimOpt.ImportanceSampling = 1).
%
%   fit = hybrid_importance(args,W,s)
%
%   args  the inputs of hybrid_likelihood('HMXL',...): data, the draws of the first
%         estimation, EstimOpt (FullCov 0 or 1) and its estimates
%   W     weights of the respondents
%   s     settings: NRep (draws per respondent), Seed, MaxDraws (largest mean number of
%         draws per respondent), Display
%
% The ordinary draws come from the distribution of the coefficients in the population and
% are the same whatever a respondent has chosen. For a respondent whose answers leave
% little doubt about some coefficient only a few of them count. Here every respondent has
% draws of his or her own, from a mixture of the model distribution (one eighth of the
% draws) and a t distribution with 5 degrees of freedom around the posterior of his or her
% coefficients and latent variables, reweighted to the model (hybrid_is_block.m says how the
% draws follow the parameters). The estimation repeats
%   1. adapting the t distributions at the current estimates,
%   2. maximizing the likelihood with new draws, fixed during the maximization,
% until the estimates move no more than new draws alone make them move. Then the
% respondents whose scores are the noisiest get more draws and the two steps are repeated.
% The observed Hessian is calculated at the last solution with the same draws.
%
% The latent variables are normalised with the moments of the draws of the first
% estimation, so that the parameters mean the same in both.
%
% fit: bhat, LL, LLdetailed, g, jacobian (weighted scores), ESS, NDraws and
%   hess            observed Hessian (all parameters; zeros for held ones and for the random
%                   part of a coefficient in Vanishing, which is reported without a
%                   standard error)
%   Rounds          Step, the largest change of a parameter in every round, and Noise, the
%                   largest standard deviation of a parameter over sets of draws, both in
%                   standard errors
%   Settled         the last step was within the noise and inside the region for which the
%                   draws were made, and the likelihood with other draws is not much lower
%   LLnew           log-likelihood at the estimates with other draws
%   SimulationSE    standard deviation of the estimates over sets of draws
%   SimulationBias  jackknife estimate of the bias from the number of draws
%   HessHalves      the Hessian from each half of the draws
% Errors have the identifier HMXL:ISFit.
started = tic;
previous = rng; putBack = onCleanup(@() rng(previous)); %#ok<NASGU>
d = hybrid_prepare('HMXL',args); d.E = zeros(size(d.E,1),1); % the draws of the first estimation are not used, only their moments
b = args{end}(:); o = d.opt; P = numel(b); N = o.NP; W = W(:).*ones(N,1);
active = true(P,1);
if isfield(o,'BActive') && ~isempty(o.BActive), active = o.BActive(:) ~= 0; end
NETS = 4;                          % randomized nets per respondent: their spread is the simulation error
points = s.NRep/NETS;              % points of a net
S = struct('d',d,'W',W,'points',points,'seed',s.Seed,'random',o.Dist(:) ~= -1,'backend','','block',[],'workers',[]);
S = chooseBackend(S,b);

% proposals at the starting values: from the model distribution towards the posterior
J = o.NVarA+o.NLatent;
state = struct('mean',zeros(J,N),'cov',repmat(eye(J),1,1,N),'part',ones(o.NVarA,N),'kept',false(o.NLatent,N),'ess',[]);
owner = repmat((1:N)',NETS,1);
[state,LL] = adapt(S,b,state,owner,8,0,false(o.NVarA,1));
if ~isfinite(LL), error('HMXL:ISFit','The likelihood with importance-sampled draws is not finite at the estimates of the first stage.'); end

% A random part of width zero is a stationary point whatever the data say, because the likelihood does not depend on
% its sign. Where the first estimation has left one there, it is made as large as the data could tell from zero.
[row,column] = factorIndex(o); diagonal = o.NVarA+find(row == column); diagonal = diagonal(active(diagonal));
[~,g] = evaluate(S,b,draws(S,b,state,owner,0),true);
least = N^(1/4)./sqrt(sum(W.*g(:,row(diagonal-o.NVarA)).^2,1)');
small = abs(b(diagonal)) < least & isfinite(least);
if any(small)
    b(diagonal(small)) = least(small).*(1-2*(b(diagonal(small)) < 0));
    state = adapt(S,b,state,owner,2,-1,false(o.NVarA,1));
end

options = optimoptions('fminunc','Algorithm','quasi-newton','SpecifyObjectiveGradient',true,'Display','off',...
    'MaxIterations',200,'MaxFunctionEvaluations',2000,'OptimalityTolerance',1e-2,'StepTolerance',1e-7);
fit.Rounds = struct('LL',{},'StartLL',{},'Step',{},'Noise',{},'AtLimit',{},'Vanishing',{},'Iterations',{},'ExitFlag',{},'MedianESS',{});
for round = 1:10
    q = draws(S,b,state,owner,round);
    [b,info] = maximize(S,b,q,active,options);
    info.MedianESS = median(state.ess);
    fit.Rounds(round) = info;
    report(s,'round %d: LL %.3f -> %.3f with the same draws, largest step %.2f SE, noise %.2f SE, %d iterations',round,info.StartLL,info.LL,info.Step,info.Noise,info.Iterations);
    state = adapt(S,b,state,owner,2,round,info.Vanishing);
    if settled(info), break, end
end

% more draws where the scores are noisy
nets = NETS*ones(N,1); limit = max(1,s.MaxDraws/s.NRep)*NETS*N;
nets = moreNets(S,b,state,nets,active,limit,40);
for round = 1:6
    owner = repelem((1:N)',nets);
    report(s,'draws per respondent: %d to %d, mean %.0f',min(nets)*points,max(nets)*points,mean(nets)*points);
    if round > 1, state = adapt(S,b,state,owner,2,30+round,info.Vanishing); end
    q = draws(S,b,state,owner,20+round);
    [b,info] = maximize(S,b,q,active,options);
    info.MedianESS = median(state.ess);
    fit.Rounds(end+1) = info; fit.Settled = settled(info);
    report(s,'with more draws: LL %.3f -> %.3f with the same draws, largest step %.2f SE, noise %.2f SE, %d iterations',info.StartLL,info.LL,info.Step,info.Noise,info.Iterations);
    if round == 6, break, end
    more = moreNets(S,b,state,nets,active,limit,40+round); % the noise is measured with an error: look again
    if fit.Settled && sum(more) < 1.25*sum(nets), break, end
    nets = more;
end
options.OptimalityTolerance = 1e-4; % the last draws: to the maximum
[b,info] = maximize(S,b,q,active,options);
if any(q.w(info.Vanishing,:,:) < 1,'all') % a random part that has become very small only now
    state = adapt(S,b,state,owner,2,45,info.Vanishing);
    q = draws(S,b,state,owner,45);
    [b,info] = maximize(S,b,q,active,options);
end

[f,g,noise] = evaluate(S,b,q,true);
fit.bhat = b; fit.LLdetailed = W.*f; fit.LL = -sum(fit.LLdetailed);
fit.jacobian = W.*g; fit.g = sum(fit.jacobian,1)';
fit.ESS = effective(S,b,q);
fit.NDraws = nets(:)*points;
fit.exitf = info.ExitFlag;

% A random part that has vanished is at the edge of its range (its sign means nothing) and has no standard error: it
% stays as it is, and the Hessian is that of the other parameters.
fit.Vanishing = info.Vanishing; curved = active; curved(diagonal(info.Vanishing(row(diagonal-o.NVarA)))) = false;

% observed Hessian: central differences of the scores over a third of the conditional standard error
step = zeros(P,1); information = unitsOf(S,sum(W.*g.^2,1)');
step(information > 0) = .3./sqrt(information(information > 0));
H = zeros(P,P,3);
for j = find(curved & step > 0)'
    e = zeros(P,1); e(j) = step(j);
    [~,g1,n1] = evaluate(S,b+e,q,true); [~,g2,n2] = evaluate(S,b-e,q,true);
    H(:,j,1) = sum(W.*(g1-g2),1)'/(2*step(j));
    for h = 1:2, H(:,j,1+h) = (n1.halves(:,h)-n2.halves(:,h))/(2*step(j)); end
end
H(~curved,:,:) = 0;
H = (H+pagetranspose(H))/2;
fit.hess = H(:,:,1); fit.HessHalves = H(:,:,2:3);

% simulation error of the estimates
fit.SimulationSE = nan(P,1); fit.SimulationBias = nan(P,1);
ok = curved & diag(fit.hess) > 0;
if rcond(fit.hess(ok,ok)) > eps
    inverse = inv(fit.hess(ok,ok));
    fit.SimulationSE(ok) = sqrt(max(0,sum((inverse*noise.covariance(ok,ok)).*inverse,2)));
    fit.SimulationBias(ok) = -inverse*mean(noise.halves(ok,:),2);
end
% the likelihood at the estimates with other draws: the maximum is higher by about the trace of
% inverse(H)*noise, because the estimates fit the draws a little; much more means that they fit nothing else
state = adapt(S,b,state,owner,1,50,info.Vanishing);
f = evaluate(S,b,draws(S,b,state,owner,60),false);
fit.LLnew = -sum(W.*f); expected = 0;
if all(isfinite(fit.SimulationSE(ok))), expected = trace(inverse*noise.covariance(ok,ok)); end
fit.Settled = fit.Settled && fit.LL-fit.LLnew < 2+3*expected;
fit.NRep = s.NRep; fit.Seed = s.Seed; fit.Backend = S.backend; fit.State = state; % State: mean and covariance matrix of the variates of every respondent, the form of the draws
fit.EstimationSeconds = toc(started);
end

function yes = settled(info)
% The difference between the maxima with two independent sets of draws has the standard deviation
% sqrt(2)*Noise.
yes = info.Step < max(.3,2*info.Noise) && ~info.AtLimit;
end

function nets = moreNets(S,b,state,nets,active,limit,label)
% Number of nets of every respondent: more where the scores are noisy, never fewer than now, at most limit together.
% The noise comes from several sets of draws. The parameters count in proportion to their noise, and the
% target is a simulation error of about a fifth of a standard error in the noisiest ones.
N = numel(nets); variance = zeros(N,numel(b)); SETS = 5; least = 4; owner = repelem((1:N)',nets);
units_ = sparse(owner,1:numel(owner),1,N,numel(owner));
for k = 1:SETS
    [~,g,noise] = evaluate(S,b,draws(S,b,state,owner,10000+100*label+k),true);
    [free,unit,C,se] = scoreInformation(S,g,active);
    part = ((noise.deviation(:,free).*unit')/C/C').*(unit./se)'; % what every net adds to the noise of the estimates, in standard errors
    variance(:,free) = variance(:,free)+full(units_*part.^2)/SETS;
end
total = sum(variance,1)';
if ~(sum(total) > 0), return, end
one = variance*total/sum(total).*nets; % of one net
wanted = sqrt(one)*sum(sqrt(one))/.2^2;
size_ = @(factor) max(nets,least*2.^min(8,max(0,ceil(log2(max(factor*wanted,least)/least)-.5)))); % powers of two times the least number
if sum(size_(1)) > limit % the common factor that uses the draws allowed
    low = 0; high = 1;
    for k = 1:40
        middle = (low+high)/2;
        if sum(size_(middle)) > limit, high = middle; else, low = middle; end
    end
    nets = size_(low);
else
    nets = size_(1);
end
end

function report(s,varargin)
if s.Display ~= 0, fprintf(['   ',varargin{1},'\n'],varargin{2:end}); end
end

function [b,info] = maximize(S,b,q,active,options)
% Maximum with the draws q, in coordinates in which the scores have the unit covariance matrix.
info = struct('LL',NaN,'StartLL',NaN,'Step',NaN,'Noise',NaN,'AtLimit',false,'Vanishing',[],'Iterations',0,'ExitFlag',NaN,'MedianESS',NaN);
start = b; REACH = 8; % standard errors (given the other parameters): the draws are adapted to the starting point
% Where the value of a coefficient does not follow its level fully, its density moves. Its width is that of the random
% part that the latent variables and the other coefficients leave (the diagonal of the factor). With a much smaller
% width few of the values would count, so that it can only be halved or doubled before new draws are made.
o = S.d.opt; [row,column] = factorIndex(o); K = o.NVarA; diagonal = K+find(row == column);
width = diagonal(any(q.w < 1,3) & active(diagonal)); lowest = abs(start(width))/2; highest = abs(start(width))*2;
for attempt = 1:4
    [f,g,noise] = evaluate(S,b,q,true);
    if any(~isfinite(f)) || any(~isfinite(g(:))), error('HMXL:ISFit','The likelihood or its gradient is not finite with new draws at the current estimates.'); end
    if attempt == 1, info.StartLL = -sum(S.W.*f); end
    if attempt == 1
        [free,unit,C,se] = scoreInformation(S,g,active); limit = REACH*unit;
        step = inf(numel(b),1); step(free) = unit; seAll = inf(numel(b),1); seAll(free) = se;
        spread = (C\(C'\(unit.*noise.covariance(free,free).*unit')))/C/C'; info.Noise = max(unit.*sqrt(max(0,diag(spread)))./se);
    else
        [same,unit,C] = scoreInformation(S,g,free);
        if ~isequal(same,free), break, end
    end
    centre = b; best = {inf,zeros(nnz(free),1)};
    try
        [~,~,info.ExitFlag,output] = fminunc(@objective,zeros(nnz(free),1),options);
        info.Iterations = info.Iterations+output.iterations; finished = true;
    catch exception % the line search of fminunc can stop with an error when only rounding is left to gain
        if ~contains(lower(exception.identifier),'optim'), rethrow(exception); end
        info.ExitFlag = 5; finished = false;
    end
    b = point(best{2}); info.LL = -best{1};
    info.AtLimit = any(abs(b(free)-start(free)) > .9*limit) || ...
        any((abs(b(width)) < 1.05*lowest | abs(b(width)) > .95*highest) & abs(b(width)-start(width)) > .1*seAll(width));
    if finished || norm(best{2},inf) < 1e-3 || info.AtLimit, break, end % else once more from there, in new coordinates
end
info.Step = max(abs(b(free)-start(free))./se);
info.Vanishing = false(K,1); info.Vanishing(row(diagonal-K)) = abs(b(diagonal)) < .35*step(diagonal); % the steps of the Hessian (0.3) would cross zero
    function x = point(z)
        x = centre; x(free) = centre(free)+unit.*(C\z);
    end
    function [value,gradient] = objective(z)
        x = point(z);
        if any(abs(x(free)-start(free)) > limit) || any(abs(x(width)) < lowest | abs(x(width)) > highest) || any(~isfinite(x)) % too far: the optimizer tries a shorter step
            value = NaN; gradient = zeros(size(z)); return
        end
        if nargout > 1
            [fx,gx] = evaluate(S,x,q,true); gradient = sum(S.W.*gx,1)'; gradient = C'\(unit.*gradient(free));
        else
            fx = evaluate(S,x,q,false);
        end
        value = sum(S.W.*fx);
        if ~isfinite(value), value = NaN; end
        if value < best{1}, best = {value,z}; end
    end
end

function [free,unit,C,se] = scoreInformation(S,g,active)
% The information of the scores of the respondents: parameters that have any, the standard error of each given the others
% (unit), the Cholesky factor of the information in these units, and the standard errors.
curvature = (S.W.*g)'*g; scale = unitsOf(S,diag(curvature));
free = active & scale > 1e-14*max(scale);
unit = 1./sqrt(max(scale(free),realmin));
C = unit.*curvature(free,free).*unit'; C = chol(C+diag(1-diag(C))+1e-6*eye(nnz(free)));
se = unit.*sqrt(sum(inv(C).^2,2));
end

function scale = unitsOf(S,scale)
% Curvature that sets the unit of a step in every parameter: that of the scores, but for a standard deviation
% (an element of the covariance factor) at least a tenth of that of the mean of the same coefficient. Near
% zero its scores vanish, because the likelihood does not depend on its sign.
row = factorIndex(S.d.opt); position = S.d.opt.NVarA+(1:numel(row))';
scale(position) = max(scale(position),.1*scale(row));
end

function [row,column] = factorIndex(o)
% Row and column of the elements of the covariance factor in the order of the parameters (after the K means).
row = (1:o.NVarA)'; column = row;
if o.FullCov == 1, [row,column] = find(tril(true(o.NVarA))); end
end

function [f,g,noise] = evaluate(S,b,q,need)
% Minus log-likelihood and scores of the respondents. The likelihood of a respondent is the mean of the
% likelihoods of his or her nets. noise: covariance matrix of the total scores over sets of draws, from the spread of
% the nets (deviation: the part of every net), and the total scores from each half of the nets.
[fu,gu] = units(S,b,q,need);
N = numel(S.W); owner = q.owner; count = accumarray(owner,1,[N,1]);
least = accumarray(owner,fu,[N,1],@min);
share = exp(least(owner)-fu); total = accumarray(owner,share,[N,1]);
f = least-log(total./count);
g = [];
if ~need, return, end
share = share./total(owner);
P = size(gu,2);
sums = sparse(owner,1:numel(owner),share,N,numel(owner));
g = full(sums*gu);
if nargout < 3, return, end
deviation = share.*(gu-g(owner,:)).*sqrt(count(owner)./(count(owner)-1)).*S.W(owner);
noise.covariance = deviation'*deviation; noise.deviation = deviation;
noise.halves = zeros(P,2);
half = 1+(q.net > count(owner)/2);
for h = 1:2
    in = half == h; t = accumarray(owner(in),share(in),[N,1]);
    gh = full(sparse(owner(in),1:nnz(in),share(in)./t(owner(in)),N,nnz(in))*gu(in,:));
    noise.halves(:,h) = sum(S.W.*gh,1)';
end
end

function [fu,gu] = units(S,b,q,need)
p = hybrid_parameters(S.d,b); d = S.d;
U = numel(q.owner); first = 1:S.block:U; m = numel(first);
ff = cell(m,1); gg = ff; last = min(first+S.block-1,U);
if strcmp(S.backend,'pool')
    shared = q.shared;
    parfor j = 1:m
        [ff{j},gg{j}] = hybrid_is_block(shared.Value.d,p,shared.Value.q,first(j):last(j),need);
    end
else
    if strcmp(S.backend,'gpu'), p = onGPU(p); end
    for j = 1:m
        [ff{j},gg{j}] = hybrid_is_block(d,p,q,first(j):last(j),need);
        if strcmp(S.backend,'gpu'), ff{j} = gather(ff{j}); gg{j} = gather(gg{j}); end
    end
end
fu = vertcat(ff{:}); gu = vertcat(gg{:});
end

function ess = effective(S,b,q)
[~,~,ess] = moments(S,b,q);
end

function [state,LL] = adapt(S,b,state,owner,rounds,label,vanishing)
% Posterior means and covariance matrices of the standard normal variates at b, from draws of the present proposals,
% and how far the coefficients follow their levels (vanishing: those whose random part is close to zero follow fully).
for k = 1:rounds
    q = draws(S,b,state,owner,1000+100*label+k);
    [m,V,ess,moved,kept,both,LL] = moments(S,b,q);
    old = reshape(min(25./ess,.8),1,1,[]); % few effective draws: stay near the present proposal
    state.mean = m;
    state.cov = (1-old).*V+old.*state.cov;
    K = size(both,1);
    part = (kept(1:K,:)-both)./(moved(1:K,:)+kept(1:K,:)-2*both); % the least noisy combination w*S+(1-w)*H
    part(~isfinite(part) | kept(1:K,:) > 1e200) = 1; part(vanishing,:) = 1;
    state.part = min(max(part,0),1);
    state.kept = kept(K+1:end,:) < moved(K+1:end,:);
    state.ess = ess;
end
end

function [m,V,ess,moved,kept,both,LL] = moments(S,b,q)
p = hybrid_parameters(S.d,b); d = S.d; gpu = strcmp(S.backend,'gpu');
if gpu, p = onGPU(p); end
N = numel(S.W); U = numel(q.owner); K = size(q.w,1); J = K+size(q.cL,1);
fu = zeros(U,1); essu = fu; mu = zeros(J,U); Vu = zeros(J,J,U); movedu = mu; keptu = mu; bothu = zeros(K,U);
for first = 1:S.block:U
    u = first:min(first+S.block-1,U);
    [fb,~,post] = hybrid_is_block(d,p,q,u,false);
    if gpu, fb = gather(fb); post = structfun(@gather,post,'UniformOutput',false); end
    fu(u) = fb; essu(u) = post.ess; mu(:,u) = reshape(post.mean,J,[]); Vu(:,:,u) = post.cov;
    movedu(:,u) = reshape(post.moved,J,[]); keptu(:,u) = reshape(post.kept,J,[]); bothu(:,u) = reshape(post.both,K,[]);
end
owner = q.owner; count = accumarray(owner,1,[N,1]); least = accumarray(owner,fu,[N,1],@min);
share = exp(least(owner)-fu); total = accumarray(owner,share,[N,1]);
LL = -sum(S.W.*(least-log(total./count)));
share = share./total(owner);
sums = sparse(1:U,owner,share,U,N);
m = full(mu*sums); moved = full(movedu*sums); both = full(bothu*sums); kept = keptu; kept(isinf(kept)) = 1e300; kept = full(kept*sums);
second = reshape(Vu,J*J,U)+reshape(reshape(mu,J,1,U).*reshape(mu,1,J,U),J*J,U);
V = reshape(full(second*sums),J,J,N)-reshape(m,J,1,N).*reshape(m,1,J,N);
ess = 1./full(sum(sparse(1:U,owner,share.^2./essu,U,N),1))';
end

function p = onGPU(p)
for name = {'mu','V','bm','bl','bs','bsLV','bstr','bmea','latentV','mean','s','correction','normV'}
    if isfield(p,name{1}), p.(name{1}) = gpuArray(p.(name{1})); end
end
end

function q = draws(S,b,state,owner,label)
% New draws: one randomized net for every element of owner.
d = S.d; o = d.opt; K = o.NVarA; L = o.NLatent; R = S.points; U = numel(owner);
random = [S.random;true(L,1)]; J = nnz(random);
p = hybrid_parameters(d,b);
rng(mod(S.seed+7919*label,2^32),'twister');
base = net(scramble(sobolset(J+1),'MatousekAffineOwen'),R)';
shift = rand(J+1,U);
own = R-ceil(R/8); % the first R/8 points come from the model distribution
from = [true(1,R-own),false(1,own)]; nu = 5; share = own/R;
[sorted,order] = sort(owner); begin = accumarray(sorted,(1:U)',[],@min);
q.net = zeros(U,1); q.net(order) = (1:U)'-begin(sorted)+1; % number of the net among those of the respondent
q.R = R; q.owner = owner; q.p0 = p;
q.F = zeros(K,R,U); q.Z = zeros(L,R,U); q.lw = zeros(1,R,U);
q.w = reshape(state.part(:,owner),K,1,U); q.w(diag(p.V(:,1:K)) == 0,:,:) = 1; q.cL = reshape(state.kept(:,owner),L,1,U);
C = zeros(J,J,numel(S.W)); logdet = zeros(1,numel(S.W));
for n = 1:numel(S.W)
    V = 1.25*state.cov(random,random,n); V = (V+V')/2;
    [c,flag] = chol(V+1e-9*eye(J),'lower');
    if flag, c = eye(J); end
    C(:,:,n) = c; logdet(n) = sum(log(diag(c)));
end
constant = gammaln((nu+J)/2)-gammaln(nu/2)-J/2*log(nu*pi);
for first = 1:S.block:U
    u = first:min(first+S.block-1,U); n = numel(u); who = owner(u);
    x = mod(base+reshape(shift(:,u),J+1,1,n),1); x = min(max(x,1e-15),1-1e-15);
    z = -sqrt(2)*erfcinv(2*x(1:J,:,:));
    centre = reshape(state.mean(random,who),J,1,n); c = C(:,:,who);
    e = z;
    e(:,~from,:) = centre+pagemtimes(c,z(:,~from,:)./sqrt(radius(x(J+1,~from,:),nu)));
    y = pagemldivide(c,e-centre);
    lt = constant-reshape(logdet(who),1,1,n)-(nu+J)/2*log1p(sum(y.^2,1)/nu)+log(share);
    lp = -sum(e.^2,1)/2-J/2*log(2*pi)+log1p(-share);
    top = max(lt,lp); logq = top+log(exp(lt-top)+exp(lp-top));
    all_ = zeros(K+L,R,n); all_(random,:,:) = e;
    eta = all_(1:K,:,:); eps_ = all_(K+1:end,:,:);
    q.F(:,:,u) = eta; q.Z(:,:,u) = eps_;
    cL = q.cL(:,:,u);
    if any(cL(:)) % the latent variable itself; its density in this coordinate has the factor s
        LV = (pagemtimes(p.bstr',reshape(d.Xstr(who,:)',o.NVarStr,1,n))-p.mean+eps_)./p.s;
        q.Z(:,:,u) = cL.*LV+~cL.*eps_;
    end
    q.lw(:,:,u) = -logq-J/2*log(2*pi)-sum(cL.*log(p.s),1);
end
if strcmp(S.backend,'gpu'), q.p0 = onGPU(p); end
if strcmp(S.backend,'gpu') && 8*U*R*(K+L+1) < .4*gpuDevice().AvailableMemory
    q.F = gpuArray(q.F); q.Z = gpuArray(q.Z); q.lw = gpuArray(q.lw);
elseif strcmp(S.backend,'pool')
    q.shared = parallel.pool.Constant(struct('d',d,'q',q));
end
end

function r = radius(u,nu)
% chi-square quantile divided by its degrees of freedom, by interpolation (relative error below 1e-6)
persistent table
if isempty(table)
    grid = unique([logspace(-15,-3,20000),linspace(1.001e-3,1-1.001e-3,200000),1-logspace(-3,-15,20000)]');
    table = griddedInterpolant(grid,chi2inv(grid,nu)/nu,'linear');
end
r = reshape(table(u(:)),size(u));
end

function S = chooseBackend(S,b)
% CPU, parallel pool or graphics card, as EstimOpt.GPU says; with 'auto' the faster one.
o = S.d.opt; choice = 'auto';
if isfield(o,'GPU') && ~isempty(o.GPU), choice = lower(char(string(o.GPU))); end
choice = strrep(strrep(choice,'false','cpu'),'true','gpu');
if strcmp(choice,'0'), choice = 'cpu'; elseif strcmp(choice,'1'), choice = 'gpu'; end
rows = o.NAlt*o.NCT; perUnit = 8*S.points*(4*numel(b)+8*o.NLatent+16*rows+32);
S.backend = 'cpu'; S.block = max(1,floor(64*1024^2/perUnit));
if exist('gcp','file') ~= 0 && isempty(getCurrentTask()) && ~isempty(gcp('nocreate')), S.backend = 'pool'; end
if strcmp(choice,'cpu') || exist('gpuDeviceCount','file') == 0, return, end
try
    if gpuDeviceCount('available') == 0, return, end
    device = gpuDevice;
    if ~device.SupportsDouble, return, end
    G = S; G.backend = 'gpu'; G.block = max(1,floor(.35*double(device.AvailableMemory)/perUnit));
    for name = {'Xstr','Xexp','X','M','Xs','Y','A'}
        if isfield(G.d,name{1}), G.d.(name{1}) = gpuArray(G.d.(name{1})); end
    end
    if strcmp(choice,'auto')
        n = min(numel(S.W),64); J = o.NVarA+o.NLatent;
        trial = struct('mean',zeros(J,numel(S.W)),'cov',repmat(eye(J),1,1,numel(S.W)),'part',ones(o.NVarA,numel(S.W)),'kept',false(o.NLatent,numel(S.W)));
        owner = repmat((1:n)',4,1);
        qc = draws(S,b,trial,owner,1); units(S,b,qc,true); t = tic; units(S,b,qc,true); tc = toc(t);
        qg = draws(G,b,trial,owner,1); units(G,b,qg,true); t = tic; units(G,b,qg,true); tg = toc(t);
        if tg > .9*tc, return, end
    end
    S = G;
catch exception
    if ~contains(exception.identifier,{'gpu','GPU','nomem','OutOfMemory'}), rethrow(exception); end
end
end

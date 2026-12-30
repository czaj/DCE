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
% draws) and two t distributions with 5 degrees of freedom that cover the posterior of his or her
% coefficients and latent variables, reweighted to the model (hybrid_is_block.m says how the
% draws follow the parameters). The estimation repeats
%   1. adapting the t distributions at the current estimates,
%   2. maximizing the likelihood with new draws, fixed during the maximization,
% until the estimates move no more than new draws alone make them move. Then the
% respondents whose scores are the noisiest get more draws, and all get twice as many as long
% as the estimates do not settle. The observed Hessian at the last solution is the mean over at
% least two independent sets of draws, and up to eight while it is not positive definite or
% other draws would change a standard error by more than 10%. When other draws would move the
% estimates by more than 0.3 standard errors, there are more draws, as far as s.MaxDraws
% allows, and the last steps are repeated.
%
% A standard deviation close to zero (its variance is less than one standard error from zero)
% needs draws of a special form, see the function draws. The data do not tell it from zero, which is
% the edge of its range: it stays at its estimate without a standard error and does not count
% when the estimates are compared.
%
% The latent variables are normalised with the moments of the draws of the first
% estimation, so that the parameters mean the same in both.
%
% fit: bhat, LL, LLdetailed, g, jacobian (weighted scores), ESS, NDraws and
%   hess            observed Hessian (all parameters; zeros for held ones and for the random
%                   part of a coefficient in Vanishing)
%   Vanishing       coefficients whose random part the data do not tell from zero: the standard
%                   deviation of an independent one, or with correlated ones the diagonal
%                   element of the covariance factor when it is next to zero
%   Flat            with correlated coefficients: directions (columns, all parameters) in which the
%                   covariance factor can be turned with no change in the likelihood (hybrid_flat_directions.m)
%   Basis           the directions in which the standard errors are calculated: the covariance matrix is
%                   Basis*inv(Basis'*hess*Basis)*Basis' (Basis without Flat: the identity matrix)
%   Rounds          for every round Step, the largest change of a parameter, and Noise, the
%                   largest standard deviation of a parameter over sets of draws, both in
%                   standard errors; Ratio, the changes of all parameters relative to what
%                   other draws alone would make them (about 1); Expected, what other draws
%                   alone would add to the maximum; the estimates and others
%   HessianSets     sets of draws from which the Hessian comes
%   Settled         the last changes were within what other draws alone would make them, and the
%                   likelihood with other draws is not much lower
%   LLnew           log-likelihood at the estimates with other draws
%   SimulationSE    standard deviation of the estimates over sets of draws
%   SimulationErrorSE  the same for the standard errors, from the Hessian of each half of the draws
%   SimulationBias  jackknife estimate of the bias from the number of draws
%   SimulationError    median and largest SimulationSE and largest SimulationErrorSE in standard errors, those
%                   of the elements of the covariance matrix of the coefficients instead of its factor
% Errors have the identifier HMXL:ISFit.
started = tic;
previous = rng; putBack = onCleanup(@() rng(previous)); %#ok<NASGU>
d = hybrid_prepare('HMXL',args); d.E = zeros(size(d.E,1),1); % the draws of the first estimation are not used, only their moments
b = args{end}(:); o = d.opt; P = numel(b); N = o.NP; W = W(:).*ones(N,1);
active = true(P,1);
if isfield(o,'BActive') && ~isempty(o.BActive), active = o.BActive(:) ~= 0; end
NETS = 4;                          % randomized nets per respondent: their spread is the simulation error
points = s.NRep/NETS;              % points of a net
S = struct('d',d,'W',W,'points',points,'seed',s.Seed,'random',o.Dist(:) ~= -1,'near',2^(1/4),'parameters',P,'backend','','block',[],'workers',[]);
S = chooseBackend(S,b);

% proposals at the starting values: from the model distribution towards the posterior
J = o.NVarA+o.NLatent; info = struct('Vanishing',false(o.NVarA,1),'Small',false(o.NVarA,1));
state = struct('mean',zeros(J,N),'cov',repmat(eye(J),1,1,N),'part',ones(o.NVarA,N),'kept',false(o.NLatent,N),'ess',[],'pairs',info.Small,'follow',[],'centre',[],'spread',[]);
owner = repmat((1:N)',NETS,1);
[state,LL] = adapt(S,b,state,owner,8,0,info);
if ~isfinite(LL), error('HMXL:ISFit','The likelihood with importance-sampled draws is not finite at the estimates of the first stage.'); end

% A random part of width zero is a stationary point whatever the data say, because the likelihood does not depend on
% its sign. Where the first estimation has left one there, it is made as large as the data could tell from zero.
[row,column] = factorIndex(o); diagonal = o.NVarA+find(row == column); diagonal = diagonal(active(diagonal));
[~,g] = evaluate(S,b,draws(S,b,state,owner,0),true);
least = smallest(S,g); own = least(row(diagonal-o.NVarA)); zero = abs(b(diagonal)) < own & isfinite(own);
b(diagonal(zero)) = own(zero).*(1-2*(b(diagonal(zero)) < 0));
info.Small = smallParts(S,b,least);
if any(zero) || any(info.Small), state = adapt(S,b,state,owner,2,-1,info); end

options = optimoptions('fminunc','Algorithm','quasi-newton','SpecifyObjectiveGradient',true,'Display','off',...
    'MaxIterations',200,'MaxFunctionEvaluations',2000,'OptimalityTolerance',1e-3,'StepTolerance',1e-7);
fit.Rounds = struct('LL',{},'StartLL',{},'Step',{},'Noise',{},'Ratio',{},'Expected',{},'AtLimit',{},'AtLowest',{},'Vanishing',{},'Small',{},'Iterations',{},'ExitFlag',{},'MedianESS',{},'bhat',{});
for round = 1:10
    if round > 1 && any(info.AtLowest)
        b = narrower(b,info); state = adapt(S,b,state,owner,1,10+round,info);
    end
    q = draws(S,b,state,owner,round);
    [b,info] = maximize(S,b,q,active,options);
    info.MedianESS = median(state.ess);
    fit.Rounds(round) = info;
    report(s,'round %d: LL %.3f -> %.3f with the same draws, largest step %.2f SE, noise %.2f SE, ratio %.1f, %d iterations',round,info.StartLL,info.LL,info.Step,info.Noise,info.Ratio,info.Iterations);
    state = adapt(S,b,state,owner,2,round,info);
    if settled(info) || (round > 2 && info.Step < 1 && ~info.AtLimit), break, end % close enough: what is left needs more draws
end

% more draws where the scores are noisy, and for all while the estimates do not settle
nets = NETS*ones(N,1); limit = max(1,s.MaxDraws/s.NRep)*NETS*N;
more = moreNets(S,b,state,nets,active,limit,40);
if ~settled(info), more = max(more,twice(nets,limit)); end
if sum(more) <= limit, nets = more; end
options.OptimalityTolerance = 1e-4; fit.Settled = false;
[b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,20);
if any(q.w(info.Vanishing,:,:) < 1,'all') || any(info.Small & ~q.pairs) % a random part that has become small only now
    [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,50);
end

% The Hessian at the maximum, averaged over independent sets of draws until it is known well enough, and more draws for the
% estimates when they need them.
sets = 0;
for pass = 1:30
    if sets == 0
        owner = repelem((1:N)',nets); [f,g,noise] = evaluate(S,b,q,true); qh = q; gh = g; sumH = 0; weights = []; changes = {}; oneNet = 0;
        % A random part that the data do not tell from zero is at the edge of its range (its sign means nothing) and has no
        % standard error: it stays as it is, and the Hessian is that of the other parameters.
        curved = active; curved(diagonal(info.Vanishing(row(diagonal-o.NVarA)))) = false; curved(ofSmallParts(S,info.Small)) = false;
        part = noise.deviation./max(sqrt(W(q.owner)),realmin); % with it, part'*part is what the simulation adds to the products of the scores
    else
        if sets == 1, state = adapt(S,b,state,owner,1,290+pass,info); end
        others = repelem((1:N)',shareNets(sqrt(oneNet)/sum(sqrt(oneNet)),NETS*ones(N,1),sum(nets),true)); % as many draws, for the respondents that make the Hessian noisy
        qh = draws(S,b,state,others,300+pass); [~,gh] = evaluate(S,b,qh,true);
    end
    [H,halves,moving_,rough] = observedHessian(S,b,qh,gh,curved); sets = sets+1; if sets == 1, moving = moving_; end
    count = accumarray(qh.owner,1,[N,1]); oneNet = (oneNet*(sets-1)+accumarray(qh.owner,rough,[N,1]).*count)/sets;
    weights(sets) = 1/max(sum(rough),realmin); changes{sets} = (halves(:,:,1)-halves(:,:,2))/2; sumH = sumH+weights(sets)*H; %#ok<SAGROW> the difference between the halves is as large as the error of their mean
    H = sumH/sum(weights); ok = diag(H) ~= 0;
    [flat,basis] = hybrid_flat_directions(b,H,ok,(o.FullCov == 1)*o.NVarA,(W.*g)'*g,part'*part);
    [C,indefinite] = chol(basis'*H*basis); more = nets; fit.HessianSets = sets;
    fit.SimulationError = struct('Median',NaN,'Largest',NaN,'LargestSE',NaN); text = 'the Hessian is not positive definite';
    if ~indefinite % simulation error of the estimates and of the standard errors, in standard errors
        root = basis(ok,:)/C; [~,se,response,T] = quantities(S,b,ok,root,smallest(S,g)); % the covariance matrix of the estimates is root*root'
        inSE = sqrt(max(0,sum((response*moving(ok,ok)).*response,2)));
        errorSE = zeros(P,1); for k = 1:sets, errorSE = errorSE+(weights(k)/sum(weights)*sum((T*(root'*changes{k}(ok,ok)*root)).*T,2)./(2*se.^2)).^2; end, errorSE = sqrt(errorSE);
        fit.SimulationError = struct('Median',median(inSE(isfinite(se))),'Largest',max(inSE),'LargestSE',max(errorSE));
        if fit.SimulationError.Largest < .3 && ((sets > 1 && fit.SimulationError.LargestSE < .1) || (sets == 8 && fit.SimulationError.LargestSE < .3)), break, end
        text = sprintf('other draws would move the estimates by up to %.2f SE and the SE by up to %.0f%%',fit.SimulationError.Largest,100*fit.SimulationError.LargestSE);
        if fit.SimulationError.Largest >= .3, more = moreNets(S,b,state,nets,active,limit,60+pass,ok,root); end
    end
    if sum(more) < 1.25*sum(nets), more = twice(nets,limit); end
    full_ = sum(more) < 1.25*sum(nets);
    if (indefinite && sets < 4+4*full_) || (~indefinite && fit.SimulationError.Largest < .3 && sets < 8) % the Hessian is the problem
        if sets > 1, report(s,'%s: the Hessian again with other draws',text); end
        continue
    end
    if full_ || pass > 20, break, end
    nets = more; sets = 0; report(s,'%s: more draws',text);
    [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,60+15*pass);
end
fit.bhat = b; fit.LLdetailed = W.*f; fit.LL = -sum(fit.LLdetailed);
fit.jacobian = W.*g; fit.g = sum(fit.jacobian,1)';
fit.ESS = effective(S,b,q);
fit.NDraws = nets(:)*points;
fit.exitf = info.ExitFlag;
fit.Vanishing = info.Vanishing | info.Small; fit.hess = H; fit.Flat = flat; fit.Basis = basis;

% simulation error of the estimates and of the standard errors, for every parameter
fit.SimulationSE = nan(P,1); fit.SimulationErrorSE = nan(P,1); fit.SimulationBias = nan(P,1); expected = 0;
if ~indefinite
    V = root*root';
    fit.SimulationSE(ok) = sqrt(max(0,sum((V*moving(ok,ok)).*V,2)));
    e = 0; for k = 1:sets, e = e+(weights(k)/sum(weights)*sum((V*changes{k}(ok,ok)).*V,2)./(2*sqrt(diag(V)))).^2; end, fit.SimulationErrorSE(ok) = sqrt(e);
    fit.SimulationBias(ok) = -V*mean(noise.halves(ok,:),2);
    expected = trace(V*moving(ok,ok));
end
% the likelihood at the estimates with other draws: the maximum is higher by about the trace of
% inverse(H)*noise, because the estimates fit the draws a little; much more means that they fit nothing else
state = adapt(S,b,state,owner,1,400,info);
f = evaluate(S,b,draws(S,b,state,owner,400),false);
fit.LLnew = -sum(W.*f);
fit.Settled = fit.Settled && fit.LL-fit.LLnew < 2+3*expected;
fit.NRep = s.NRep; fit.Seed = s.Seed; fit.Backend = S.backend; fit.State = state; % State: mean and covariance matrix of the variates of every respondent, the form of the draws
fit.EstimationSeconds = toc(started);
end

function [H,halves,moving,rough] = observedHessian(S,b,q,g,curved)
% Central differences of the scores over half a conditional standard error to both sides. The simulated likelihood is a little
% rough, and over a shorter distance the roughness would dominate; the likelihood itself is close to a parabola there.
%   halves  the same from each half of the draws
%   moving  covariance matrix over sets of draws of the total scores, averaged over the points of the differences: what other
%           draws would move the maximum by. At the maximum itself the scores of the nets agree more than elsewhere.
%   rough   what every net adds to the variance of the elements of the Hessian, scaled with the information of the scores
% The likelihood depends on the variance of an independent coefficient, not on the sign of its standard deviation s. The
% curvature in s is therefore 4*s^2 times that in the variance, and a part that comes from the slope in the variance, which is
% zero at the maximum. Only the first is calculated: near zero the second is all that a difference between draws would show.
P = numel(b); o = S.d.opt; K = o.NVarA; step = zeros(P,1); information = unitsOf(S,sum(S.W.*g.^2,1)');
step(information > 0) = .5./sqrt(information(information > 0));
[row,column] = factorIndex(o); own = K+find(row == column); % random parts: not across zero
step(own) = min(step(own),max(.6*step(own),.5*abs(b(own))));
H = zeros(P,P,3); total = 0; count = 0; rough = zeros(numel(q.owner),1); unit = 1./sqrt(max(information,realmin)).*curved;
for j = find(curved & step > 0)'
    up = b(j)+step(j); down = b(j)-step(j); isSD = o.FullCov == 0 && j > K && j <= 2*K;
    x = b; x(j) = up; [~,g1,n1] = evaluate(S,x,q,true); x(j) = down; [~,g2,n2] = evaluate(S,x,q,true);
    total = total+n1.deviation+n2.deviation; count = count+2; rough = rough+(unit(j)/(up-down))^2*sum(((n1.deviation-n2.deviation).*unit').^2,2);
    g1 = [sum(S.W.*g1,1)',n1.halves]; g2 = [sum(S.W.*g2,1)',n2.halves]; change = up-down;
    if isSD, g1(j,:) = g1(j,:)*b(j)/up; g2(j,:) = g2(j,:)*b(j)/down; change = (up^2-down^2)/(2*b(j)); end
    H(:,j,:) = reshape((g1-g2)/change,P,1,3);
end
H(~curved,:,:) = 0; total = total/count; moving = total'*total;
H = (H+pagetranspose(H))/2; halves = H(:,:,2:3); H = H(:,:,1);
end

function [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,label)
% New draws and the maximum with them until the estimates settle, with twice as many draws after every round in which they do
% not. At most four rounds without more draws: at the limit, or while a random part is still halved in every round.
same = 0;
for k = 1:12
    owner = repelem((1:numel(nets))',nets);
    report(s,'draws per respondent: %d to %d, mean %.0f',min(nets)*S.points,max(nets)*S.points,mean(nets)*S.points);
    if k > 1, b = narrower(b,info); end
    state = adapt(S,b,state,owner,2,label+k,info);
    q = draws(S,b,state,owner,label+k);
    [b,info] = maximize(S,b,q,active,options);
    info.MedianESS = median(state.ess);
    fit.Rounds(end+1) = info; fit.Settled = settled(info);
    report(s,'new draws: LL %.3f -> %.3f with the same draws, largest step %.2f SE, noise %.2f SE, ratio %.1f, %d iterations',info.StartLL,info.LL,info.Step,info.Noise,info.Ratio,info.Iterations);
    if fit.Settled, break, end
    more = twice(nets,limit); if ~info.AtLimit && sum(more) > 1.25*sum(nets), nets = more; else, same = same+1; end
    if same == 4, break, end
end
end

function b = narrower(b,info)
% A random part that has become as small as the last round allowed will probably be smaller still.
b(info.AtLowest) = b(info.AtLowest)/2;
end

function yes = settled(info)
% The difference between the maxima with two independent sets of draws has the standard deviation sqrt(2) times the noise.
% Ratio, the root mean square of the moves in these units, is about one when only the draws move the estimates (and up to
% 1.5, because the noise is measured at one point of a likelihood that is a little rough). A random part that is still halved in
% every round (AtLimit) has not arrived, unless the covariance matrix of the coefficients stays the same: another element
% of its factor takes over. A gain in the likelihood much larger than the noise explains means that the estimates fit the draws.
yes = (info.Step < .3 || (info.Ratio < 2 && info.Step < 1 && ~info.AtLimit)) && info.LL-info.StartLL < 2+3*info.Expected;
end

function more = twice(nets,limit)
% Twice as many nets for everybody, or as many of them as the limit allows: first for those who have the fewest.
more = 2*nets; [~,order] = sort(nets,'descend');
for n = order', if sum(more) <= limit, break, end, more(n) = nets(n); end
end

function nets = moreNets(S,b,state,nets,active,limit,label,free,root)
% Number of nets of every respondent: more where the scores are noisy, never fewer than now, at most limit together.
% The noise comes from several sets of draws. The parameters count in proportion to their noise, and the
% target is a simulation error of about a fifth of a standard error in the noisiest ones. The covariance matrix of the
% estimates (root*root', for the parameters free) comes from the Hessian when it is there, else from the scores.
N = numel(nets); variance = zeros(N,numel(b)); SETS = 5; owner = repelem((1:N)',nets);
units_ = sparse(owner,1:numel(owner),1,N,numel(owner));
for k = 1:SETS
    [~,g,noise] = evaluate(S,b,draws(S,b,state,owner,1e6+100*label+k),true);
    if nargin < 9, [in,unit,C] = scoreInformation(S,g,active); spread = unit.*(C\eye(nnz(in))); else, in = free; spread = root; end
    [~,~,response] = quantities(S,b,in,spread,smallest(S,g)); response(ofSmallParts(S,state.pairs),:) = 0;
    part = noise.deviation(:,in)*response'; % what every net adds to the noise of the estimates, in standard errors
    variance = variance+full(units_*part.^2)/SETS;
end
total = sum(variance,1)';
if ~(sum(total) > 0), return, end
one = variance*total/sum(total).*nets; % of one net
nets = shareNets(sqrt(one)*sum(sqrt(one))/.2^2,nets,limit,false);
end

function nets = shareNets(wanted,least,limit,fill)
% Numbers of nets, powers of two times 4 and at least least: as wanted when these are at most limit together, else smaller by a
% common factor. fill: wanted has the proportions only, and limit is what they are to add up to.
size_ = @(factor) max(least,4*2.^min(8,max(0,ceil(log2(max(factor*wanted,4)/4)-.5)))); low = 0; high = 1;
if sum(size_(1)) <= limit
    if ~fill, nets = size_(1); return, end
    while sum(size_(high)) <= limit && high < 1e30, high = 4*high; end
end
for k = 1:60
    middle = (low+high)/2;
    if sum(size_(middle)) > limit, high = middle; else, low = middle; end
end
nets = size_(low);
end

function report(s,varargin)
if s.Display ~= 0, fprintf(['   ',varargin{1},'\n'],varargin{2:end}); end
end

function [b,info] = maximize(S,b,q,active,options)
% Maximum with the draws q, in coordinates in which the scores have the unit covariance matrix.
info = struct('LL',NaN,'StartLL',NaN,'Step',NaN,'Noise',NaN,'Ratio',NaN,'Expected',NaN,'AtLimit',false,'AtLowest',[],'Vanishing',[],'Small',[],'Iterations',0,'ExitFlag',NaN,'MedianESS',NaN,'bhat',[]);
start = b; REACH = 8; % standard errors (given the other parameters): the draws are adapted to the starting point
% Where the value of a coefficient does not follow its level fully, its density moves. Its width is that of the random
% part that the latent variables and the other coefficients leave (the diagonal of the factor). With a much smaller
% width few of the values would count, so that it can only be halved or doubled before new draws are made: it bends
% smoothly towards these limits (function within), and the other parameters still reach their maximum.
o = S.d.opt; [row,column] = factorIndex(o); K = o.NVarA; diagonal = K+find(row == column);
width = diagonal(any(q.w < 1,3) & active(diagonal) & start(diagonal) ~= 0); lowest = abs(start(width))/2; highest = abs(start(width))*2;
for attempt = 1:4
    [f,g,noise] = evaluate(S,b,q,true);
    if any(~isfinite(f)) || any(~isfinite(g(:))), error('HMXL:ISFit','The likelihood or its gradient is not finite with new draws at the current estimates.'); end
    if attempt == 1, info.StartLL = -sum(S.W.*f); end
    if attempt == 1
        [free,unit,C,se] = scoreInformation(S,g,active); limit = REACH*unit;
        step = inf(numel(b),1); step(free) = unit; seAll = inf(numel(b),1); seAll(free) = se;
        least = smallest(S,g); root = unit.*(C\eye(nnz(free))); [level,error_,response] = quantities(S,b,free,root,least);
        response(ofSmallParts(S,q.pairs),:) = 0;
        spread = sqrt(max(0,sum((response*noise.covariance(free,free)).*response,2))); info.Noise = max(spread);
        info.Expected = sum((noise.covariance(free,free)*root).*root,'all'); % by which the maximum is higher because of the noise
        % with pairs of opposite draws a random part of zero is a stationary point: the search starts a little away from it
        away = diagonal(free(diagonal) & q.pairs(row(diagonal-K)) & abs(b(diagonal)) < least(row(diagonal-K))/2);
        b(away) = least(row(away-K))/2.*(1-2*(b(away) < 0));
    else
        [same,unit,C] = scoreInformation(S,g,free);
        if ~isequal(same,free), break, end
    end
    centre = b; centre(width) = start(width).*(1+outside(b(width)./start(width)-1)); best = {inf,zeros(nnz(free),1)};
    try
        [~,~,info.ExitFlag,output] = fminunc(@objective,zeros(nnz(free),1),options);
        info.Iterations = info.Iterations+output.iterations; finished = true;
    catch exception % the line search of fminunc can stop with an error when only rounding is left to gain
        if ~contains(lower(exception.identifier),'optim'), rethrow(exception); end
        info.ExitFlag = 5; finished = false;
    end
    b = point(best{2}); info.LL = -best{1};
    moved = abs(b(width)-start(width)) > .1*seAll(width); info.AtLowest = width(abs(b(width)) < 1.05*lowest & moved);
    info.AtLimit = any(abs(b(free)-start(free)) > .9*limit) || ~isempty(info.AtLowest) || any(abs(b(width)) > .95*highest & moved);
    if finished || norm(best{2},inf) < 1e-3 || info.AtLimit, break, end % else once more from there, in new coordinates
end
info.bhat = b; info.Small = smallParts(S,b,least); moved = abs(quantities(S,b)-level)./error_;
moved(ofSmallParts(S,smallParts(S,start,1.4*least) & smallParts(S,b,1.4*least))) = 0; info.Step = max(moved); % 1.4: and those that chance takes across the limit, up to two standard errors
in = moved > 0 & spread > 0; info.Ratio = sqrt(mean((moved(in)./spread(in)).^2)/2);
info.Vanishing = false(K,1); info.Vanishing(row(diagonal-K)) = abs(b(diagonal)) < .35*step(diagonal); % the differences for the Hessian would cross zero
    function [x,slope] = point(z)
        x = centre; x(free) = centre(free)+unit.*(C\z); slope = ones(size(x));
        [change,slope(width)] = within(x(width)./start(width)-1); x(width) = start(width).*(1+change);
    end
    function [value,gradient] = objective(z)
        [x,slope] = point(z);
        if any(abs(x(free)-start(free)) > limit) || any(~isfinite(x)) % too far: the optimizer tries a shorter step
            value = NaN; gradient = zeros(size(z)); return
        end
        if nargout > 1
            [fx,gx] = evaluate(S,x,q,true); gradient = slope.*sum(S.W.*gx,1)'; gradient = C'\(unit.*gradient(free));
        else
            fx = evaluate(S,x,q,false);
        end
        value = sum(S.W.*fx);
        if ~isfinite(value), value = NaN; end
        if value < best{1}, best = {value,z}; end
    end
end

function [change,slope] = within(change)
% Relative changes bent smoothly into the range from -1/2 to 1; small ones stay as they are.
top = 1-(change < 0)/2; t = tanh(change./top); slope = 1-t.^2; change = top.*t;
end

function change = outside(change)
% The inverse of within.
top = 1-(change < 0)/2; change = top.*atanh(min(change./top,1-1e-6));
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

function [value,se,response,T] = quantities(S,b,free,root,least)
% What the steps and the simulation error of the estimates are measured in: the parameters, but the elements of the
% covariance matrix of the coefficients (their variances, when they are independent) instead of those of its factor. The
% likelihood depends on the matrix only, and where a random part is small the elements of the factor can move a long way with
% next to no change in it.
%   root      the covariance matrix of the estimates of the parameters free is root*root'
%   least     from the function smallest: no element of the matrix is known better than when all are zero
%   se        standard errors of the quantities (Inf for what cannot move)
%   response  their changes, in standard errors, for a change of the scores of the parameters free
%   T         T*T' is their covariance matrix
K = S.d.opt.NVarA; [row,column] = factorIndex(S.d.opt); place = sub2ind([K K],row,column); element = K+(1:numel(row))';
G = zeros(K); G(place) = b(element); M = G*G'; value = b; value(element) = M(place);
if nargout < 2, return, end
T = eye(numel(b));
for j = 1:numel(row) % derivatives of G*G'
    change = zeros(K); change(row(j),:) = G(:,column(j))'; change = change+change'; T(element,element(j)) = change(place);
end
T = T(:,free)*root; se = sqrt(sum(T.^2,2));
bound = least(row).*least(column).*sqrt(1+(row == column)); use = free(element) & isfinite(bound);
se(element(use)) = max(se(element(use)),bound(use)); se(se == 0) = inf;
response = T*root'./se;
end

function least = smallest(S,g)
% The standard deviation of every coefficient that the data can just tell from zero. When the choices of a respondent have the
% information I on his or her coefficient, that of N respondents on its variance is N*I^2/2 at zero: a standard error of
% sqrt(2)*least^2. The scores of the mean have the information N*I.
least = sum(S.W)^(1/4)./sqrt(sum(S.W.*g(:,1:S.d.opt.NVarA).^2,1)');
end

function small = smallParts(S,b,least)
% Random parts of independent coefficients whose variance is less than S.near^2/sqrt(2) = 1 standard error from zero.
K = S.d.opt.NVarA; small = S.d.opt.FullCov == 0 & S.random & isfinite(least) & abs(b(K+(1:K)')) < S.near*least;
end

function elements = ofSmallParts(S,small)
% The parameters that do not count when the estimates are compared: standard deviations that the data do not tell from zero.
% Their variances are within one standard error of zero, and where between zero and this limit they are depends on the draws.
elements = false(S.parameters,1); elements(S.d.opt.NVarA+find(small)) = true;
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
post = moments(S,b,q); ess = post.ess;
end

function [state,LL] = adapt(S,b,state,owner,rounds,label,info)
% Posterior means and covariance matrices of the standard normal variates at b, from draws of the present proposals,
% and how far the coefficients follow their levels (those whose random part is close to zero follow fully).
state.pairs = info.Small;
for k = 1:rounds
    q = draws(S,b,state,owner,1000+100*label+k);
    post = moments(S,b,q); LL = post.LL;
    old = reshape(min(25./post.ess,.8),1,1,[]); % few effective draws: stay near the present proposal
    state.mean = post.mean;
    state.cov = (1-old).*post.cov+old.*state.cov;
    state = twoCentres(state,post,rounds > 4 && k == 4);
    K = size(post.both,1); moved = post.moved(1:K,:); kept = post.kept(1:K,:);
    part = (kept-post.both)./(moved+kept-2*post.both); % the least noisy combination w*S+(1-w)*H
    part(~isfinite(part) | kept > 1e200) = 1; part(info.Vanishing,:) = 1;
    state.part = min(max(part,0),1);
    state.kept = post.kept(K+1:end,:) < post.moved(K+1:end,:);
    state.ess = post.ess;
    [state.follow,state.part] = following(S,b,state,post.apart,post.with);
end
end

function state = twoCentres(state,post,split)
% The draws of a respondent come from two t distributions, because the posterior is often skewed or has two peaks: the choices
% fit a small scale, or a large one with coefficients within narrow limits. At first both are the same. They are moved apart
% in the direction of the variate with the largest skewness, and then every round is a step of the EM algorithm with the
% weighted draws.
[J,N] = size(post.mean);
if split
    state.centre = repmat(post.mean,1,1,2); state.spread = repmat(post.cov,1,1,1,2);
    for n = 1:N
        sd = sqrt(max(diag(post.cov(:,:,n)),1e-12)); skewness = post.third(:,n)./sd.^3; [~,k] = max(abs(skewness));
        direction = post.cov(:,k,n)/sd(k)*(1-2*(skewness(k) < 0)); state.centre(:,n,:) = post.mean(:,n)+reshape([-.5 1.5].*direction,J,1,2);
    end
elseif ~isempty(state.centre)
    products = post.cov+reshape(post.mean,J,1,N).*reshape(post.mean,1,J,N);
    for n = 1:N
        weight = [post.weight1(n),1-post.weight1(n)]; sums = [post.sum1(:,n),post.mean(:,n)-post.sum1(:,n)]; A = cat(3,post.products1(:,:,n),products(:,:,n)-post.products1(:,:,n));
        for g = 1:2
            effective_ = post.ess(n)*weight(g);
            if ~(effective_ > 2), state.centre(:,n,g) = post.mean(:,n); state.spread(:,:,n,g) = post.cov(:,:,n); continue, end % it covers nothing: start again
            c = sums(:,g)/weight(g); V = A(:,:,g)/weight(g)-c*c'; V = (V+V')/2+.01*post.cov(:,:,n); old = min([5 25]/effective_,.8);
            state.centre(:,n,g) = (1-old(1))*c+old(1)*state.centre(:,n,g); state.spread(:,:,n,g) = (1-old(2))*V+old(2)*state.spread(:,:,n,g);
        end
    end
end
end

function [follow,part] = following(S,b,state,apart,with)
% How far the values of the random coefficients and of the latent variables follow the levels of the coefficients
% (hybrid_is_block.m), for every respondent: the regression of the score S of every level on S-H of all that have a
% density takes away as much of the noise as possible. part: how far a coefficient follows its own level.
o = S.d.opt; K = o.NVarA; L = o.NLatent; N = numel(S.W); part = state.part; lead = leading(S,state);
others = find(S.random & ~lead); rows = [others;K+(1:L)']; J = numel(rows); isLV = rows > K; follow = zeros(K+L,K,N);
to = true(K,1); if o.FullCov == 1, to = lead; end % correlated coefficients follow only constant ones
if ~any(to), follow = []; return, end
bl = reshape(hybrid_parameters(S.d,b).bl,K,L);
for n = 1:N
    A = apart(rows,rows,n); unit = sqrt(diag(A)); if state.ess(n) < 3*J || ~all(isfinite(A),'all') || ~all(unit > 0), continue, end
    A = A./(unit.*unit')+1e-8*eye(J); B = with(rows,:,n)./unit;
    a = -(A\B)./unit; c = a(isLV,:).*to'; a = a(~isLV,:);
    turned = eye(K)+bl*c; % when a latent variable moves, the levels of the coefficients move with it
    if rcond(turned) < .1, c(:) = 0; turned = eye(K); a = -(A(~isLV,~isLV)\B(~isLV,:))./unit(~isLV); end
    if o.FullCov == 1 % the coefficients follow their own levels as before, and those of the constant ones
        a(:,lead) = (a(:,lead)+(1-part(others,n)).*bl(others,:)*c(:,lead))/turned(lead,lead); a(:,~lead) = 0;
    else
        a = a/turned; own = sub2ind(size(a),(1:numel(others))',others); part(others,n) = min(max(1+a(own),0),1); a(own) = 0;
    end
    follow(others,:,n) = a; follow(K+1:end,:,n) = c;
end
end

function lead = leading(S,state)
% Coefficients without a density of their own that is wide enough: constant ones and, when the coefficients are independent, those with a small random part.
lead = ~S.random; if S.d.opt.FullCov == 0, lead = lead | state.pairs; end
end

function post = moments(S,b,q)
% The moments of the variates of every respondent that hybrid_is_block calculates for the nets, over all nets of the respondent.
p = hybrid_parameters(S.d,b); d = S.d; gpu = strcmp(S.backend,'gpu');
if gpu, p = onGPU(p); end
N = numel(S.W); U = numel(q.owner); K = size(q.w,1); J = K+size(q.cL,1); f = zeros(U,1); x = [];
for first = 1:S.block:U
    u = first:min(first+S.block-1,U);
    [fb,~,part] = hybrid_is_block(d,p,q,u,false);
    if gpu, fb = gather(fb); part = structfun(@gather,part,'UniformOutput',false); end
    f(u) = fb; names = fieldnames(part)';
    for name = names
        value = reshape(part.(name{1}),[],numel(u)); if isempty(x) || ~isfield(x,name{1}), x.(name{1}) = zeros(size(value,1),U); end
        x.(name{1})(:,u) = value;
    end
end
owner = q.owner; count = accumarray(owner,1,[N,1]); least = accumarray(owner,f,[N,1],@min);
share = exp(least(owner)-f); total = accumarray(owner,share,[N,1]);
LL = -sum(S.W.*(least-log(total./count)));
share = share./total(owner); sums = sparse(1:U,owner,share,U,N);
ess = 1./full(sum(sparse(1:U,owner,share.^2./x.ess(:),U,N),1))';
x.cov = x.cov+reshape(reshape(x.mean,J,1,U).*reshape(x.mean,1,J,U),J*J,U); % products
third = x.third; x = rmfield(x,{'ess','third'}); x.kept(isinf(x.kept)) = 1e300;
post = structfun(@(y) full(y*sums),x,'UniformOutput',false); post.third = full(third*sums); post.LL = LL; post.ess = ess;
post.cov = reshape(post.cov,J,J,N)-reshape(post.mean,J,1,N).*reshape(post.mean,1,J,N);
post.products1 = reshape(post.products1,J,J,N); post.apart = reshape(post.apart,J,J,N); post.with = reshape(post.with,J,K,N);
end

function p = onGPU(p)
for name = {'mu','V','bm','bl','bs','bsLV','bstr','bmea','latentV','mean','s','correction','normV'}
    if isfield(p,name{1}), p.(name{1}) = gpuArray(p.(name{1})); end
end
end

function q = draws(S,b,state,owner,label)
% New draws: one randomized net for every element of owner, one eighth of the points from the model distribution and the others
% from the two t distributions of the respondent.
% Where a random part is close to zero (state.pairs), the respondent's choices say next to nothing about the variate behind it.
% Its draws come from the model distribution, in pairs of opposite values with everything else the same. The likelihood
% does not depend on the sign of the random part, and with such pairs the simulated one does not either: without them
% chance would move the estimate a long way from zero, to another place with every new set of draws.
d = S.d; o = d.opt; K = o.NVarA; L = o.NLatent; R = S.points; U = numel(owner);
pairs = [state.pairs;false(L,1)]; random = [S.random;true(L,1)] & ~pairs; J = nnz(random); M = nnz(pairs);
p = hybrid_parameters(d,b);
rng(mod(S.seed+7919*label,2^32),'twister');
half = R; if M > 0, half = ceil(R/2); end
base = net(scramble(sobolset(J+1+M),'MatousekAffineOwen'),half)';
shift = rand(J+1+M,U);
from = 1+((1:half) <= ceil(half/2)); from((1:half) <= ceil(half/8)) = 0; twice = [1:half,1:R-half]; from = from(twice); nu = 5; % 0: the model distribution
centre = state.centre; spread = state.spread; if isempty(centre), centre = repmat(state.mean,1,1,2); spread = repmat(state.cov,1,1,1,2); end
[sorted,order] = sort(owner); begin = accumarray(sorted,(1:U)',[],@min);
q.net = zeros(U,1); q.net(order) = (1:U)'-begin(sorted)+1; % number of the net among those of the respondent
q.R = R; q.owner = owner; q.p0 = p; q.pairs = state.pairs;
q.F = zeros(K,R,U); q.Z = zeros(L,R,U); q.lw = zeros(1,R,U); q.first = zeros(1,R,U);
q.w = reshape(state.part(:,owner),K,1,U); q.w(diag(p.V(:,1:K)) == 0 | state.pairs,:,:) = 1; q.cL = reshape(state.kept(:,owner),L,1,U);
if ~isempty(state.follow)
    q.lead = leading(S,state); q.follow = state.follow(:,:,owner); middle = (p.bstr'*d.Xstr'-p.mean+state.mean(K+1:end,:))./p.s; q.mid = reshape(middle(:,owner),L,1,U);
end
C = zeros(J,J,numel(S.W),2); logdet = zeros(2,numel(S.W));
for n = 1:numel(S.W), for g = 1:2
    V = 1.25*spread(random,random,n,g); V = (V+V')/2;
    [c,flag] = chol(V+1e-9*eye(J),'lower');
    if flag, c = eye(J); end
    C(:,:,n,g) = c; logdet(g,n) = sum(log(diag(c)));
end, end
constant = gammaln((nu+J)/2)-gammaln(nu/2)-J/2*log(nu*pi);
for first = 1:S.block:U
    u = first:min(first+S.block-1,U); n = numel(u); who = owner(u);
    x = mod(base+reshape(shift(:,u),J+1+M,1,n),1); x = min(max(x(:,twice,:),1e-15),1-1e-15);
    z = -sqrt(2)*erfcinv(2*x(1:J,:,:));
    e = z; lt = zeros(2,R,n);
    for g = 1:2
        in = from == g; e(:,in,:) = reshape(centre(random,who,g),J,1,n)+pagemtimes(C(:,:,who,g),z(:,in,:)./sqrt(radius(x(J+1,in,:),nu)));
    end
    for g = 1:2
        y = pagemldivide(C(:,:,who,g),e-reshape(centre(random,who,g),J,1,n));
        lt(g,:,:) = constant-reshape(logdet(g,who),1,1,n)-(nu+J)/2*log1p(sum(y.^2,1)/nu)+log(nnz(from == g)/R);
    end
    lp = -sum(e.^2,1)/2-J/2*log(2*pi)+log(nnz(from == 0)/R);
    top = max(max(lt,[],1),lp); logq = top+log(sum(exp(lt-top),1)+exp(lp-top)); q.first(:,:,u) = 1./(1+exp(min(lt(2,:,:)-lt(1,:,:),700)));
    all_ = zeros(K+L,R,n); all_(random,:,:) = e; opposite = 0;
    if M > 0
        e = -sqrt(2)*erfcinv(2*x(J+2:end,:,:)); e(:,half+1:end,:) = -e(:,half+1:end,:);
        all_(pairs,:,:) = e; opposite = sum(e.^2,1)/2;
    end
    eta = all_(1:K,:,:); eps_ = all_(K+1:end,:,:);
    q.F(:,:,u) = eta; q.Z(:,:,u) = eps_;
    cL = q.cL(:,:,u);
    if any(cL(:)) % the latent variable itself; its density in this coordinate has the factor s
        LV = (pagemtimes(p.bstr',reshape(d.Xstr(who,:)',o.NVarStr,1,n))-p.mean+eps_)./p.s;
        q.Z(:,:,u) = cL.*LV+~cL.*eps_;
    end
    q.lw(:,:,u) = -logq-J/2*log(2*pi)-sum(cL.*log(p.s),1)+opposite;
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
        trial = struct('mean',zeros(J,numel(S.W)),'cov',repmat(eye(J),1,1,numel(S.W)),'part',ones(o.NVarA,numel(S.W)),'kept',false(o.NLatent,numel(S.W)),'pairs',false(o.NVarA,1),'follow',[],'centre',[],'spread',[]);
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

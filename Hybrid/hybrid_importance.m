function fit = hybrid_importance(args,W,s)
% HMXL, or MXL (MXL/mxl_importance.m), estimated again with importance-sampled draws (EstimOpt.ImportanceSampling = 1).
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
% as the estimates do not settle. Respondents for whom few of the draws count get their t
% distributions from Markov chains (hybrid_is_chains.m). With correlated coefficients the
% estimation begins with steps of the EM algorithm (function emSteps); after them, and where
% many more draws are needed, the maximum is found with many sets of draws together (function
% newton). Without other parameters the means of the last EM steps are the estimates, and the
% Hessian comes from the posterior distributions of the respondents (functions atSolution and
% posteriorHessian). Otherwise the observed Hessian at the last solution is the mean over at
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
%                   part of a coefficient in Vanishing), with the curvature in the directions of Weak raised
%   ObservedHessian the same before anything was raised
%   HessianMethod, Optimizer   how the Hessian and the estimates were calculated
%   Vanishing       coefficients whose random part the data do not tell from zero: the
%                   standard deviation of an independent coefficient, the diagonal element of the
%                   covariance factor of a correlated one (not when there are no other parameters)
%   Weak            with correlated coefficients: directions in which the data do not determine
%                   their covariance matrix (hybrid_flat_directions.m, hybrid_weak_directions.m).
%                   Share: a parameter has no standard error when more than this share of its
%                   variance comes from them
%   Rounds          for every round Step, the largest change of a parameter, and Noise, the
%                   largest standard deviation of a parameter over sets of draws, both in
%                   standard errors; Ratio, the changes of all parameters relative to what
%                   other draws alone would make them (about 1); Expected, what other draws
%                   alone would add to the maximum; the estimates and others
%   HessianSets     sets of draws from which the Hessian comes
%   Rounds(1)       after EM steps: their number is in Iterations
%   Settled         the last changes were within what other draws alone would make them, and the
%                   likelihood with other draws is not much lower
%   LLnew           log-likelihood at the estimates with other draws
%   Gain            what a Newton step would still add to the log-likelihood, after EM steps,
%                   without the directions of Weak; when it is large, or when the step is, what
%                   it really adds with the same draws
%   LastStep        the largest change of a parameter in this step, in standard errors
%   SimulationSE    standard deviation of the estimates over sets of draws
%   SimulationErrorSE  the same for the standard errors, from the Hessian of each half of the draws
%   SimulationBias  jackknife estimate of the bias from the number of draws
%   SimulationError    median and largest SimulationSE and largest SimulationErrorSE in standard errors, those
%                   of the elements of the covariance matrix of the coefficients instead of its factor
% Errors have the identifier HMXL:ISFit.
started = tic; s.Started = started;
previous = rng; putBack = onCleanup(@() rng(previous)); %#ok<NASGU>
d = hybrid_prepare('HMXL',args); d.E = zeros(size(d.E,1),1); % the draws of the first estimation are not used, only their moments
b = args{end}(:); o = d.opt; P = numel(b); N = o.NP; W = W(:).*ones(N,1);
active = true(P,1);
if isfield(o,'BActive') && ~isempty(o.BActive), active = o.BActive(:) ~= 0; end
NETS = 4;                          % randomized nets per respondent: their spread is the simulation error
points = s.NRep/NETS;              % points of a net
S = struct('d',d,'W',W,'points',points,'seed',s.Seed,'random',o.Dist(:) ~= -1,'near',2^(1/4),'parameters',P,'active',active,'whole',false,'backend','','block',[],'workers',[]); % whole: correlated coefficients and no other parameters
S = chooseBackend(S,b);

% proposals at the starting values: from the model distribution towards the posterior
J = o.NVarA+o.NLatent; info = struct('Vanishing',false(o.NVarA,1),'Small',false(o.NVarA,1));
state = struct('mean',zeros(J,N),'cov',repmat(eye(J),1,1,N),'part',ones(o.NVarA,N),'kept',false(o.NLatent,N),'ess',[],'pairs',info.Small,...
    'follow',[],'centre',[],'spread',[],'hard',false(N,1),'chains',[],'known',false(N,1)); % hard: few of the draws count; known: the chains have been run before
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
first = 1;
[b,state,steps,whole,together,arrived] = emSteps(S,b,state,owner,active,info,s); S.whole = whole; % correlated coefficients
if steps > 0 % is there anything left to do with one set of draws?
    q = draws(S,b,state,owner,1);
    [~,info] = maximize(S,b,q,active,optimoptions(options,'MaxIterations',0)); % only the noise
    info.Ratio = 0; info.MedianESS = median(state.ess); info.Iterations = steps; fit.Rounds(1) = info;
    if whole, first = 11; end % a maximization with one set of draws would only fit the draws
end
for round = first:10
    if round > 1 && any(info.AtLowest)
        b = narrower(S,b,info); state = adapt(S,b,state,owner,1,10+round,info);
    end
    q = draws(S,b,state,owner,round);
    [b,info] = maximize(S,b,q,active,options);
    info.MedianESS = median(state.ess);
    fit.Rounds(round) = info;
    report(s,'round %d: LL %.3f -> %.3f with the same draws, largest step %.2f SE, noise %.2f SE, ratio %.1f, %d iterations',round,info.StartLL,info.LL,info.Step,info.Noise,info.Ratio,info.Iterations);
    state = adapt(S,b,state,owner,2,round,info);
    if settled(info) || (round > 2 && info.Step < 1 && ~info.AtLimit) || (round > 1 && onlyDraws(info)), break, end % close enough: what is left needs more draws
end

% more draws where the scores are noisy, and for all while the estimates do not settle
nets = NETS*ones(N,1); limit = max(1,s.MaxDraws/s.NRep)*NETS*N;
more = moreNets(S,b,state,nets,active,limit,40);
options.OptimalityTolerance = 1e-4; fit.Settled = false;
if ~whole && ~(onlyDraws(info) && sum(more) > 4*sum(nets)) % with many parameters it can take many more draws: Newton steps below
    if ~settled(info), more = max(more,twice(nets,limit)); end
    if sum(more) <= limit, nets = more; end
    [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,20);
    if any(q.w(info.Vanishing,:,:) < 1,'all') || any(info.Small & ~q.pairs) % a random part that has become small only now
        [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,50);
    end
end

% The Hessian at the maximum, averaged over independent sets of draws until it is known well enough, and more draws for the
% estimates when they need them: a few more, with which the likelihood is maximized again, or many (function newton).
sets = 0; many = []; turn = 0; M = 1; MOST = 128; % M: sets of draws behind the estimates
if whole % nothing but the means and the covariance matrix of the coefficients: the estimates are the mean of many EM steps, each with draws of its own
    M = together; owner = repelem((1:N)',nets); report(s,'%d EM steps, the estimates are the mean of the last %d',steps,M);
    for turn = 1:12, last = atSolution(S,b,state,owner,M,turn,info,s); if ~last.better || turn == 12 || (turn >= 4 && ~last.indefinite), break, end, b = last.there; state = last.state; end % as long as the likelihood is higher where a step of Newton's method leads, or one along the lowest curvature when that is negative
    rawH = last.rawH; f = last.f; g = last.g; halves_ = last.bias; moving = last.moving; H = last.H; root = last.root; errors = last.errors; indefinite = last.indefinite; ok = last.ok; sets = last.sets; weights = ones(1,sets); info.ExitFlag = arrived;
    fit.Weak = last.weak; fit.SimulationError = last.error_; fit.HessianSets = 2*sets;
end
for pass = 1:100*~whole
    if sets == 0
        owner = repelem((1:N)',nets);
        if isempty(many)
            [f,g,noise] = evaluate(S,b,q,true); qh = q; gh = g; halves_ = noise.halves;
            part = noise.deviation./max(sqrt(W(q.owner)),realmin); simulated = part'*part; % what the simulation adds to the products of the scores
        else
            f = many.f; g = many.g; simulated = many.simulated; halves_ = many.bias;
            state = adapt(S,b,state,owner,1,290+pass,info); qh = draws(S,b,state,owner,300+pass); [~,gh] = evaluate(S,b,qh,true);
        end
        sumH = 0; sumMoving = 0; weights = []; changes = {}; oneNet = 0;
        % A random part that the data do not tell from zero is at the edge of its range (its sign means nothing) and has no
        % standard error: it stays as it is, and the Hessian is that of the other parameters. Correlated coefficients: hybrid_weak_directions.m.
        curved = active; curved(diagonal(info.Vanishing(row(diagonal-o.NVarA)))) = false; curved(ofSmallParts(S,info.Small)) = false;
    else
        if sets == 1, state = adapt(S,b,state,owner,1,290+pass,info); end
        others = repelem((1:N)',shareNets(sqrt(oneNet)/sum(sqrt(oneNet)),NETS*ones(N,1),sum(nets),true)); % as many draws, for the respondents that make the Hessian noisy
        qh = draws(S,b,state,others,300+pass); [~,gh] = evaluate(S,b,qh,true);
    end
    [H,halves,moving_,rough] = observedHessian(S,b,qh,gh,curved); sets = sets+1;
    count = accumarray(qh.owner,1,[N,1]); oneNet = (oneNet*(sets-1)+accumarray(qh.owner,rough,[N,1]).*count)/sets;
    weights(sets) = 1/max(sum(rough),realmin); changes{sets} = (halves(:,:,1)-halves(:,:,2))/2; sumH = sumH+weights(sets)*H; sumMoving = sumMoving+weights(sets)*moving_; moving = sumMoving/sum(weights); %#ok<SAGROW> the difference between the halves is as large as the error of their mean
    H = sumH/sum(weights); rawH = H; ok = diag(H) ~= 0; more = nets; fit.HessianSets = sets;
    [H,fit.Weak,errors,root,fit.SimulationError,response,text] = inverted(S,b,H,ok,g,moving,M,changes,weights/sum(weights),simulated); indefinite = isempty(root); % the covariance matrix of the estimates is root*root'
    enough = fit.SimulationError.Largest < .3 || (M == MOST && ~indefinite);
    if isempty(many)
        if enough && ((sets > 1 && fit.SimulationError.LargestSE < .1 && ~fit.SimulationError.Missing) || (sets == 8 && fit.SimulationError.LargestSE < .3)), break, end
        if ~indefinite && ~enough, more = moreNets(S,b,state,nets,active,limit,60+pass,ok,root); end
        if sum(more) < 1.25*sum(nets), more = twice(nets,limit); end
        full_ = sum(more) < 1.25*sum(nets);
        if (indefinite && sets < 4+4*full_ && ~onlyDraws(info)) || (enough && sets < 8) % the Hessian is the problem
            if sets > 1, report(s,'%s: the Hessian again with other draws',text); end
            continue
        end
        if (full_ && enough) || pass > 20, break, end
        if ~full_ && sum(more) <= 2*sum(nets) && ~onlyDraws(info)
            nets = more; sets = 0; report(s,'%s: more draws',text);
            [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,60+15*pass); continue
        end
    elseif fit.Settled
        if (enough && sets > 1 && fit.SimulationError.LargestSE < .1 && ~fit.SimulationError.Missing) || (enough && sets >= 8 && fit.SimulationError.LargestSE < .3) || sets == 32, break, end
        if sets < 3 || mod(sets,4) == 0, report(s,'%s: the Hessian again with other draws (%d sets so far)',text,sets); end
        continue
    elseif turn == 8, break
    end
    if indefinite, root = inverseRoot(replacement(H(ok,ok),(W.*g(:,ok))'*g(:,ok))); [~,~,response] = quantities(S,b,ok,root,smallest(S,g)); end
    doubtful = H; if ~indefinite && fit.SimulationError.LargestSE < .3, doubtful = []; end % is it good enough for the steps?
    spread = sqrt(max(0,sum((response*moving(ok,ok)).*response,2))); % what one set of draws can move the estimates by, in standard errors
    if ~(max(spread)/sqrt(M) < .3), M = min(MOST,max([4,2*(M > 1)*M,ceil((max(spread)/.2)^2)])); end
    turn = turn+1; sets = 0; if turn == 1, M = min(M,16); end % near the maximum first, then with all
    report(s,'%s: %d sets of draws together',text,M);
    [b,many,info] = newton(S,b,state,owner,ok,root,doubtful,M,turn,info,s,spread/sqrt(M),sum((moving(ok,ok)*root).*root,'all')/M); fit.Rounds(end+1) = info;
    fit.Settled = turn > 1 && settled(info); % from the maximum with other draws to this one
    if turn < 8 && ~fit.Settled && ~isempty(info.AtLowest)
        [b,info] = halved(S,b,info,many,ok,diagonal); [many.f,many.g,many.bias,many.simulated] = pool(S,b,state,owner,M,10*turn,b,true); % the likelihood where the estimates are now
    end
end
fit.bhat = b; fit.LLdetailed = W.*f; fit.LL = -sum(fit.LLdetailed); fit.Gain = 0; fit.LastStep = NaN; fit.HessianMethod = 'central differences of the analytical gradient, with new draws';
fit.Optimizer = 'quasi-newton, repeated with new draws until the estimates settle'; if steps > 0, fit.Optimizer = [sprintf('%d steps of the EM algorithm with new draws, then ',steps),fit.Optimizer]; end
if whole, fit.Optimizer = sprintf('%d steps of the EM algorithm with new draws; the estimates are the mean of the last %d',steps,M); fit.Gain = last.gain; fit.LastStep = last.step; fit.Settled = ~last.better; fit.HessianMethod = 'posterior distributions of the respondents (Louis 1982)'; end
fit.jacobian = W.*g; fit.g = sum(fit.jacobian,1)';
if M == 1, fit.ESS = effective(S,b,q); else, fit.ESS = M*effective(S,b,draws(S,b,state,owner,399)); end
fit.NDraws = nets(:)*points*M;
fit.exitf = info.ExitFlag;
fit.Vanishing = (info.Vanishing | info.Small) & S.random & active(o.NVarA+find(row == column)); fit.hess = H; fit.ObservedHessian = rawH;

% simulation error of the estimates and of the standard errors, for every parameter
fit.SimulationSE = nan(P,1); fit.SimulationErrorSE = nan(P,1); fit.SimulationBias = nan(P,1); expected = 0;
if ~indefinite
    V = root*root';
    fit.SimulationSE(ok) = sqrt(max(0,sum((V*moving(ok,ok)).*V,2)/M));
    e = 0; for k = 1:sets, e = e+(weights(k)/sum(weights)*sum((V*errors{k}(ok,ok)).*V,2)./(2*sqrt(diag(V)))).^2; end, fit.SimulationErrorSE(ok) = sqrt(e);
    fit.SimulationBias(ok) = -V*mean(halves_(ok,:),2);
    expected = trace(V*moving(ok,ok))/M;
end
% the likelihood at the estimates with other draws: the maximum is higher by about the trace of
% inverse(H)*noise, because the estimates fit the draws a little; much more means that they fit nothing else
state = adapt(S,b,state,owner,1,400,info);
if M == 1, f = evaluate(S,b,draws(S,b,state,owner,400),false); else, f = pool(S,b,state,owner,M,9,b,false); end
fit.LLnew = -sum(W.*f);
fit.Settled = fit.Settled && (~whole || arrived) && fit.LL-fit.LLnew < 2+3*expected;
fit.NRep = s.NRep; fit.Seed = s.Seed; fit.Backend = S.backend; fit.State = rmfield(state,'chains'); % State: mean and covariance matrix of the variates of every respondent, the form of the draws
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
kept = own(any(q.w(row(own-K),:,:) < 1,3)); step(kept) = min(step(kept),.9*abs(b(kept))); % nowhere across zero where values stay behind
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

function r = atSolution(S,b,state,owner,M,turn,info,s)
% Correlated coefficients and no other parameters, after the steps of emSteps: the likelihood, its gradient and the Hessian at b, and what is left to gain.
%   M        sets of draws for the likelihood
%   f, g     minus log-likelihood of the respondents and its gradient; bias, moving: of the total scores (see pool)
%   H        Hessian (posteriorHessian), with the curvature in the directions of weak raised (hybrid_weak_directions.m); root*root': its inverse; errors: its simulation errors, from so many sets
%   gain     what a step of Newton's method would add to the log-likelihood: in the directions that the data determine, beyond what the simulation error explains, as far
%            as no variance vanishes or more than doubles
%   step     the largest change in this step, in standard errors (means, and elements of the covariance matrix that have a standard error)
%   better   the gain would be one or more, or the step more than 0.3, and with the same draws the likelihood is really higher there (gain: by how much): the scores of a
%            few respondents may mislead
%   there    the parameters after this step, with the proposals for them (state)
[r.f,r.g,r.bias,~,r.moving] = pool(S,b,state,owner,M,10*turn+1,b,true); report(s,'LL %.3f with %d sets of draws',-sum(S.W.*r.f),M);
shape = posteriorHessian(S,b,state,[],2,600+20*turn); changes = {}; P = numel(b); o = S.d.opt; K = o.NVarA;
for k = 1:8 % until other draws would change the standard errors by less than a tenth and all means and standard deviations have one, at most 64 sets with twice as many draws
    shape = posteriorHessian(S,b,state,shape,8,600+20*turn+k); changes = [changes,squeeze(num2cell(shape.each,[1 2]))']; r.sets = numel(changes); r.H = mean(cat(3,changes{:}),3); r.ok = diag(r.H) ~= 0; ok = r.ok; %#ok<AGROW>
    r.rawH = r.H; errors = cellfun(@(x) (x-r.H)*sqrt(r.sets/(r.sets-1)),changes,'UniformOutput',false); [r.H,r.weak,r.errors,r.root,r.error_,~,text] = inverted(S,b,r.H,ok,r.g,r.moving,M,errors,ones(1,r.sets)/r.sets);
    report(s,'%s (Hessian from %d sets of draws)',text,2*r.sets); if r.error_.LargestSE < .1 && ~r.error_.Missing, break, end
end
r.indefinite = isempty(r.root); if r.indefinite, r.root = inverseRoot(replacement(r.H(ok,ok),(S.W.*r.g(:,ok))'*r.g(:,ok))); [r,found] = alongLowest(S,b,state,owner,M,turn,info,s,r); if found, return, end
    [r.H,r.weak,r.errors,root,r.error_,~,text] = inverted(S,b,r.rawH,ok,r.g,r.moving,M,errors,ones(1,r.sets)/r.sets,[],true); if ~isempty(root), r.root = root; r.indefinite = false; report(s,'%s: the likelihood hardly changes along it, it counts as undetermined',text); end
end
part = r.root*r.root'-r.weak.Directions(ok,:)*r.weak.Directions(ok,:)'; slope = -sum(S.W.*r.g(:,ok),1)'; step = zeros(P,1); step(ok) = part*slope;
[row,column] = factorIndex(o); place = sub2ind([K K],row,column); element = K+(1:numel(row)); random = find(S.random); n = numel(random); G = zeros(K); G(place) = b(element); g = G(random,random); F = zeros(K); F(place) = step(element); F = tril(g\F(random,random)); X = F+F';
t = min(1,.9/max(1e-6,max(abs(eig(X))))); r.gain = max(0,slope'*part*slope-sum(part.*r.moving(ok,ok),'all')/M)*(t-t^2/2); r.better = false;
change = chol(symmetric(eye(n)+t*X),'lower'); r.there = b+t*step; G(random,random) = g*change; r.there(element) = G(place);
least = smallest(S,r.g); [level,error_] = quantities(S,b,ok,r.root,least); moved = abs(quantities(S,r.there)-level)./error_; moved(undetermined(S,b,r.weak,error_,least)) = 0; r.step = max(moved);
if r.gain < 1 && r.step < .3, return, end
r.gain = S.W'*(pool(S,b,state,owner,M,10*turn+2,b,false)-pool(S,r.there,state,owner,M,10*turn+2,b,false)); r.better = r.gain > .05; r.gain = max(0,r.gain); if ~r.better, return, end
D = ones(1,numel(S.W)); means = (1:K)'; if o.NVarM > 0 && ~o.mCT, D = [D;reshape(gather(S.d.M),o.NVarM,[])]; means = [means,reshape(element(end)+(1:K*o.NVarM),K,o.NVarM)]; end
r.state = adapt(S,r.there,turned(state,change\eye(n),(g\reshape(t*step(means(random,:)),n,[]))*D,random,size(state.mean,1)),owner,2,1200+turn,info); report(s,'a step of Newton''s method adds %.2f to the log-likelihood',r.gain);
end

function [r,found] = alongLowest(S,b,state,owner,M,turn,info,s,r)
% The steps of the EM algorithm can end at a point that is a minimum of the likelihood in one direction: where the variance of a combination of the coefficients has become small, for example, and the likelihood
% is higher on both sides, when it gets larger and when it vanishes. When it is higher by less than 0.5, for changes up to one and a half times the covariance matrix, the data do not determine this direction. A change of the covariance matrix in the direction of the lowest curvature (with the best values of the means), as far as the likelihood is highest with the same draws.
%   found   r.there, r.state and r.better are those of this step
found = false; o = S.d.opt; K = o.NVarA; [row,column] = factorIndex(o); place = sub2ind([K K],row,column); element = K+(1:numel(row))'; random = find(S.random); n = numel(random); G = zeros(K); G(place) = b(element); g = G(random,random);
mine = S.random(row) & S.random(column); T = hybrid_relative_factor(g,S.active(element(mine))); e = element(mine); e = e(S.active(e)); other = r.ok(:); other(element) = false;
A = T'*r.rawH(e,e)*T; B = r.rawH(other,e)*T; L = r.rawH(other,other)\B; A = A-B'*L; [Q,curvature] = eig(symmetric(A),'vector'); sets = min(M,16); from = pool(S,b,state,owner,sets,10*turn+3,b,false); best = struct('gain',0);
for k = 1:min(4,nnz(curvature < -.05)) % every direction with a negative curvature
    step = zeros(numel(b),1); step(e) = T*Q(:,k); step(other) = -L*Q(:,k); F = zeros(K); F(place) = step(element); F = tril(g\F(random,random)); X = F+F'; x = eig(symmetric(X));
    for side = [1 -1]
        highest = 0;
        for t = side*min(1.5,.95/max(1e-6,max(-side*x)))*[.1 .25 .5 .8 1]
            change = chol(symmetric(eye(n)+t*X),'lower'); there = b+t*step; G(random,random) = g*change; there(element) = G(place); gain = S.W'*(from-pool(S,there,state,owner,sets,10*turn+3,b,false));
            if gain > best.gain, best = struct('gain',gain,'move',t*step,'there',there,'change',change); end, highest = max(highest,gain); if gain < highest-1, break, end
        end
    end
    report(s,'the curvature is %.2f in one direction: a change along it adds %.2f to the log-likelihood',curvature(k),best.gain); if best.gain >= .5, break, end
end
if best.gain < .5, return, end
D = ones(1,numel(S.W)); means = (1:K)'; if o.NVarM > 0 && ~o.mCT, D = [D;reshape(gather(S.d.M),o.NVarM,[])]; means = [means,reshape(element(end)+(1:K*o.NVarM),K,o.NVarM)]; end
found = true; r.better = true; r.gain = best.gain; r.step = NaN; r.there = best.there; r.state = adapt(S,r.there,turned(state,best.change\eye(n),(g\reshape(best.move(means(random,:)),n,[]))*D,random,size(state.mean,1)),owner,2,1200+turn,info);
end

function r = posteriorHessian(S,b,state,shape,sets,label)
% Observed Hessian of minus the log-likelihood in the means (with their covariates) and the covariance matrix of correlated coefficients, when the model has no other parameters,
% from the first two derivatives of the choice probabilities at every draw (mxl_choice_curvature.m).
%
% The drawn values of a respondent move with the parameters as his or her posterior distribution would if it were normal. Then all draws give the same scores and
% second derivatives, up to what is not normal in the posterior, and there is little simulation noise, whether the choices say much about a coefficient or
% nothing. In units of the present means and factor G (z: standard normal variates, a: change of the means, X: of the covariance matrix), with the mean m and the covariance
% matrix V of this normal distribution, M = 1-V, g and B the gradient and minus the Hessian of the log choice probabilities in z, y = z+m, k = V*g+M*z, v = k-z and J = V*B*V:
%   the values move by V*(a+X*y/2) and in the second order by -V*X*M*(a+X*m)+V*(3/4*X*V*X-X*X)*(z-m)/2
%   score                     a'*k + trace(X*(y*v'+z*z'-M))/2
%   minus second derivative   a'*(J+M*M)*a + a'*(J*X*y-M*V*X*y+2*M*X*(z+v)) + y'*X*(J+V*V)*X*y/4 - z'*X*V*X*y + z'*X*X*z + 2*v'*X*M*X*m
%                             - v'*(3/4*X*V*X-X*X)*(z-m) - trace(X*X+V*X*V*X)/2 + trace(V*X*X)
% The information of a respondent is the posterior mean of the latter less the covariance matrix of the scores (Louis 1982). V is the inverse of 1+sqrt(E(B*B)) and m
% the mean of k: 1 and 0 where the choices say nothing. Any other V and m give the same expectation and more noise. Where the likelihood of a respondent who chooses almost
% without error has sharp limits, B is very large in a few draws, and its root mean square lets the values move less than its mean would.
% The likelihood depends on the covariance matrix, not on its factor: the Hessian has no part that comes from the slope in the elements of the matrix, which is zero at the maximum.
%   shape    V and m come from its fields B and m; [] for a first look, which only returns these
%   r        each: the Hessian from every set of draws (all parameters; zeros for what the model does not have); B, m: for the next call
NETS = 8; N = numel(S.W); d = S.d; o = d.opt; K = o.NVarA; R = NETS*S.points; o.NRep = R; [row,column] = factorIndex(o); gpu = strcmp(S.backend,'gpu'); p = hybrid_parameters(d,b); if gpu, p = onGPU(p); end
random = find(S.random); n = numel(random); nn = n*n; [i,j] = find(tril(true(n))); pairs = numel(i); at = @(i,j) i+(j-1)*n; lower = at(i,j); upper = at(j,i); % elements of a symmetric matrix
G = zeros(K); G(sub2ind([K K],row,column)) = b(K+(1:numel(row))); D = ones(1,N); if o.NVarM > 0 && ~o.mCT, D = [D;reshape(gather(d.M),o.NVarM,N)]; end, Q = size(D,1); A = n*Q; P = A+pairs; % A changes of the means
looking = isempty(shape); if ~looking, m = shape.m; V = zeros(n,n,N); for k = 1:N, [U,x] = eig(symmetric(shape.B(:,:,k)),'vector'); V(:,:,k) = symmetric(U./(1+max(x,0))'*U'); end, M = eye(n)-V; end
rows = o.NAlt*o.NCT; BLOCK = max(1,floor(S.block*(4*numel(b)+16*rows+32)/NETS/(8*nn+8*rows+30*K+4*P))); if ~gpu, BLOCK = min(BLOCK,max(1,floor(2^26/(8*R*nn)))); end % respondents that are calculated together
f = zeros(N,sets); Bs = zeros(nn,N,sets); gs = zeros(n,N,sets); zs = gs; each = zeros(P,P,sets); owner = repelem((1:N)',NETS);
for k = 1:sets
    q = draws(S,b,state,owner,1e5*label+k); C = zeros(P); E = zeros(P,N); T2 = zeros(nn,Q*Q); T3 = zeros(nn,A); T4 = zeros(pairs); Z = zeros(n,N); v_ = Z; ZZ = zeros(nn,N); VZ = ZZ;
    for first = 1:BLOCK:N
        who = first:min(first+BLOCK-1,N); L = numel(who); u = (first-1)*NETS+1:who(end)*NETS; z = reshape(q.F(:,:,u),K,R,L); lw = reshape(q.lw(:,:,u),1,R,L); if gpu && ~isa(z,'gpuArray'), z = gpuArray(z); lw = gpuArray(lw); end
        base = p.mu+pagemtimes(p.V(:,1:K),z); if Q > 1, base = base+pagemtimes(p.bm,d.M(:,:,who)); end, Xa = d.X(:,:,who); if size(d.Xs,2) > 0, Xa = Xa.*exp(pagemtimes(d.Xs(:,:,who),p.bs)); end
        [l,g,B] = mxl_choice_curvature(Xa,d.Y(:,:,who),d.A(:,:,who),o,base,G(:,random)); l = l+lw-sum(z.^2,1)/2; l(isnan(l)) = -inf; z = z(random,:,:);
        top = max(l,[],2); w = exp(l-top); total = sum(w,2); w = w./total; f(who,k) = gather(-top-log(total)); none = w == 0; if any(none(:)), g(repmat(none,n,1)) = 0; B(repmat(reshape(none,1,1,R,L),n,n)) = 0; end
        average = @(x) gather(reshape(pagemtimes(x,'none',w,'transpose'),[],L)); x = reshape(B.*sqrt(reshape(w,1,1,R,L)),n,[],L); Bs(:,who,k) = gather(reshape(pagemtimes(x,'none',x,'transpose'),nn,L));
        if looking, gs(:,who,k) = average(g); zs(:,who,k) = average(z); continue, end
        like = zeros(0,'like',z); Vn = cast(V(:,:,who),'like',like); y = z+cast(reshape(m(:,who),n,1,L),'like',like); v = pagemtimes(Vn,g-z); gs(:,who,k) = average(v+z);
        B = reshape(pagemtimes(Vn,reshape(B,n,[],L)),n,n,[]); B = reshape(pagemtimes(Vn,reshape(permute(B,[2 1 3]),n,[],L)),nn,[]); % V*B*V
        % scores and their covariance matrix, with what the error of their means takes away from it
        W = reshape(S.W(who),1,1,L); s = [v+z;(y(i,:,:).*v(j,:,:)+y(j,:,:).*v(i,:,:))/2+z(i,:,:).*z(j,:,:)]; e = reshape(average(s),[],1,L); Dn = reshape(D(:,who),1,Q,1,L); wide = @(x) [reshape(reshape(x(1:n,:,:),n,1,[],L).*Dn,A,[],L);x(n+1:end,:,:)]; E(:,who) = reshape(wide(e),P,L);
        net = @(x) gather(reshape(sum(reshape(x,size(x,1),S.points,NETS,L),2),[],NETS,L)); x = wide(net(s.*w)-net(w).*e).*sqrt(W*NETS/(NETS-1)); C = C+x(:,:)*x(:,:)'; x = wide(s).*sqrt(w.*W); C = C+gather(x(:,:)*x(:,:)');
        % mean products of V*B*V with the means, and with y*y'
        x = B.*reshape(w.*W,1,[]); T4 = T4+gather(x(lower,:)*(y(i,:).*y(j,:))'); T3 = T3+gather(x*reshape(reshape(y,n,1,[],L).*Dn,A,[])'); T2 = T2+gather(reshape(sum(reshape(x,nn,R,L),2),nn,L))*reshape(reshape(D(:,who),Q,1,L).*reshape(D(:,who),1,Q,L),Q*Q,L)';
        Z(:,who) = average(z); v_(:,who) = average(v); ZZ(:,who) = gather(reshape(pagemtimes(z.*w,'none',z,'transpose'),nn,L)); VZ(:,who) = gather(reshape(pagemtimes(v.*w,'none',z,'transpose'),nn,L));
    end
    if looking, continue, end
    % The terms in X are sums of trace(X*a*X*b') over the respondents: F is the sum of a(:)*b(:)'
    flat = @(x) reshape(x,nn,N); outer = @(x,y) flat(reshape(x,n,1,N).*reshape(y,1,n,N)); add = @(a,b) (a.*S.W')*b'; one = repmat(reshape(eye(n),nn,1),1,N); V1 = flat(V); M1 = flat(M); Zm = outer(Z,m); vc = VZ-outer(v_,m);
    x = zeros(nn,pairs); x(lower,:) = T4; x(upper,:) = T4; F = zeros(nn); F(:,lower) = x; F(:,upper) = x;
    F = F/4+add(flat(pagemtimes(V,V)),ZZ+Zm+outer(m,Z)+outer(m,m))/4-add(V1,ZZ+Zm)+add(one,ZZ)+2*add(M1,outer(v_,m))-.75*add(V1,vc)+add(one,vc)-add(one,one)/2+add(V1,one)-add(V1,V1)/2;
    pick = @(a,b) F(sub2ind([nn nn],a,b)); x = pick(at(j,i'),at(i,j'))+pick(at(j,j'),at(i,i'))+pick(at(i,i'),at(j,j'))+pick(at(i,j'),at(j,i')); I = zeros(P); I(A+1:end,A+1:end) = (x+x')/2;
    MM = flat(pagemtimes(M,M)); MV = flat(pagemtimes(M,V)); c = (1:n)';
    for h = 1:Q % terms in a (the changes of the means for covariate h)
        in = (h-1)*n+c; x = T3(:,in)-add(MV,(Z+m).*D(h,:))+2*add(M1,(Z+v_).*D(h,:)); pick = @(a,b) reshape(x(sub2ind([nn n],a,repmat(b,n,1))),n,[]); I(in,A+1:end) = (pick(at(c,i'),j')+pick(at(c,j'),i'))/2;
        for l = 1:Q, I(in,(l-1)*n+c) = reshape(T2(:,h+(l-1)*Q)+MM*(S.W.*D(h,:)'.*D(l,:)'),n,n); end
    end
    I(A+1:end,1:A) = I(1:A,A+1:end)'; each(:,:,k) = symmetric(I-C+(E.*S.W')*E');
end
share = exp(min(f,[],2)-f); share = share./sum(share,2); pooled = @(x) sum(x.*reshape(share,1,N,sets),3); r.B = reshape(pooled(Bs),n,n,N); r.m = pooled(gs); z = pooled(zs);
for k = 1:N
    [U,x] = eig(symmetric(r.B(:,:,k)),'vector'); r.B(:,:,k) = symmetric(U.*sqrt(max(x,0))'*U'); if looking, r.m(:,k) = z(:,k)+(eye(n)+r.B(:,:,k))\(r.m(:,k)-z(:,k)); end
end
if looking, return, end
inverse = G(random,random)\eye(n); T = blkdiag(kron(eye(Q),inverse),inverse(i,i).*(j == j')); % from changes of the parameters to a and X
means = [(1:K)',reshape(K+numel(row)+(1:K*(Q-1)),K,Q-1)]; index = [reshape(means(random,:),[],1);K+find(S.random(row) & S.random(column))]; r.each = zeros(numel(b),numel(b),sets); r.each(index,index,:) = pagemtimes(pagemtimes(T,'transpose',each,'none'),T);
r.each(~S.active,:,:) = 0; r.each(:,~S.active,:) = 0; % correlations held at zero
end

function [b,state,steps,whole,together,arrived] = emSteps(S,b,state,owner,active,info,s)
% Correlated coefficients: steps of the EM algorithm with new draws in every one. The means (with their covariates) and the covariance matrix of the
% coefficients take the values that they have in the posterior distributions of the respondents.
% A maximization over the elements of the covariance factor with one set of draws fits the draws when there are many of these
% elements, and it ends easily where the matrix is nearly singular: a random part that has become small cannot grow again if that takes a change
% of sign. The steps of EM do not depend on how the matrix is factored, take the likelihood up from any start and need no derivatives, and the
% simulation errors of many steps average out. Where the choices of a respondent say little about a coefficient they are short, and
% the likelihood would go on rising slowly for a thousand steps. When it does not rise much any more, steps that
% know this take over (function informed).
% Where the correlations between some of the coefficients are held at zero (groups of coefficients that are correlated with each other only, EstimOpt.Correlated), the covariance matrix
% keeps these zeros in every step: its free elements take the values of the posterior distributions.
%   steps   number of steps, 0 when the model has independent coefficients, or some of these parameters are held otherwise
%   whole   there are no other parameters
%   together, arrived   the estimates are the mean of so many steps; the likelihood did not rise any more
o = S.d.opt; K = o.NVarA; steps = 0; whole = false; together = 0; arrived = false;
random = find(S.random); n = numel(random); [row,column] = factorIndex(o); element = K+(1:numel(row))'; mine = S.random(row) & S.random(column);
withM = o.NVarM > 0 && ~o.mCT; covariates = reshape(element(end)+(1:K*o.NVarM),K,o.NVarM); covariates = covariates(random,:); % parameters of the covariates of the means
place = sub2ind([K K],row,column); linked = false(K); linked(place) = active(element) & mine; linked = linked | linked'; linked = linked(random,random); % free elements of the covariance matrix
if o.FullCov ~= 1 || n < 2 || ~all(active([random;covariates(:)])) || ~all(diag(linked)) || ~isequal(linked,double(linked)*double(linked) > 0) || any(b(element(mine & ~active(element))) ~= 0), return, end
free = active; free([random;element(mine)]) = false; if withM, free(covariates(:)) = false; end
whole = ~any(free) && o.NLatent == 0 && ~(o.NVarM > 0 && o.mCT); % held parameters of latent variables, or of covariates that vary between choice tasks, are not in posteriorHessian
N = numel(S.W); w = S.W/sum(S.W); J = size(state.mean,1); D = ones(1,N); if withM, D = [D;reshape(gather(S.d.M),o.NVarM,N)]; end
L = zeros(K); L(place) = b(element); old = L(random,random);

% A nearly singular matrix would stay so for a long time: the start is half way between that of the first estimation and its diagonal.
V = old*old'; V = (V+diag(diag(V)))/2; V = V+1e-6*max(diag(V))*eye(n); V(~linked) = 0;
L(random,random) = chol(V,'lower'); b(element) = L(place);
state = turned(state,L(random,random)\old,zeros(n,N),random,J); state = adapt(S,b,state,owner,3,500,info);

BLOCK = 10; near = 0; window = 0; level = []; means = {}; labels = 3e6; % near: the block after which the steps know how much the respondents say
look = optimoptions('fminunc','Algorithm','quasi-newton','SpecifyObjectiveGradient',true,'Display','off','MaxIterations',0);
for block = 1:80
    LL = 0; keep = 0;
    for k = 1:BLOCK
        steps = steps+1; post = moments(S,b,draws(S,b,state,owner,labels+steps),near > 0); LL = LL+post.LL/BLOCK;
        if near > 0
            [shift,C] = informed(post.clean_mean(random,:),post.clean_cov(random,random,:),state.cov(random,random,:),D,w,.2+.1*(block-near <= 2),linked);
        else
            e = post.mean(random,:); [shift,C] = emStep(e,post.cov(random,random,:)+reshape(e,n,1,N).*reshape(e,1,n,N),D,w,linked);
        end
        G = L(random,random); b(random) = b(random)+G*shift(:,1); if withM, b(covariates) = b(covariates)+G*shift(:,2:end); end
        G = G*C; L(random,random) = G; b(element) = L(place); state = turned(state,C\eye(n),shift*D,random,J);
        keep = keep+[b(random);b(covariates(:));reshape(G*G',[],1)]/BLOCK;
    end
    state = adapt(S,b,state,owner,1,500+block,info); level(block) = LL; means{block} = keep; %#ok<AGROW>
    if mod(block,2) == 0, report(s,'step %d: LL %.3f (mean of the last %d)',steps,mean(level(end-1:end)),2*BLOCK); end
    if near == 0 && block >= 6 && mean(level(end-1:end))-mean(level(end-3:end-2)) < 2
        near = block;
    elseif near > 0 && block == near+4
        % the estimates are the mean of as many steps as sets of draws are needed for an error of a tenth of a standard error
        [~,one] = maximize(S,b,draws(S,b,state,owner,labels-1),active,look); window = 2*ceil(min(128,max(40,(one.Noise/.1)^2))/BLOCK/2); last = block+window;
    elseif window > 0 && block >= last && mean(level(end-window/2+1:end))-mean(level(end-window+1:end-window/2)) < .5
        arrived = true; break % and the likelihood has not been rising meanwhile
    end
end
window = max(window,2); together = window*BLOCK; keep = mean([means{end-window+1:end}],2);
b(random) = keep(1:n); b(covariates) = reshape(keep(n+(1:numel(covariates))),size(covariates));
L(random,random) = chol(symmetric(reshape(keep(end-n*n+1:end),n,n)).*linked,'lower'); b(element) = L(place); state = adapt(S,b,state,owner,2,590,info);
end

function [shift,C] = emStep(e,products,D,w,linked)
% A step of the EM algorithm for the means (with covariates D) and the covariance matrix of the coefficients, in the units of their present values:
% the means shift and the factor C of the covariance matrix that the variates have in the posterior distributions of the respondents, from the
% means e and the mean products. linked: the free elements of the matrix, the others are zero (the coefficients are then in groups, and so is the present factor). Near the maximum steps 1.8 times as long as this converge as well, and nearly twice as fast; far from it one of them can lower the likelihood.
shift = ((e.*w')*D')/((D.*w')*D'); d = shift*D; cross_ = (e.*w')*d'; A = sum(products.*reshape(w,1,1,[]),3)-cross_-cross_'+(d.*w')*d';
[U,x] = eig(symmetric(A).*linked,'vector'); C = chol(symmetric(U.*max(x,.01)'.^1.8*U').*linked,'lower'); shift = 1.8*shift;
end

function [shift,C] = informed(e,products,V,D,w,gain,linked)
% The same as a part (gain) of a step of Newton's method, with the information that the respondents would have if their posterior distributions were
% normal. M = 1-V, with the posterior covariance matrix V of the variates, says how much of their variance (1) the choices of a respondent take away.
% The information about the means is the sum of M, and about a relative change B of the factor 2*trace(M*B*M*B). With M = 1, when the
% choices say everything, this is a step of EM. Elsewhere the steps of EM are too short by the factor M, and for the covariance matrix by M*M.
% Where that is less than about .015 the steps are shorter: their simulation error would be larger than what they gain.
[n,N] = size(e); q = size(D,1); M = eye(n)-V; for k = 1:N, [U,x] = eig(symmetric(M(:,:,k)),'vector'); M(:,:,k) = (U.*min(max(x,0),1)')*U'; end
T = (reshape(M,n*n,N).*w')*reshape(M,n*n,N)'; T = reshape(permute(reshape(T,n,n,n,n),[1 3 2 4]),n*n,n*n); % sum of kron(M,M)
I1 = zeros(n*q); for i = 1:q, for j = 1:q, I1((i-1)*n+(1:n),(j-1)*n+(1:n)) = sum(M.*reshape(w'.*D(i,:).*D(j,:),1,1,N),3); end, end
shift = gain*reshape((I1+.01*mean(diag(I1))*eye(n*q))\reshape((e.*w')*D',[],1),n,q); shift = shift/max(1,max(abs(shift(:,1)))/.25);
in = find(linked); B = zeros(n); A = sum(products.*reshape(w,1,1,N),3)-eye(n); B(in) = (T(in,in)+.015*eye(numel(in)))\A(in); B = gain/2*symmetric(B);
[U,x] = eig(B,'vector'); C = chol(symmetric(U.*exp(2*min(max(x,-.1),.1))'*U').*linked,'lower'); % a variance changes by a fifth at most
end

function state = turned(state,turn,shift,random,J)
% The proposals after a change of the means and of the covariance factor: the variates behind the random coefficients become turn*(eta-shift).
T = eye(J); T(random,random) = turn; move = zeros(J,size(state.mean,2)); move(random,:) = shift;
state.mean = T*(state.mean-move); state.cov = pagemtimes(pagemtimes(T,state.cov),T');
if ~isempty(state.centre), for g = 1:2, state.centre(:,:,g) = T*(state.centre(:,:,g)-move); state.spread(:,:,:,g) = pagemtimes(pagemtimes(T,state.spread(:,:,:,g)),T'); end, end
if ~isempty(state.chains), state.chains = pagemtimes(T,state.chains-reshape(move,J,1,[])); end
end

function [b,info,state,q,fit,nets] = settle(S,b,info,state,nets,limit,active,options,fit,s,label)
% New draws and the maximum with them until the estimates settle, with twice as many draws after every round in which they do
% not. At most four rounds without more draws: at the limit, or while a random part is still halved in every round.
same = 0;
for k = 1:12
    owner = repelem((1:numel(nets))',nets);
    report(s,'draws per respondent: %d to %d, mean %.0f',min(nets)*S.points,max(nets)*S.points,mean(nets)*S.points);
    if k > 1, b = narrower(S,b,info); end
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

function yes = onlyDraws(info)
% The estimates move a lot from round to round, but no more than other draws alone would make them.
yes = info.Noise > .5 && info.Ratio < 1.5;
end

function [b,many,info] = newton(S,b,state,owner,free,root,H,sets,turn,info,s,spread,expected)
% The maximum of the likelihood with many sets of draws, by Newton steps.
% With many parameters (correlated coefficients) the scores of the respondents are noisy even with good draws. The
% maximum with one set of draws is then a long way from that of the likelihood, and the maximization, which takes 20 to 200
% evaluations, would be slow with all the draws that are needed. With a Hessian, about five are enough. The sets are drawn
% and used one after another, in the memory of one, and are the same in every step.
%   root   the inverse of the Hessian is root*root'
%   H      a Hessian that is not good enough for this, else empty: the scores make up for it
%   spread, expected   what other draws would move the estimates by, and add to the maximum
%   many   likelihood (f) and scores (g) of the respondents at the maximum, simulated: what the simulation adds to the
%          products of the scores, bias: that of the total scores
from = b; P = numel(b); K = S.d.opt.NVarA; V = zeros(P); V(free,free) = root*root'; label = 10*turn; info.ExitFlag = 0; info.AtLimit = false;
[row,column] = factorIndex(S.d.opt); diagonal = K+find(row == column);
width = diagonal(any(state.part < 1,2) & free(diagonal) & from(diagonal) ~= 0); % these have limits, as in maximize: half and twice, further where the values mostly follow
reach = min(10,1./max(max(1-state.part(row(width-K),:),[],2),.1)); limits = sort(from(width).*[.55.^reach,1.9.^reach],2); low = limits(:,1); high = limits(:,2);
[many,LL] = pooled(b); info.StartLL = LL;
enough = max(.02,1.25*expected); % at the maximum of the likelihood itself the noise alone makes a step look as if it would add half of what other draws add
% An element of the covariance factor that the data say little about moves by at most half of the standard deviation of its coefficient for one
% standard error of the score: a turn of the factor adds nothing to the likelihood, and a large step takes the others out of place.
damping = zeros(P,1); G = zeros(K); G(sub2ind([K K],row,column)) = b(K+(1:numel(row))); sd = sqrt(sum(G.^2,2)); damping(K+(1:numel(row))) = 1./max(.5*sd(row),1e-3).^2;
if ~isempty(H), A = replacement(H(free,free),(S.W.*many.g(:,free))'*many.g(:,free)-many.simulated(free,free)); A = inverseRoot(A+diag(damping(free))); V(free,free) = A*A'; end
for k = 1:15
    slope = -sum(S.W.*many.g,1)'.*free; move = V*slope; gain = slope'*move/2; % what the step would add to the log-likelihood
    move = move*min(1,2/max(abs(move(free))./sqrt(max(diag(V(free,free)),realmin)))); whole = move; held = zeros(0,1); % at most two standard errors at a time
    for again = 1:numel(width) % a width that has reached its limit stays there, and the others take the best step given that
        held = union(held,width(b(width)+move(width) < low-1e-12 | b(width)+move(width) > high+1e-12)); if isempty(held), break, end
        [~,place] = ismember(held,width); left = min(max(b(held)+whole(held),low(place)),high(place))-b(held)-whole(held); pull = V(held,held)\left;
        move = whole+V(:,held)*pull; cost = left'*pull/2; if all(b(width)+move(width) > low-1e-9 & b(width)+move(width) < high+1e-9), break, end
    end
    if ~isempty(held), gain = gain-cost; end
    if gain < enough, info.ExitFlag = 1; break, end
    x = b+move; x(width) = min(max(x(width),low),high); [new,Lx] = pooled(x);
    report(s,'   step %d: LL %.3f, a Newton step that would add %.3f%s',k,Lx,gain,repmat(sprintf(', %d widths at their limit',numel(held)),1,~isempty(held)));
    if ~isfinite(Lx), V = V/16; continue, end
    change = x-b; y = slope+sum(S.W.*new.g,1)'.*free; c = change'*y; % what the Hessian does to the change: its inverse is corrected (BFGS), also after a step too far, which is not made
    if c > 1e-10, A = eye(P)-change*y'/c; V = A*V*A'+change*change'/c; elseif Lx < LL, V = V/16; end
    if Lx > LL-1e-6, b = x; many = new; LL = Lx; end
end
info.LL = LL; info.Iterations = k; info.bhat = b; least = smallest(S,many.g); [level,error_] = quantities(S,from,free,root,least); info.Small = smallParts(S,b,least);
moved = abs(quantities(S,b)-level)./error_; moved(ofSmallParts(S,info.Small)) = 0; in = moved > 0 & spread > 0;
info.Step = max(moved); info.Noise = max(spread); info.Expected = expected; info.Ratio = sqrt(mean((moved(in)./spread(in)).^2)/2);
ends = abs(b(width)) < 1.02*min(abs(limits),[],2); info.AtLowest = width(ends); info.AtLimit = any(ends | abs(b(width)) > .98*max(abs(limits),[],2));
info.Vanishing = vanishing(S,b,many.g,free,diagonal,info.Vanishing);
report(s,'%d sets of draws: LL %.3f -> %.3f in %d Newton steps, largest step %.2f SE, noise %.2f SE, ratio %.1f',sets,info.StartLL,LL,k-1,info.Step,info.Noise,info.Ratio);
    function [r,LL_] = pooled(x)
        [r.f,r.g,r.bias,r.simulated] = pool(S,x,state,owner,sets,label,from,true); LL_ = -sum(S.W.*r.f); if ~isfinite(LL_), LL_ = -inf; end
    end
end

function gone = vanishing(S,b,g,free,diagonal,gone)
% Random parts so close to zero that the differences for the Hessian would cross it, and those that were so before.
[in,unit] = scoreInformation(S,g,free); step = zeros(numel(b),1); step(in) = unit; row = factorIndex(S.d.opt); k = row(diagonal-S.d.opt.NVarA);
if ~S.whole, gone(k) = gone(k) | (free(diagonal) & abs(b(diagonal)) < .35*step(diagonal)); end
end

function [b,info] = halved(S,b,info,many,free,diagonal)
% Random parts that have become as small as the last turn allowed are halved for the next one.
b = narrower(S,b,info); info.Vanishing = vanishing(S,b,many.g,free,diagonal,info.Vanishing);
end

function [f,g,bias,simulated,moving] = pool(S,b,state,owner,sets,label,from,need)
% Minus log-likelihood and scores of the respondents with many sets of draws, made for the parameters from: as evaluate would give them for all the draws together.
%   simulated, moving   what the simulation adds to the products of the scores, and the covariance matrix over sets of draws of the total scores
N = numel(S.W); least = inf(N,1); total = zeros(N,1); moving = 0; sums = 0; single = 0; simulated = 0; g = []; bias = [];
for k = 1:sets
    q = draws(S,from,state,owner,2e5*label+k);
    if need, [fk,gk,noise] = evaluate(S,b,q,true); else, fk = evaluate(S,b,q,false); end
    lower = min(least,fk); old = exp(lower-least); old(isinf(least)) = 0; add = exp(lower-fk); total = old.*total+add; least = lower;
    if need
        sums = old.*sums+add.*gk; single = single+sum(S.W.*gk,1)'/sets; part = noise.deviation./max(sqrt(S.W(q.owner)),realmin); simulated = simulated+part'*part/sets^2; moving = moving+noise.covariance/sets;
    end
end
f = least-log(total/sets);
if need, g = sums./total; bias = (single-sum(S.W.*g,1)')/max(sets-1,1); end
end

function [H,weak,errors,root,error_,response,text] = inverted(S,b,H,ok,g,moving,M,errors,share,noise,flat)
% The root of the inverse of a Hessian (empty when it is not positive definite) and its simulation error. With correlated coefficients the Hessian stays as it is when it is positive definite and
% other draws would change no standard error by more than 30 percent. Otherwise the curvature is raised in the directions in which it is not told from its simulation error (hybrid_weak_directions.m).
%   errors, share   simulation errors of H from the sets of draws, and the weights of the sets
%   noise           for a Hessian from differences of the scores: what the simulation adds to the products of the scores. Turns of the covariance factor on which the data say nothing are
%                   taken apart first, because such a Hessian has only noise there (hybrid_flat_directions.m)
%   flat            the likelihood hardly changes in the direction of the lowest curvature, also when that is negative (alongLowest)
weak = struct('Directions',zeros(numel(b),0),'Curvature',zeros(0,1),'Share',.1); if nargin < 11, flat = false; end
if nargin > 9 && ~isempty(noise) && S.d.opt.FullCov == 1, [H,turns,errors] = hybrid_flat_directions(b,H,ok,S.random,errors,(S.W.*g)'*g,noise); weak.Directions = turns.Directions; weak.Curvature = turns.Curvature; end
[root,error_,response,text] = attempt(H,weak,errors); if S.d.opt.FullCov ~= 1 || error_.LargestSE < .3, return, end
[raised,more,left] = hybrid_weak_directions(b,H,ok,S.random,errors,share,flat); if isempty(more.Curvature), return, end
H = raised; errors = left; weak.Directions = [weak.Directions,more.Directions]; weak.Curvature = [weak.Curvature;more.Curvature]; [root,error_,response,text] = attempt(H,weak,errors);
    function [root,error_,response,text] = attempt(H,weak,errors)
        root = []; response = []; error_ = struct('Median',NaN,'Largest',NaN,'LargestSE',NaN,'Missing',true); text = 'the Hessian is not positive definite'; [C,bad] = chol(H(ok,ok));
        if ~bad, root = C\eye(nnz(ok)); [error_,response,text] = simulationError(S,b,ok,root,g,moving,M,errors,share,weak); end
    end
end

function [error_,response,text] = simulationError(S,b,ok,root,g,moving,M,errors,share,weak)
% Simulation error of the estimates and of the standard errors, in standard errors: root*root' is the covariance matrix of the estimates, moving that of the total scores over sets
% of draws, M the number of sets, errors those of the Hessian with their weights (share).
least = smallest(S,g); [~,se,response,T] = quantities(S,b,ok,root,least); inSE = sqrt(max(0,sum((response*moving(ok,ok)).*response,2))/M);
errorSE = 0; for k = 1:numel(errors), errorSE = errorSE+(share(k)*sum((T*(root'*errors{k}(ok,ok)*root)).*T,2)./(2*se.^2)).^2; end, errorSE = sqrt(errorSE);
missing = false; nothing = false;
if ~isempty(weak.Curvature) % what gets no standard error does not count
    unknown = undetermined(S,b,weak,se,least); inSE(unknown) = 0; errorSE(unknown) = 0; nothing = all(unknown | ~(se > 0));
    K = S.d.opt.NVarA; [row,column] = factorIndex(S.d.opt); none = zeros(K,1); [~,all_] = quantities(S,b,ok,root,none); unknown = undetermined(S,b,weak,all_,none);
    missing = any(unknown([1:K,K+find(row == column)'])); % means and variances that will have no standard error (importance_results.m, importance_weak.m)
end
error_ = struct('Median',median(inSE(isfinite(se))),'Largest',max(inSE),'LargestSE',max(errorSE),'Missing',missing);
text = sprintf('other draws would move the estimates by up to %.2f SE and the SE by up to %.0f%%',error_.Largest,100*error_.LargestSE);
if nothing, text = sprintf('no parameter has a standard error, because every one depends on %d directions that are not determined',numel(weak.Curvature)); end
end

function unknown = undetermined(S,b,weak,se,least)
% Parameters, and elements of the covariance matrix, of whose variance more than weak.Share comes from the directions that the data do not determine.
if isempty(weak.Curvature), unknown = false(numel(b),1); return, end
[~,~,~,part] = quantities(S,b,true(numel(b),1),weak.Directions,least); unknown = sum(part.^2,2) > weak.Share*se.^2;
end

function A = replacement(H,information)
% For a Hessian that is not positive definite or too noisy: the information of the scores is equal to it on average, and every curvature is at
% least half of this information.
unit = 1./sqrt(max(diag(information),1e-6*max(diag(H)))); [U,size_] = eig(symmetric(unit.*information.*unit'),'vector'); C = sqrt(max(size_,.02)).*U'; % C'*C: the information
[U,curvature] = eig(symmetric(C'\(unit.*H.*unit')/C),'vector'); B = sqrt(max(curvature,.5)).*(U'*C)./unit'; A = B'*B;
end

function root = inverseRoot(A)
if any(~isfinite(A(:))), error('HMXL:ISFit','The Hessian is not finite at the current estimates.'); end
unit = 1./sqrt(max(diag(A),realmin)); A = symmetric(unit.*A.*unit'); ridge = 1e-10; [C,flag] = chol(A+ridge*eye(size(A,1)));
while flag, ridge = 10*ridge; [C,flag] = chol(A+ridge*eye(size(A,1))); end
root = unit.*(C\eye(size(A,1))); % root*root' is the inverse of A
end

function A = symmetric(A)
A = (A+A')/2;
end

function b = narrower(S,b,info)
% A random part that has become as small as the last round allowed will probably be smaller still, or on the other side of zero. With independent
% coefficients its sign means nothing. With correlated ones it is the sign of the covariance with the later coefficients, and the density of
% values that stay behind cannot be followed through a width of zero.
b(info.AtLowest) = b(info.AtLowest)/2*(1-2*(S.d.opt.FullCov == 1));
end

function yes = settled(info)
% The difference between the maxima with two independent sets of draws has the standard deviation sqrt(2) times the noise.
% Ratio, the root mean square of the moves in these units, is about one when only the draws move the estimates (and up to
% 1.5, because the noise is measured at one point of a likelihood that is a little rough). A random part that is still halved in
% every round (AtLimit) has not arrived, unless the covariance matrix of the coefficients stays the same: another element
% of its factor takes over. A gain in the likelihood much larger than the noise explains means that the estimates fit the draws.
yes = info.ExitFlag > 0 && (info.Step < .3 || (info.Ratio < 2 && info.Step < 1 && ~info.AtLimit)) && info.LL-info.StartLL < 2+3*info.Expected;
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
if s.Display ~= 0, fprintf(['   %5.1f min  ',varargin{1},'\n'],toc(s.Started)/60,varargin{2:end}); end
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
    if attempt == 4, info.ExitFlag = 0; end
end
info.bhat = b; info.Small = smallParts(S,b,least); moved = abs(quantities(S,b)-level)./error_;
moved(ofSmallParts(S,smallParts(S,start,1.4*least) & smallParts(S,b,1.4*least))) = 0; info.Step = max(moved); % 1.4: and those that chance takes across the limit, up to two standard errors
in = moved > 0 & spread > 0; info.Ratio = sqrt(mean((moved(in)./spread(in)).^2)/2);
info.Vanishing = false(K,1); if ~S.whole, info.Vanishing(row(diagonal-K)) = free(diagonal) & abs(b(diagonal)) < .35*step(diagonal); end % the differences for the Hessian would cross zero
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
%
% Where few of the draws count, their weights say too little about the posterior, and the proposals stay where they are or go
% astray. These respondents (state.hard: less than a tenth of the draws, seen first after six rounds) get proposals from
% Markov chains, which go on from where they were in every later call.
state.pairs = info.Small; beginning = rounds > 4; number = S.points*accumarray(owner,1,[numel(S.W),1]);
for k = 1:rounds
    if k == 1+6*beginning, state = explore(S,b,state,1000+100*label+k); end
    q = draws(S,b,state,owner,1000+100*label+k);
    post = moments(S,b,q); LL = post.LL; easy = ~state.hard;
    old = reshape(min(max(25,3*size(post.mean,1))./post.ess,.8),1,1,[]); % few effective draws: stay near the present proposal
    state.mean(:,easy) = post.mean(:,easy);
    state.cov(:,:,easy) = (1-old(easy)).*post.cov(:,:,easy)+old(easy).*state.cov(:,:,easy);
    state = twoCentres(state,post,beginning && k == 4);
    K = size(post.both,1); moved = post.moved(1:K,:); kept = post.kept(1:K,:);
    part = (kept-post.both)./(moved+kept-2*post.both); % the least noisy combination w*S+(1-w)*H
    part(~isfinite(part) | kept > 1e200) = 1; part(info.Vanishing,:) = 1;
    state.part = min(max(part,0),1);
    state.kept = post.kept(K+1:end,:) < post.moved(K+1:end,:);
    state.ess = post.ess; if ~beginning || k >= 6, state.hard = ~(post.ess > .1*number) | (state.hard & ~(post.ess > .2*number)); end
    [state.follow,state.part] = following(S,b,state,post.apart,post.with);
end
end

function state = explore(S,b,state,label)
% Proposals of the respondents state.hard from Markov chains (hybrid_is_chains.m): 240 steps of 64 chains the first time, 90 later.
CHAINS = 64; GROUP = 16; if ~any(state.hard), return, end
p = hybrid_parameters(S.d,b); d = S.d; [J,N] = size(state.mean); if isempty(state.chains), state.chains = zeros(J,CHAINS,N); end
for known = [false true]
    who = find(state.hard & state.known == known); if isempty(who), continue, end
    groups = ceil(numel(who)/GROUP); streams = cell(groups,1);
    for g = 1:groups, streams{g} = RandStream('Threefry','Seed',mod(S.seed+7919*label+known,2^32)); streams{g}.Substream = g; end
    if ~known, for g = 1:groups, in = (g-1)*GROUP+1:min(g*GROUP,numel(who)); state.chains(:,:,who(in)) = randn(streams{g},J,CHAINS,numel(in)); end, end
    size_ = 1; if strcmp(S.backend,'gpu'), size_ = groups; p = onGPU(p); end % groups that are calculated together: all of them on the graphics card
    m = ceil(groups/size_); ends = cell(m,1); fits = ends; iterations = 240-150*known; from = cell(m,1); old = from; which_ = from; random = from;
    for j = 1:m
        g = (j-1)*size_+1:min(j*size_,groups); which_{j} = who((g(1)-1)*GROUP+1:min(g(end)*GROUP,numel(who))); random{j} = streams(g); from{j} = state.chains(:,:,which_{j});
        if known, old{j} = struct('mean',state.mean(:,which_{j}),'cov',state.cov(:,:,which_{j})); end
    end
    if strcmp(S.backend,'pool')
        parfor j = 1:m, [ends{j},fits{j}] = hybrid_is_chains(d,p,which_{j},from{j},old{j},iterations,random{j}); end
    else
        for j = 1:m, [ends{j},fits{j}] = hybrid_is_chains(d,p,which_{j},from{j},old{j},iterations,random{j}); end
    end
    if isempty(state.centre), state.centre = repmat(state.mean,1,1,2); state.spread = repmat(state.cov,1,1,1,2); end
    for j = 1:m
        w = which_{j}; state.chains(:,:,w) = ends{j}; state.mean(:,w) = fits{j}.mean; state.cov(:,:,w) = fits{j}.cov; state.centre(:,w,:) = fits{j}.centre; state.spread(:,:,w,:) = fits{j}.spread;
    end
    state.known(who) = true;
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
    for n = find(~state.hard)'
        weight = [post.weight1(n),1-post.weight1(n)]; sums = [post.sum1(:,n),post.mean(:,n)-post.sum1(:,n)]; A = cat(3,post.products1(:,:,n),products(:,:,n)-post.products1(:,:,n));
        for g = 1:2
            effective_ = post.ess(n)*weight(g);
            if ~(effective_ > 2), state.centre(:,n,g) = post.mean(:,n); state.spread(:,:,n,g) = post.cov(:,:,n); continue, end % it covers nothing: start again
            c = sums(:,g)/weight(g); V = A(:,:,g)/weight(g)-c*c'; V = (V+V')/2+.01*post.cov(:,:,n); old = min([5 max(25,3*J)]/effective_,.8);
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

function post = moments(S,b,q,jackknife)
% The moments of the variates of every respondent that hybrid_is_block calculates for the nets, over all nets of the respondent.
p = hybrid_parameters(S.d,b); d = S.d; gpu = strcmp(S.backend,'gpu');
if gpu, p = onGPU(p); end
N = numel(S.W); U = numel(q.owner); K = size(q.w,1); J = K+size(q.cL,1);
first = 1:S.block:U; last = min(first+S.block-1,U); m = numel(first); ff = cell(1,m); parts = ff;
if strcmp(S.backend,'pool')
    shared = q.shared;
    parfor k = 1:m, [ff{k},~,parts{k}] = hybrid_is_block(shared.Value.d,p,shared.Value.q,first(k):last(k),false); end
else
    for k = 1:m
        [ff{k},~,parts{k}] = hybrid_is_block(d,p,q,first(k):last(k),false);
        if gpu, ff{k} = gather(ff{k}); parts{k} = structfun(@gather,parts{k},'UniformOutput',false); end
    end
end
f = vertcat(ff{:}); x = struct();
for name = fieldnames(parts{1})'
    values = cell(1,m); for k = 1:m, values{k} = reshape(parts{k}.(name{1}),[],last(k)-first(k)+1); end, x.(name{1}) = horzcat(values{:});
end
owner = q.owner; count = accumarray(owner,1,[N,1]); least = accumarray(owner,f,[N,1],@min);
share = exp(least(owner)-f); total = accumarray(owner,share,[N,1]);
LL = -sum(S.W.*(least-log(total./count)));
share = share./total(owner); sums = sparse(1:U,owner,share,U,N);
ess = 1./full(sum(sparse(1:U,owner,share.^2./x.ess(:),U,N),1))';
x.cov = x.cov+reshape(reshape(x.mean,J,1,U).*reshape(x.mean,1,J,U),J*J,U); % products
third = x.third; x = rmfield(x,{'ess','third'}); x.kept(isinf(x.kept)) = 1e300;
post = structfun(@(y) full(y*sums),x,'UniformOutput',false);
if nargin > 3 && jackknife % means and mean products without the part of the bias that falls with the number of draws: from the nets, leaving out one at a time
    for name = {'mean','cov'}
        all_ = post.(name{1}); left = (all_(:,owner)-x.(name{1}).*share')./(1-share'); part = full(left*sparse(1:U,owner,1,U,N)); fine = accumarray(owner,share,[N,1],@max)' < .8;
        corrected = count'.*all_-(count'-1)./count'.*part; all_(:,fine) = corrected(:,fine); post.(['clean_',name{1}]) = all_;
    end
    post.clean_cov = reshape(post.clean_cov,J,J,N);
end
post.third = full(third*sums); post.LL = LL; post.ess = ess;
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

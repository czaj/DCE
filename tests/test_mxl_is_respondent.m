function test_mxl_is_respondent(outDir)
% MXL with EstimOpt.ImportanceSampling = 1: draws made for each respondent, with the engine of HMXL (Hybrid/hybrid_importance.m).
%
% 1. Three random coefficients, one of them with a small standard deviation, in two data sets. The likelihood is calculated without
%    simulation, on a grid of coefficient values. The estimates are at its maximum and the standard errors are those of its Hessian; a
%    standard deviation that the data do not tell from zero has none. In the first data set the refit with frozen coefficient values that
%    ImportanceSampling = 1 was before (now 'diagonal') lets this standard deviation shrink to 0.001 and gives the mean of this coefficient
%    the standard error 0.002 instead of 0.14.
% 2. The output: a results file of its own, consistent fields, the first estimation unchanged.
% 3. Covariates of the means (by respondent and by choice task) and of the scale, weights, missing answers, a constant coefficient, correlated
%    coefficients, WTP space and a parameter held by BActive: the likelihood is that of LL_mxl, and in two of the four models the estimates are compared with those of many ordinary draws.
% 4. Options that are not available stop before the estimation.
% 5. The Markov chains that find the proposals of respondents with few effective draws (Hybrid/hybrid_is_chains.m): the means and covariance
%    matrices of the coefficients of every respondent are those of the grid.
% 6. Three correlated coefficients with covariates of the means and weights: the estimates are at the maximum of the likelihood on the grid, and the Hessian, which comes from
%    the posterior distributions of the respondents (function posteriorHessian), gives the standard errors of the grid. The same Hessian with the curvature in one direction in the
%    covariance matrix made slightly negative: where its simulation error explains that, only the parameters that depend on this direction lose their standard errors, and those of
%    the others are at most 5 percent larger than with this direction held. Where it does not, nothing has a standard error.
% 7. Correlated coefficients in WTP space: the steps of the EM algorithm lead to the same estimates and standard errors from different draws and from
%    different starting values. (With 512 ordinary draws the standard errors of these means are about half as large, and other for every seed.)
% 8. EffectiveMoments = 1 with a lognormal cost coefficient that does not vary in the data: where the standard deviation of its logarithm has no standard error, its moments have none.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
warnings = warning; restoreWarnings = onCleanup(@() warning(warnings)); warning('off','all'); %#ok<NASGU>

for seed = [21 20] % the standard deviation of the second coefficient: 0.20 (its standard error 0.70) and 0.80 (0.32)
    [I,E,b] = data(seed); E.OutputDir = outDir; [~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); E.Dist = [0 0 1]; E.NRep = 512; O.Display = 'off'; R.MXL_d.b0 = b;
    [~,plain] = evalc('MXL(I,R,E,O)'); E.ImportanceSampling = 1; E.Display = 1; E.OutputFilePrefix = 'mxl_is_test'; [text,both] = evalc('MXL(I,R,E,O)'); is = both.IS; E.Display = 0;
    if ~is.success, error('The second estimation failed: %s',is.message); end
    [exact,se] = grid(both.INPUT,E,is.bhat); b = is.bhat; b(4:6) = abs(b(4:6)); has = isfinite(is.std); distance = abs(b-exact)./se; ratio = is.std./se;
    fprintf('exact    %s\n      SE %s\nMXL IS   %s\n      SE %s\n',sprintf('%8.4f',exact),sprintf('%8.4f',se),sprintf('%8.4f',b),sprintf('%8.4f',is.std));
    assert(max(distance) < .15 && all(abs(ratio(has)-1) < .07) && all(has([1:4 6])) && has(5) == (seed == 20),'Estimates up to %.2f SE from the maximum of the likelihood, standard errors %.2f to %.2f of the right ones.',max(distance),min(ratio(has)),max(ratio(has)));
end

assert(max(abs(both.bhat-plain.bhat)) < 1e-8 && max(abs(both.std-plain.std)) < 1e-7,'The second estimation changed the first one.');
assert(is.Settled && all(is.NDraws >= 512) && isfile(is.OutputFile) && contains(is.OutputFile,'IS_mxl_is_test') && ~strcmp(is.OutputFile,both.OutputFile) && ~isfield(is,'INPUT'));
assert(contains(text,'with importance sampling') && contains(text,'Simulation error') && norm(sum(is.jacobian,1)'-is.g) < 1e-8 && abs(is.LL+sum(is.LLdetailed)) < 1e-8);
sheet = readcell(is.OutputFile,'Sheet','Results'); assert(any(cellfun(@(x) isnumeric(x) && isscalar(x) && abs(x-is.std(1)) < 1e-9,sheet(:))),'The results file does not hold the standard errors of the second estimation.');

[I0,E0,b] = data(12); N = E0.NP; rs = RandStream('mt19937ar','Seed',5); person = repelem(randn(rs,N,1),E0.NAlt*E0.NCT); task = repelem(randn(rs,N*E0.NCT,1),E0.NAlt);
gaps = I0; gaps.Y(repelem(rand(rs,N*E0.NCT,1) < .15,E0.NAlt)) = NaN; gaps.Xm = person; gaps.Xs = person.^2; gaps.W = repelem(.5+rand(rs,N,1),E0.NAlt*E0.NCT); bytask = I0; bytask.Xm = task; L = diag(b(4:6)); L(3,2) = .2;
cases = {'covariates, weights, missing answers',gaps,struct(),[b;zeros(4,1)]; 'covariates by choice task, WTP space',bytask,struct('WTP_space',1),[b;zeros(3,1)]; ...
    'correlated, one constant',I0,struct('FullCov',1,'Dist',[0 -1 1]),[b(1:3);L(tril(true(3)))]; 'one mean held',I0,struct('BActive',[1 0 1 1 1 1]),b};
for c = 1:size(cases,1)
    E = E0; E.OutputDir = outDir; o = cases{c,3}; if isfield(o,'FullCov'), E.FullCov = 1; end
    [~,I,R,E,O] = evalc('DataCleanDCE(cases{c,2},E)'); E.Dist = [0 0 1]; for f = fieldnames(o)', E.(f{1}) = o.(f{1}); end, E.NRep = 256; O.Display = 'off'; E.ImportanceSampling = 1; E.ISNRep = 512; name = {'MXL_d','MXL'}; name = name{1+(E.FullCov == 1)}; R.(name).b0 = cases{c,4};
    [~,r] = evalc('MXL(I,R,E,O)'); s = r.IS; assert(s.success,cases{c,1}); E.ImportanceSampling = 0; E.NRep = 4096; R.(name).b0 = s.bhat; O.MaxIter = 0; [~,q] = evalc('MXL(I,R,E,O)');
    fprintf('%s: LL %.3f, with ordinary draws at the same point %.3f\n',cases{c,1},s.LL,q.LL); assert(abs(q.LL-s.LL) < .7,'%s: LL %.3f, with ordinary draws at the same point %.3f.',cases{c,1},s.LL,q.LL);
    if c ~= 1 && c ~= 3, continue, end % the estimation with many draws takes a minute
    O.MaxIter = 200; [~,q] = evalc('MXL(I,R,E,O)'); x = s.bhat; y = q.bhat; if E.FullCov, x = x(1:3); y = y(1:3); else, x(4:6) = abs(x(4:6)); y(4:6) = abs(y(4:6)); end, moved = abs(x-y)./q.std(1:numel(x)); assert(max(moved,[],'omitnan') < .35,'%s: %.2f SE from the estimates with 4096 ordinary draws.',cases{c,1},max(moved,[],'omitnan'));
end

[I,E,b] = data(12); [~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); E.Dist = [0 0 1]; R.MXL_d.b0 = b; E.ImportanceSampling = 1;
for wrong = {{'Dist',[0 3 1]},{'ISNRep',130},{'NLTVariables',1}}
    F = E; F.(wrong{1}{1}) = wrong{1}{2}; if strcmp(wrong{1}{1},'NLTVariables'), F.NLTType = 1; end
    id = 'none'; try, evalc('MXL(I,R,F,O)'); catch e, id = e.identifier; end, assert(strcmp(id,'MXL:ISSpecification'),'%s: the error is %s.',wrong{1}{1},id);
end

d = hybrid_prepare('HMXL',arguments_(both.INPUT,both.EstimOpt,both.IS.bhat)); p = hybrid_parameters(d,both.IS.bhat); N = both.EstimOpt.NP; x = both.IS.bhat; streams = cell(10,1);
for k = 1:10, streams{k} = RandStream('Threefry','Seed',3); streams{k}.Substream = k; end, start = randn(streams{1},3,64,N);
[last,fit] = hybrid_is_chains(d,p,1:N,start,[],240,streams); [~,again] = hybrid_is_chains(d,p,1:N,last,fit,90,streams); [lp,B] = onGrid(both.INPUT,both.EstimOpt);
q = exp(lp-max(lp,[],1)-sum(((B-x(1:3)')./x(4:6)').^2,2)/2); q = q./sum(q,1); eta = (B-x(1:3)')./x(4:6)'; M = (eta'*q); worst = [0 0];
for n = 1:N
    V = (eta.*q(:,n))'*eta-M(:,n)*M(:,n)'; s = sqrt(diag(V)); worst = max(worst,[max(abs(fit.mean(:,n)-M(:,n))./s),max(abs(again.cov(:,:,n)-V)./(s*s'),[],'all')]);
end
fprintf('chains: means within %.2f standard deviations of those of the grid, covariance matrices within %.2f\n',worst); assert(worst(1) < .15 && worst(2) < .3);

[I,E,b] = data(20); N = E.NP; rs = RandStream('mt19937ar','Seed',8); I.Xm = repelem(randn(rs,N,1),E.NAlt*E.NCT); I.W = repelem(.5+rand(rs,N,1),E.NAlt*E.NCT); E.FullCov = 1; E.OutputDir = outDir; [~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
E.Dist = [0 0 1]; E.NRep = 512; O.Display = 'off'; E.ImportanceSampling = 1; G = diag(b(4:6)); G(2,1) = .2; G(3,1) = -.3; R.MXL.b0 = [b(1:3);G(tril(true(3)));.1;.1;.1]; [~,r] = evalc('MXL(I,R,E,O)'); s = r.IS;
[g,H] = gridCorrelated(r.INPUT,r.EstimOpt,s.bhat); se = sqrt(diag(inv(H))); step = abs(H\g)./se; ratio = s.std./se;
fprintf('correlated, on the grid: a Newton step would move the estimates by up to %.3f SE; standard errors %.3f to %.3f of the right ones, %d sets of draws\n',max(step([1:3 10:12])),min(ratio),max(ratio),s.HessianSets);
assert(s.success && s.Settled && max(step([1:3 10:12])) < .15 && isempty(s.Weak.Curvature) && all(abs(ratio-1) < .05),'Correlated coefficients: %.2f SE from the maximum, standard errors %.2f to %.2f of the right ones.',max(step([1:3 10:12])),min(ratio),max(ratio));

low = tril(true(3)); G = zeros(3); G(low) = s.bhat(4:9); T = hybrid_relative_factor(G,true(6,1)); e = 4:9; o = [1:3 10:12]; H = s.ObservedHessian; A = T'*(H(e,e)-H(e,o)/H(o,o)*H(o,e))*T; [Q,c] = eig((A+A')/2,'vector'); up = T'\Q(:,1);
fit = s; fit.hess = H; fit.SimulationError = struct('Largest',0,'Median',0,'LargestSE',0); errors = cell(1,8); for k = 1:8, errors{k} = zeros(12); errors{k}(e,e) = .1*(-1)^k*(up*up'); end
for curvature = [-.02 -.2] % the simulation error alone makes 0.027 on average
    bad = H; bad(e,e) = bad(e,e)+(curvature-c(1))*(up*up'); [raised,weak] = hybrid_weak_directions(s.bhat,bad,true(12,1),true(3,1),errors,ones(1,8)/8); weak.Share = s.Weak.Share; fit.hess = raised; fit.ObservedHessian = bad; fit.Weak = weak;
    [~,a,F] = evalc('importance_results(fit,r.EstimOpt,r.INPUT.W,''MXL'',[],s.bhat)'); assert(isequal(a.ObservedHessian,bad)); held = inv(bad); d = [-(H(o,o)\H(o,e))*(T*Q(:,1));T*Q(:,1)]; d = d([1:3 7:12 4:6]); held = sqrt(diag(held-d*d'/curvature)); has = isfinite(a.std); [V,C] = sdtri(s.bhat(e),a.ihess(e,e),F); [v,~] = importance_weak(V,C,a,F);
    fprintf('a curvature of %.2f: %d directions raised, %d of 12 parameters have standard errors, %.3f to %.3f of those with this direction held\n',curvature,numel(weak.Curvature),nnz(has),min([1;a.std(has)./held(has)]),max([1;a.std(has)./held(has)]));
    if curvature == -.02, assert(isscalar(weak.Curvature) && abs(weak.Curvature+.02) < 1e-6 && any(has) && ~all(has) && all(abs(a.std(has)./held(has)-1.027) < .028) && any(isnan(v(:,2)))); else, assert(isempty(weak.Curvature) && isequal(raised,bad) && ~any(has) && all(isnan(v(:,2)))); end
end
fit.hess = H; fit.Weak = struct('Directions',d,'Curvature',0,'Share',-1); warning('on','MXL:ISNoStandardErrors'); lastwarn(''); [~,a,~,~,rows] = evalc('importance_results(fit,r.EstimOpt,r.INPUT.W,''MXL'',[],s.bhat)'); [~,id] = lastwarn; warning('off','all'); % as if every parameter depended on it
assert(all(isnan(a.std)) && strcmp(id,'MXL:ISNoStandardErrors') && contains(rows{strcmp(rows(:,1),'Simulation error'),2},'no parameter has a standard error') && isnan(a.diagnostics.Simulator.MaxSimulationSE),'No standard errors at all: the output does not say so.');

[I,E,b] = correlated(); fits = {}; starts = {b,[zeros(4,1);1;0;0;0;1;0;0;1;0;1]};
for k = 1:2
    E.OutputDir = outDir; [~,I1,R,E1,O] = evalc('DataCleanDCE(I,E)'); E1.Dist = [0 0 0 1]; E1.WTP_space = 1; E1.NRep = 512; O.Display = 'off'; E1.ImportanceSampling = 1; E1.ISSeed = k; R.MXL.b0 = starts{k};
    [~,r] = evalc('MXL(I1,R,E1,O)'); assert(r.IS.success && r.IS.Settled,'Correlated coefficients: the estimates are not final.'); fits{k} = r.IS; %#ok<AGROW>
end
se = fits{1}.std(1:4); moved = max(abs(fits{1}.bhat(1:4)-fits{2}.bhat(1:4))./se); sd = [fits{1}.DetailsV(:,1),fits{2}.DetailsV(:,1)]; ratio = fits{2}.std(1:4)./se;
fprintf('correlated, other draws and another start: LL %.3f and %.3f, means moved by up to %.2f SE, standard deviations by up to %.1f%%, SE ratio %.2f to %.2f\n',fits{1}.LL,fits{2}.LL,moved,100*max(abs(sd(:,2)./sd(:,1)-1)),min(ratio),max(ratio));
assert(abs(fits{1}.LL-fits{2}.LL) < 1 && moved < .3 && max(abs(sd(:,2)./sd(:,1)-1)) < .12 && all(abs(ratio-1) < .25));

[I,E] = constantCost(); E.OutputDir = outDir; [~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); E.Dist = [0 1]; E.NRep = 256; O.Display = 'off'; E.ImportanceSampling = 1; E.ISNRep = 512; E.EffectiveMoments = 1; E.NSdSim = 500; R.MXL.b0 = [-.6;0;1.5;0;.3]; [~,r] = evalc('MXL(I,R,E,O)'); s = r.IS;
none = [isnan(s.DetailsA_underlying(2,3)),isnan(s.DetailsV_underlying(2,3))]; fprintf('a cost coefficient that does not vary: %d weak directions; standard deviation of the logarithm %.3f (SE %.3f), moments %.3f (%.3f) and %.3f (%.3f)\n',numel(s.Weak.Curvature),s.DetailsV_underlying(2,[1 3]),s.DetailsA(2,[1 3]),s.DetailsV(2,[1 3]));
assert(s.success && all(isfinite([s.DetailsA(:,1);s.DetailsV(:,1);s.DetailsA(1,3);s.DetailsV(1,3)])) && isnan(s.DetailsA(2,3)) == any(none) && isnan(s.DetailsV(2,3)) == any(none) && isnan(s.DistStats_Std(2,3)) == any(none),'The moments of a lognormal coefficient have standard errors that its parameters do not have.');
fprintf('test_mxl_is_respondent passed\n');
end

function [INPUT,E] = constantCost()
% A status quo constant that varies and a cost coefficient that does not, 100 respondents with 8 choice tasks
rs = RandStream('mt19937ar','Seed',2); N = 100; T = 8; A = 3; X = zeros(A*T,2,N); Y = zeros(A*T,N); cost = [.25 .5 1 1.5 2 3];
for n = 1:N
    beta = [-.6;0]+[1.5;0].*randn(rs,2,1); beta(2) = exp(beta(2));
    for t = 1:T, r = (t-1)*A+(1:A); x = zeros(A,2); x(1,1) = 1; x(2:3,2) = -cost(randi(rs,6,2,1)); [~,j] = max(x*beta-log(-log(rand(rs,A,1)))); Y(r(j),n) = 1; X(r,:,n) = x; end
end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),[],2)); E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','mxl_is_cost','FullCov',1);
end

function [INPUT,E,b] = correlated()
% Three attributes with normal WTP and a lognormal scale, all correlated: 200 respondents, 10 choice tasks
rs = RandStream('mt19937ar','Seed',31); N = 200; T = 10; A = 3; mu = [-.8;.8;.5;.2]; C = [1 -.4 .2 .5;-.4 1 .3 -.2;.2 .3 1 .1;.5 -.2 .1 1]; G = diag([1.5;1.2;.9;1.3])*chol(C,'lower'); b = [mu;G(tril(true(4)))]; X = zeros(A*T,4,N); Y = zeros(A*T,N); cost = [.25 .5 1 1.5 2 3];
for n = 1:N
    beta = mu+G*randn(rs,4,1);
    for t = 1:T
        r = (t-1)*A+(1:A); x = zeros(A,4); x(1:2,1:3) = randi(rs,[0 2],2,3)/2; x(1:2,4) = -cost(randi(rs,6,2,1)); [~,j] = max(exp(beta(4))*(x*[beta(1:3);1])-log(-log(rand(rs,A,1)))); Y(r(j),n) = 1; X(r,:,n) = x;
    end
end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),[],4)); E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','mxl_is_corr','FullCov',1);
end

function a = arguments_(I,E,b)
% The data as MXL/mxl_importance.m gives them to the code of the hybrid models
none = zeros(E.NP,0); E.NRep = 64; E.NLatent = 0; E.NVarStr = 0; E.ScaleLV = 0; E.MeaSpecMatrix = zeros(1,0); E.MeaMatrix = zeros(0,0); E.MeaExpMatrix = zeros(1,0); E.NVarMeaExp = 0; E.MissingIndMea = none;
a = {I.YY,I.XXa,I.XXm,I.Xs,none,none,none,randn(3,64*E.NP),E,b};
end

function [INPUT,E,b] = data(seed)
% Two attributes and a cost, 3 alternatives, 150 respondents with 8 choice tasks; the second attribute has a small standard deviation
rs = RandStream('mt19937ar','Seed',seed); N = 150; T = 8; A = 3; b = [-.6;.8;0;1.5;.45;.9]; X = zeros(A*T,3,N); Y = zeros(A*T,N); cost = [.25 .5 1 1.5 2 3];
for n = 1:N
    beta = b(1:3)+b(4:6).*randn(rs,3,1); beta(3) = exp(beta(3));
    for t = 1:T
        r = (t-1)*A+(1:A); x = zeros(A,3); x(1,1) = 1; x(2:3,2) = randi(rs,[0 2],2,1)/2; x(2:3,3) = -cost(randi(rs,6,2,1)); [~,j] = max(x*beta-log(-log(rand(rs,A,1)))); Y(r(j),n) = 1; X(r,:,n) = x;
    end
end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),[],3)); E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','mxl_is','FullCov',0,'NamesA',{{'Status quo';'Attribute';'-Cost'}});
end

function [b,se] = grid(I,E,b)
% Maximum of the likelihood without simulation: the choice probabilities of every respondent on a grid of coefficient values, whose weights
% depend on the parameters
[lp,B] = onGrid(I,E); P = exp(lp-max(lp,[],1)); W = I.W; o = optimoptions('fminunc','Display','off','OptimalityTolerance',1e-9,'StepTolerance',1e-10,'FiniteDifferenceType','central'); b(4:6) = abs(b(4:6)); b = fminunc(@f,b,o); b(4:6) = abs(b(4:6)); H = zeros(6); h = 1e-3;
for i = 1:6, for j = i:6, u = zeros(6,1); w = u; u(i) = h; w(j) = h; H(i,j) = (f(b+u+w)-f(b+u-w)-f(b-u+w)+f(b-u-w))/(4*h^2); H(j,i) = H(i,j); end, end
se = sqrt(diag(inv(H)));
    function y = f(x)
        z = (B-x(1:3)')./x(4:6)'; q = exp(-sum(z.^2,2)/2); y = -W'*log(q'*P/sum(q))';
    end
end

function [g,H] = gridCorrelated(I,E,b)
% Gradient and Hessian of the log-likelihood (times -1 for the Hessian) without simulation, for three correlated coefficients with one covariate of the means, in the
% elements of the covariance factor. The Hessian is that in the elements of the covariance matrix, from differences of the scores.
[lp,B] = onGrid(I,E); P = exp(lp-max(lp,[],1)); x = I.XXm(1,:); low = tril(true(3)); [r,c] = find(low); G = zeros(3); G(low) = b(4:9); S = G*G'; t = [b(1:3);S(low);b(10:12)]; H = zeros(12); h = 1e-4;
g = score(t); for k = 1:12, u = zeros(12,1); u(k) = h; H(:,k) = -(score(t+u)-score(t-u))/(2*h); end
J = eye(12); for k = 1:6, D = zeros(3); D(r(k),c(k)) = 1; D = D*G'+G*D'; J(4:9,3+k) = D(low); end, g = J'*g; H = J'*(H+H')/2*J;
    function y = score(t)
        V = zeros(3); V(low) = t(4:9); V = V+tril(V,-1)'; y = zeros(12,1);
        for n = 1:E.NP
            z = B-(t(1:3)+t(10:12)*x(n))'; q = P(:,n).*exp(-sum((z/V).*z,2)/2); q = q/sum(q); m = V\(z'*q); A = V\((z.*q)'*z)/V-inv(V); A = A.*(2-eye(3))/2; y = y+I.W(n)*[m;A(low);m*x(n)];
        end
    end
end

function [lp,B] = onGrid(I,E)
% Log-likelihood of the choices of every respondent (columns) at every point of the grid (rows of B: the coefficients, the last one in logs)
v = {linspace(-8,7,36),linspace(-4,6,81),linspace(-4.5,4.5,36)}; [a,c,d] = ndgrid(v{:}); B = [a(:),c(:),d(:)]; C = [B(:,1:2),exp(B(:,3))]'; N = E.NP; lp = zeros(size(B,1),N);
for n = 1:N, V = reshape(I.XXa(:,:,n)*C,E.NAlt,E.NCT,[]); V = V-max(V,[],1); y = reshape(I.YY(:,n),E.NAlt,E.NCT) == 1; lp(:,n) = sum(sum(V.*y,1)-log(sum(exp(V),1)),2); end
end

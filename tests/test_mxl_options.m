function test_mxl_options(parts)
% Options of MXL on small simulated data (CPU), against finite differences, the delta method or
% the same model estimated in another way.
% 'hessian'     the analytical Hessian (HessEstFix = 4, ApproxHess = 0) equals the differences of
%               the gradient with FullCov 0 and 1, and parameters with BActive = 0 stay with
%               trust-region and this Hessian. Before, FullCov = 0 had the derivatives of another
%               model (mean + sd^2*draw): SE of the standard deviations divided by 2*sd.
% 'optimizer'   NumGrad = 1, ConstVarActive = 1 and L-BFGS with HessEstFix = 0 give the
%               standard errors of the observed Hessian. Before, the difference of a numerical
%               gradient (noise, usually no standard errors), the quasi-Newton approximation of
%               fmincon, and an error after the estimation with L-BFGS.
% 'trust'       a parameter with BActive = 0 stays with trust-region and the built-in Hessian (it moved).
% 'weights'     HessEstFix = 1 with weights and a numerical gradient (NumGrad = 1, Dist 7). Before,
%               weighted twice and differenced against unweighted values.
% 'scores'      Results.jacobian and RobustStd = 1 where MXL has no analytical gradient (Dist 3 and
%               6, ExpB). Before, wrong scores and standard errors, or an error after the estimation.
% 'derivatives' HessEstFix = 4 and 5 with NumGrad = 1 and FullCov = 1, transformed variables or ExpB.
%               Before, an error after the estimation, or half the standard errors with ExpB.
% 'moments'     EffectiveMoments = 1 with covariates of means: standard errors of their effects near
%               the delta method. Before, without the uncertainty of the effect itself, and NaN for
%               the lognormal coefficients with two covariates. Also the standard errors of the mean and the
%               standard deviation of a lognormal coefficient against 200000 draws of the parameters: they
%               contained the error of the NSdSim simulated coefficients.
% 'scale'       gradient with Xs that differ between the alternatives of a task, for Dist 4 and 9 and
%               transformed variables. Before, it used the Xs of the first alternative.
% 'limit'       EstimOpt.MaxAbsB: an error if a starting value exceeds it and a warning if the
%               optimizer stops there. Before, a log-likelihood of -1e50 was returned as a result.
% 'positive'    starting values of Dist 3, 4 and 9-17 from negative MNL coefficients (were complex).
% 'lognormal'   starting values of a lognormal coefficient that is large in the MNL (a cost in small units): its
%               standard deviation starts at 1, the effects of Xm are divided by it. Before, both started in the
%               units of the coefficient (a standard deviation of 30 for the logarithm), and MXL ended 85 to 123
%               log-likelihood points below the maximum.
% 'fullcov'     FullCov = 1 with Dist = 4 starts from the solution of MXL_d (its standard deviations
%               were squared).
% 'noresults'   MXL without earlier results, also with BActive, ConstVarActive and ExpB.
% 'zeros'       zeros in one of two Box-Cox attributes are shifted.
% 'checks'      invalid Dist, Triang, NLTVariables, ExpB, HessEstFix and ConstVarActive stop with an
%               error before the estimation; WTP_matrix as a column or empty.
% 'undefined'   RealMin = 1 gives no value to an undefined probability.
% 'toolbox'     the likelihood without the Parallel Computing Toolbox on the path.
% 'logarithm'   Scores = 1 with a Box-Cox parameter of 0.
% 'refit'       fixed importance sampling after unscrambled Sobol draws (Draws = 5), whose common
%               points gave a wrong optimum or an error of the optimizer.
% 'expb'        ExpB: the tables show the parameters of the model, not their logarithms.
% 'backup'      a matrix in the global B_backup, as GWMNL leaves it, is not taken for starting values.
% 'files'       names of the results files (MXL_d, MXL, _spike, _IS); a second run with another algorithm continues from the first
%               one and replaces its file, one with more draws keeps it.
% 'arguments'   the call with three arguments, MXL(INPUT,EstimOpt,OptimOpt).
% 'zero'        an attribute that is 0 everywhere has no standard errors, the others keep theirs, also with
%               another parameter held at 0 (none had).
if nargin < 1, parts = {'hessian','optimizer','trust','weights','scores','derivatives','moments','scale','limit','positive','lognormal','fullcov','noresults','zeros','checks','undefined','toolbox','logarithm','refit','expb','backup','files','arguments','zero'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts), feval(['part_' p{1}]); end
end

function part_hessian()
D = choices(1,80);
for full = 0:1
    b = [.9;.7;-.4;1.2;.3;.6]; if full, b = [.9;.7;-.4;1.2;.2;-.1;.3;.15;.6]; end
    F = struct('Dist',[0 0 0],'FullCov',full,'MaxIter',0); F.HessEstFix = 5; a = estimate(D,F,b); F.HessEstFix = 4; c = estimate(D,F,b); F.ApproxHess = 0; d = estimate(D,F,b);
    gap = [max(abs(c.hess-a.hess),[],'all')/max(abs(a.hess),[],'all'),max(abs(d.g-a.g))/max(abs(a.g))];
    assert(gap(1) < 1e-6 && gap(2) < 1e-10,'FullCov %d: analytical Hessian differs from the differences of the gradient by %.2g, gradient with ApproxHess = 0 by %.2g.',full,gap(1),gap(2));
    F = struct('Dist',[0 0 0],'FullCov',full,'ApproxHess',0,'Algorithm','trust-region','Hessian','user-supplied'); F.BActive = ones(1,numel(b)); F.BActive(end) = 0;
    r = estimate(D,F,b);
    assert(r.bhat(end) == b(end) && r.exitf > 0,'FullCov %d, trust-region with the analytical Hessian: the parameter held at %.4f moved to %.4f.',full,b(end),r.bhat(end));
    fprintf('MXL_ANALYTICAL_HESSIAN_PASS FullCov %d: Hessian %.1e, gradient %.1e\n',full,gap);
end
end

function part_optimizer()
D = choices(2,120); F = struct('Dist',[0 0 1],'HessEstFix',5); a = estimate(D,F);
[c,text] = estimate(D,struct('Dist',[0 0 1],'HessEstFix',0,'NumGrad',1),a.bhat); gap = se(c,a);
assert(gap < 5e-3 && c.EstimOpt.HessEstFix == 3 && contains(text,'HessEstFix from 0 to 3'),'MXL, NumGrad = 1: SE differ by %.2g from those of the analytical gradient.',gap);
F.BActive = [1 1 1 1 0 1]; b = [a.bhat(1:4);.4;a.bhat(6)]; h = estimate(D,F,b); F.HessEstFix = 0; F.ConstVarActive = 1; k = estimate(D,F,b); gap(2) = se(k,h);
assert(k.bhat(5) == .4 && abs(k.LL-h.LL) < 1e-4 && gap(2) < 5e-3 && k.EstimOpt.HessEstFix == 5,'MXL, ConstVarActive = 1: held parameter %.4f, LL %.4f instead of %.4f, SE differ by %.2g.',k.bhat(5),k.LL,h.LL,gap(2));
F = struct('Dist',[0 0 1],'HessEstFix',0,'HessianApproximation','lbfgs'); c = estimate(D,F,a.bhat); gap(3) = se(c,a); assert(gap(3) < 5e-3 && c.EstimOpt.HessEstFix == 5,'MXL, L-BFGS: SE differ by %.2g.',gap(3));
fprintf('MXL_OPTIMIZER_HESSIAN_PASS SE differ by %.1e with NumGrad = 1, %.1e with ConstVarActive = 1, %.1e with L-BFGS\n',gap);
end

function part_trust()
D = choices(2,120); b = [.9;.7;-.8;1.2;.7;.6]; F = struct('Dist',[0 0 0],'HessEstFix',5,'BActive',[1 1 1 1 0 1]); F.Algorithm = 'trust-region'; c = estimate(D,F,b); F = rmfield(F,'Algorithm'); b(1:6 ~= 5) = c.bhat(1:6 ~= 5); a = estimate(D,F,b);
assert(a.bhat(5) == .7 && c.bhat(5) == .7 && abs(c.LL-a.LL) < 1e-3,'MXL, trust-region: the parameter held at 0.7 ended at %.4f, LL %.4f, with quasi-newton %.4f.',c.bhat(5),c.LL,a.LL);
fprintf('MXL_TRUST_REGION_HELD_PASS LL %.4f and %.4f\n',a.LL,c.LL);
end

function part_weights()
D = weighted(3);
checkScores(D,struct('Dist',[0 0 1],'NumGrad',1,'HessEstFix',1));
checkScores(D,struct('Dist',[0 0 7],'HessEstFix',1));
end

function part_scores()
D = weighted(3);
checkScores(D,struct('Dist',[0 0 3],'RobustStd',1));
checkScores(D,struct('Dist',[6 0 0],'RobustStd',1));
checkScores(D,struct('Dist',[0 0 0],'ExpB',[0 0 0 1 1 1],'RobustStd',1));
end

function D = weighted(seed)
D = choices(seed,100); D.W = repelem(.4+1.2*mod((1:100)',4)/3,18);
end

function checkScores(D,F)
% Results.jacobian against central differences of the likelihood, standard errors against its products
% (weights squared in the robust covariance matrix, once in the BHHH matrix).
F.Drawskeep = 1; r = estimate(D,F); f = likelihood(r); J = zeros(100,numel(r.bhat));
for k = 1:numel(r.bhat), e = zeros(size(r.bhat)); e(k) = 1e-5*max(1,abs(r.bhat(k))); J(:,k) = r.INPUT.W.*(f(r.bhat+e)-f(r.bhat-e))/(2*e(k)); end
name = sprintf('Dist %s, ExpB %d, HessEstFix %d',mat2str(F.Dist),isfield(F,'ExpB'),r.EstimOpt.HessEstFix); differ = NaN;
assert(isequal(size(r.jacobian),size(J)),'MXL, %s: %d scores for %d parameters.',name,size(r.jacobian,2),numel(r.bhat));
gap = max(abs(r.jacobian-J),[],'all')/max(abs(J),[],'all');
k = isfinite(r.std); % none with Dist 6 and 7 in this sample; not for the logarithm of a standard deviation that has gone to 0 (ExpB)
if any(k)
    G = J(:,k); if isfield(F,'RobustStd'), H = inv(r.hess); want = sqrt(diag(H*(G'*G)*H)); else, want = sqrt(diag(inv(G'*(G./r.INPUT.W)))); end, differ = max(abs(r.std(k)./want-1));
end
assert(gap < 1e-4 && (differ < 1e-2 || any(ismember(F.Dist,[6 7]))),'MXL, %s: scores differ by %.2g from finite differences, standard errors by %.2g.',name,gap,differ);
fprintf('MXL_SCORES_PASS %s: scores %.1e, standard errors %.1e\n',name,gap,differ);
end

function part_derivatives()
D = choices(2,100);
for h = [4 5]
    F = struct('Dist',[0 0 0],'FullCov',1,'HessEstFix',h); a = estimate(D,F); F.NumGrad = 1; c = estimate(D,F,a.bhat); gap = se(c,a);
    assert(gap < 1e-3,'MXL, FullCov = 1, NumGrad = 1, HessEstFix = %d: SE differ by %.2g.',h,gap);
end
P = D; P.Xa(:,1) = abs(P.Xa(:,1))+.5; F = struct('Dist',[0 0 0],'HessEstFix',5,'NLTVariables',1,'NLTType',1); a = estimate(P,F); F.NumGrad = 1; c = estimate(P,F,a.bhat); gap(2) = se(c,a);
assert(gap(2) < 1e-3,'MXL, transformed variable, NumGrad = 1, HessEstFix = 5: SE differ by %.2g.',gap(2));
D = choices(4,200); F = struct('Dist',[0 0 0],'ExpB',[0 0 0 1 1 1],'HessEstFix',3); a = estimate(D,F,[.9;.7;-.8;-.3;-.4;-.5]); F.HessEstFix = 4; [c,text] = estimate(D,F,[.9;.7;-.8;-.3;-.4;-.5]); gap(3) = se(c,a);
assert(gap(3) < .03 && c.EstimOpt.HessEstFix == 5 && contains(text,'HessEstFix from 4 to 5'),'MXL, ExpB with HessEstFix = 4: SE differ by %.2g from the numerical Hessian.',gap(3));
fprintf('MXL_DERIVATIVES_PASS SE differ by %.1e (FullCov = 1), %.1e (transformed variable), %.1e (ExpB)\n',gap);
end

function part_moments()
s = RandStream('mt19937ar','Seed',8); D = choices(4,200); z = randn(s,200,2); D.Xm = repelem(z,18,1);
for full = 0:1, for n = 1:2
    I = D; I.Xm = D.Xm(:,1:n); r = estimate(I,struct('Dist',[0 0 1],'FullCov',full,'EffectiveMoments',1,'NSdSim',400,'HessEstFix',5)); K = 3; q = K+K*(1+full*(K-1)/2);
    u = @(b,m) lognormalEffect(b,m,full); worst = [Inf -Inf];
    for m = 1:n
        g = zeros(1,numel(r.bhat)); for k = 1:numel(r.bhat), e = zeros(numel(r.bhat),1); e(k) = 1e-5; g(k) = (u(r.bhat+e,m)-u(r.bhat-e,m))/2e-5; end
        want = [u(r.bhat,m),sqrt(g*r.ihess*g')]; got = r.DetailsM(3,[4*m-3,4*m-1]); ratio = got(2)/want(2); worst = [min(worst(1),ratio),max(worst(2),ratio)];
        assert(abs(got(1)-want(1)) < 1e-8 && ratio > .75 && ratio < 1.4,'MXL, EffectiveMoments, FullCov %d, covariate %d of %d: effect %.4f (SE %.4f), delta method %.4f (%.4f).',full,m,n,got(1),got(2),want(1),want(2));
        assert(isequal(r.DetailsM(1:2,4*m-3),r.bhat(q+(m-1)*K+(1:2))),'MXL, EffectiveMoments: effects on normal coefficients.');
    end
    assert(all(isfinite(r.DetailsA(:,[1 3 4])),'all') && all(isfinite(r.DetailsV(:,[1 3 4])),'all'),'MXL, EffectiveMoments, FullCov %d, %d covariate(s): moments of the lognormal coefficient missing.',full,n);
    fprintf('MXL_EFFECTIVE_MOMENTS_PASS FullCov %d, %d covariate(s): SE %.2f to %.2f of the delta method\n',full,n,worst);
end, end
D = choices(12,400,1.5); [row,~] = find(tril(ones(3)));
for full = 0:1
    F = struct('Dist',[0 0 1],'FullCov',full,'EffectiveMoments',1,'NSdSim',400,'HessEstFix',5); r = estimate(D,F);
    k = 6; if full, k = 3+find(row' == 3); end % standard deviation, or row of the Cholesky factor, of the lognormal coefficient
    B = r.bhat'+randn(s,2e5,numel(r.bhat))*chol(r.ihess); v = sum(B(:,k).^2,2); M = exp(B(:,3)+v/2);
    ratio = [r.DetailsA(3,3),r.DetailsV(3,3)]./[std(M),std(M.*sqrt(exp(v)-1))];
    assert(all(abs(ratio-1) < .15),'MXL, EffectiveMoments, FullCov %d: SE of the mean and of the standard deviation of the lognormal coefficient %.2f and %.2f times the right ones.',full,ratio(1),ratio(2));
    F.BActive = ones(1,numel(r.bhat)); F.BActive([3 k]) = 0; h = estimate(D,F,r.bhat);
    assert(all(isnan([h.DetailsA(3,3:4),h.DetailsV(3,3:4)])),'MXL, EffectiveMoments, FullCov %d: standard errors of a lognormal coefficient that is held.',full);
    fprintf('MXL_LOGNORMAL_MOMENTS_PASS FullCov %d: SE of the mean and of the standard deviation %.2f and %.2f times the right ones\n',full,ratio);
end
end

function v = lognormalEffect(b,m,full)
% Effect of covariate m on the mean of the lognormal third coefficient.
if full, L = zeros(3); L(tril(true(3))) = b(4:9); s2 = sum(L(3,:).^2); c = b(9+3*(m-1)+3); else, s2 = b(6)^2; c = b(6+3*(m-1)+3); end
v = exp(b(3)+c+s2/2)-exp(b(3)+s2/2);
end

function part_scale()
s = RandStream('mt19937ar','Seed',9); worst = 0; count = 0;
for missing = 0:1, for full = 0:1
    D = choices(5,30); n = numel(D.Y); D.Xs = [randn(s,n,1),repelem(randn(s,n/3,1),3)]/3; D.Xa(:,1) = abs(D.Xa(:,1))+.2;
    if missing, D.MissingInd = zeros(n,1); t = reshape(1:n,3,[]); D.MissingInd(t(:,2:7:end)) = 1; for k = 4:7:n/3, j = find(D.Y(t(:,k)) == 0,1); D.MissingInd(t(j,k)) = 1; end, end
    for c = {struct('Dist',[4 0 0]),struct('Dist',[9 0 1],'WTP_space',1),struct('Dist',[0 0 1],'NLTVariables',1,'NLTType',1),struct('Dist',[0 0 1],'NLTVariables',1,'NLTType',2,'WTP_space',1,'Xm',1),struct('Dist',[0 0 0],'NLTVariables',1,'NLTType',2,'Xm',1)}
        F = c{1}; I = D; nm = 0; if isfield(F,'Xm'), I.Xm = repelem(randn(s,n/3,1),3); F = rmfield(F,'Xm'); nm = 1; end
        F.FullCov = full; F.MaxIter = 0; F.Drawskeep = 1; F.HessEstFix = 1; m = [.3;.5;-.4]; if F.Dist(1) == 9, m(1) = -1; end
        v = [.5;.6;.4]; if full, v = [.5;.1;-.1;.6;.2;.4]; end, b = [m;v;.1*ones(3*nm,1);.4;-.3;.8*ones(isfield(F,'NLTType'),1)];
        r = estimate(I,F,b); f = likelihood(r); [~,g] = f(b); J = zeros(size(g));
        for k = 1:numel(b), e = zeros(size(b)); e(k) = 1e-5; J(:,k) = (f(b+e)-f(b-e))/2e-5; end
        gap = max(abs(g-J),[],'all')/max(1,max(abs(J),[],'all')); worst = max(worst,gap); count = count+1; [~,k] = max(max(abs(g-J),[],1));
        assert(gap < 1e-6,'MXL, Xs by alternative, Dist %s, %d transformed, FullCov %d, missing %d, Xm %d: gradient of parameter %d is %.6g, finite differences %.6g.',mat2str(F.Dist),isfield(F,'NLTType'),full,missing,nm,k,sum(g(:,k)),sum(J(:,k)));
    end
end, end
fprintf('MXL_SCALE_GRADIENT_PASS %d cases: %.1e\n',count,worst);
end

function part_limit()
global MXL_OPT_STATE %#ok<GVMIS>
D = choices(6,100); D.Xa(:,1) = D.Xa(:,1)/1500; F = struct('Dist',[0 0 0]); % coefficient of attribute 1 about 1500
for k = [0 2]
    G = F; G.RealMin = k; err = MException('a:b',''); try, estimate(D,G,[2000;.6;-.4;900;.5;.5]); catch err, end
    assert(strcmp(err.identifier,'MXL:NonFiniteStart') && contains(err.message,'MaxAbsB'),'MXL, starting value above MaxAbsB, RealMin = %d: "%s".',k,err.message);
end
MXL_OPT_STATE = struct('eval_count',1e6,'warning_count',10); b = [700;.6;-.4;500;.5;.5]; [r,text] = estimate(D,F,b); count = MXL_OPT_STATE.eval_count; F.MaxAbsB = 1e6; [c,free] = estimate(D,F,b);
assert(r.RejectedEvaluations > 0 && all(abs(r.bhat) <= 1000) && contains(text,'stopped at the limit EstimOpt.MaxAbsB = 1000'),'MXL, stopped at MaxAbsB: LL %.4f, exit flag %d, %d rejected points, no warning.',r.LL,r.exitf,r.RejectedEvaluations);
assert(count < 1e6,'MXL: the counters of diagnostic messages of an earlier model were kept.');
assert(c.LL > r.LL && max(abs(c.bhat)) > 1000 && c.RejectedEvaluations == 0 && ~contains(free,'do not treat'),'MXL, MaxAbsB = 1e6: LL %.4f (%.4f with the limit).',c.LL,r.LL);
trial_points('begin','GMXL',optimoptions('fminunc')); for f = [5 NaN 5 5], trial_points('check','GMXL',f,0,f,0); end % the last two for the Hessian
text = evalc('q = trial_points(''finish'',''GMXL'',struct(''g'',0,''output'',struct(''funcCount'',2)),5);'); assert(contains(text,'do not treat this solution as converged'),'trial_points: no warning about a rejected last step.');
fprintf('MXL_PARAMETER_LIMIT_PASS LL %.4f at the limit, %.4f without it\n',r.LL,c.LL);
end

function part_positive()
D = choices(10,100); D.Xa(:,1) = -D.Xa(:,1); % negative MNL coefficient of attribute 1
for full = 0:1, for d = [3 4 9 12]
    [r,text] = estimate(D,struct('Dist',[d 0 0],'FullCov',full,'MaxIter',1,'HessEstFix',1));
    assert(isreal(r.b0_old) && all(isfinite(r.b0_old)) && contains(text,'arbitrary starting values'),'MXL, Dist %d with a negative MNL coefficient, FullCov %d: starting values %s.',d,full,mat2str(r.b0_old',3));
end, end
fprintf('MXL_POSITIVE_START_PASS\n');
end

function part_lognormal()
D = choices(2,100); s = RandStream('mt19937ar','Seed',4); x = repelem(40+15*(rand(s,100,1) > .5),18); LL = zeros(2);
for space = 0:1, for j = 1:2
    I = D; I.Xa(:,3) = I.Xa(:,3)/30^(j-1); r = estimate(I,struct('Dist',[0 0 1],'WTP_space',space,'HessEstFix',1)); LL(space+1,j) = r.LL; I.Xm = x; % j = 2: the coefficient of the cost is 30 times as large
    for full = 0:1
        [r,~,R] = estimate(I,struct('Dist',[0 0 1],'FullCov',full,'WTP_space',space,'HessEstFix',1,'MaxIter',0)); a = r.b0_old; b = R.MNL.bhat; v = b(3)+b(6)*mean(x); want = [log(b(3));b(6)]; big = v > 1 && abs(b(6))*std(x) > 1; if big, want = [log(v)-b(6)/v*mean(x);b(6)/v]; end
        assert(big == (j == 2) && max(abs(a([3 end])-want)) < 1e-10 && (full || a(6) == 1),'MXL, lognormal cost with an MNL coefficient of %.3g, FullCov %d, WTP_space %d: starting values %s.',v,full,space,mat2str(a',3));
    end
end, end
assert(max(abs(LL(:,1)-LL(:,2))) < .5,'MXL with a lognormal cost: LL %s (rows: preference and WTP-space; columns: two units of the cost).',mat2str(LL,7));
fprintf('MXL_LOGNORMAL_START_PASS LL %s\n',mat2str(LL,7));
end

function part_fullcov()
D = choices(10,100); [a,~,R] = estimate(D,struct('Dist',[0 -1 4],'HessEstFix',1)); R.MXL_d = a; r = estimate(D,struct('Dist',[0 -1 4],'FullCov',1,'MaxIter',0,'HessEstFix',1),R);
assert(abs(r.b0_old(4)-abs(a.bhat(4))) < 1e-12 && abs(r.LL-a.LL) < 1e-6,'MXL, FullCov = 1 from MXL_d with Dist = 4: the first standard deviation starts at %.4f instead of %.4f (LL %.4f instead of %.4f).',r.b0_old(4),abs(a.bhat(4)),r.LL,a.LL);
fprintf('MXL_FULLCOV_START_PASS LL %.6f\n',r.LL);
end

function part_noresults()
D = choices(10,100); F = struct('Dist',[0 0 0],'MaxIter',2,'HessEstFix',1); r = estimate(D,F,[]);
assert(isnan(r.stats(2)) && all(isfinite(r.stats([1 4:9]))) && isfinite(r.LL),'MXL without earlier results: stats %s.',mat2str(r.stats',3));
F.BActive = [1 1 1 1 0 1];
for c = 0:1, F.ConstVarActive = c; r = estimate(D,F,[]); assert(abs(r.bhat(5)-r.b0_old(5)) < 1e-10 && r.bhat(4) ~= r.b0_old(4),'MXL with BActive, ConstVarActive = %d and without MNL results.',c); end
F = rmfield(F,{'BActive','ConstVarActive'}); F.ExpB = [0 0 0 1 1 1]; r = estimate(D,F,[]); assert(isfinite(r.LL),'MXL with ExpB and without MNL results.');
F.FullCov = 1; F.ExpB = [0 0 0 1 0 0 1 0 1]; r = estimate(D,F,[]); assert(isfinite(r.LL),'MXL with ExpB, FullCov = 1 and without MNL results.');
fprintf('MXL_WITHOUT_RESULTS_PASS\n');
end

function part_zeros()
D = choices(12,60); D.Xa = abs(D.Xa)+.1; D.Xa(1:3:end,2) = 0; r = estimate(D,struct('Dist',[0 0 0],'NLTVariables',[1 2],'NLTType',1,'MaxIter',1,'HessEstFix',1),[]);
assert(min(r.INPUT.Xa(:,2)) == 1e-5 && min(r.INPUT.Xa(:,1)) > .1,'MXL: zeros in one of two Box-Cox attributes were not shifted.');
fprintf('MXL_BOX_COX_ZEROS_PASS\n');
end

function part_checks()
D = choices(12,60); F = {struct('Dist',[0 0 8]),struct('Dist',[0 0 3],'Triang',[.1 .2]),struct('Dist',[0 0 0],'NLTVariables',[2 9]),struct('Dist',[0 0 0],'HessEstFix',6),struct('Dist',[0 0 0],'ExpB',2),struct('Dist',[0 0 0],'ConstVarActive',2)};
message = {'values that MXL does not know: 8','Triang needs one value','Incorrect non-linear variable','HessEstFix must be','ExpB must only include','ConstVarActive must be'};
for k = 1:numel(F)
    err = ''; try, estimate(D,F{k},[]); catch ME, err = ME.message; end
    assert(contains(err,message{k}),'MXL, invalid option %d: "%s".',k,err);
end
F = struct('Dist',[0 0 1],'WTP_space',1,'MaxIter',1,'HessEstFix',1); a = estimate(D,F); F.WTP_matrix = [3;3]; b = estimate(D,F); F.WTP_matrix = []; c = estimate(D,F);
assert(isequal(a.bhat,b.bhat,c.bhat),'MXL: EstimOpt.WTP_matrix as a column or empty.');
fprintf('MXL_CHECKS_PASS\n');
end

function part_undefined()
D = choices(7,20); D.Xa(1:18,3) = -1; r = estimate(D,struct('Dist',[0 0 1],'MaxIter',0,'Drawskeep',1,'HessEstFix',1),[1;.5;0;.5;.5;.5]); % no difference in attribute 3 for respondent 1
E = r.EstimOpt; f = zeros(20,2); for k = 0:1, E.RealMin = k; f(:,k+1) = LL_mxl(r.INPUT.YY,r.INPUT.XXa,r.INPUT.XXm,r.INPUT.Xs,r.err,E,[1;.5;800;.5;.5;.5]); end
assert(all(isnan(f(1,:))),'MXL, undefined probability: -log is %s with RealMin 0 and 1.',mat2str(f(1,:),6));
fprintf('MXL_UNDEFINED_PROBABILITY_PASS\n');
end

function part_toolbox()
r = estimate(choices(14,30),struct('Dist',[0 0 1],'MaxIter',0,'Drawskeep',1,'HessEstFix',1)); f = likelihood(r); want = f(r.bhat);
old = path; putBack = onCleanup(@() path(old)); folders = strsplit(old,pathsep); parallel = folders(contains(folders,fullfile('toolbox','parallel')));
if isempty(parallel), fprintf('MXL_WITHOUT_TOOLBOX_SKIPPED\n'); return, end
rmpath(strjoin(parallel,pathsep)); clear mxl_worker_data mxl_gpu_auto
assert(exist('getCurrentTask','file') == 0,'The Parallel Computing Toolbox is still on the path.');
got = f(r.bhat); assert(isequal(got,want),'The likelihood without the Parallel Computing Toolbox differs.');
clear putBack
fprintf('MXL_WITHOUT_TOOLBOX_PASS\n');
end

function part_logarithm()
D = choices(12,60); D.Xa(:,1) = abs(D.Xa(:,1))+.1; F = struct('Dist',[0 0 0],'Scores',1,'NLTVariables',1,'NLTType',1,'MaxIter',0,'HessEstFix',1); F.BActive = [1 1 1 1 1 1 0]; b = [.5;.5;.3;.4;.4;.4;0];
r = estimate(D,F,b); D.Xa(:,1) = log(D.Xa(:,1)); a = estimate(D,struct('Dist',[0 0 0],'Scores',1,'MaxIter',0,'HessEstFix',1),b(1:6));
assert(max(abs(r.Scores-a.Scores),[],'all') < 1e-12,'MXL: scores with a Box-Cox parameter of 0 differ from those with the logarithm of the attribute.');
fprintf('MXL_LOGARITHM_SCORES_PASS\n');
end

function part_refit()
s = RandStream('mt19937ar','Seed',77); N = 120; X = randn(s,3,6,N,3); X(:,:,:,3) = -abs(randn(s,3,6,N))-.2; b = [.8;-.5;0]+[.6;.5;0].*randn(s,3,N); b(3,:) = exp(-.2+.4*randn(s,1,N)); D.Y = zeros(3,6,N);
for n = 1:N, v = reshape(X(:,:,n,:),18,3)*b(:,n); [~,k] = max(reshape(v,3,6)-log(-log(rand(s,3,6))),[],1); D.Y(sub2ind([3 6 N],k,1:6,n*ones(1,6))) = 1; end
D.Y = D.Y(:); D.Xa = reshape(X,[],3); F = struct('Dist',[0 0 1],'ImportanceSampling','fixed','HessEstFix',5,'Draws',5);
for c = {'global',512;'respondent',64}'
    F.SobolLayout = c{1}; F.NRep = c{2}; F.ISNRep = c{2}; r = estimate(D,F,[.8;-.5;-.2;.6;.5;.4]);
    assert(r.IS.success && abs(r.IS.LL-r.LL) < 5,'MXL, fixed refit after Draws = 5, SobolLayout %s, %d draws: success %d, LL %.2f (ordinary draws %.2f).',c{1},c{2},r.IS.success,field(r.IS,'LL'),r.LL);
    fprintf('MXL_FIXED_REFIT_PASS SobolLayout %s, %d draws: LL %.3f and SDs %s, refit %.3f and %s\n',c{1},c{2},r.LL,mat2str(abs(r.bhat(4:6))',3),r.IS.LL,mat2str(r.IS.bhat(4:6)',3));
end
end

function v = field(s,name), v = NaN; if isfield(s,name), v = s.(name); end, end

function part_expb()
D = choices(11,200);
for full = 0:1
    F = struct('Dist',[0 0 1],'FullCov',full,'HessEstFix',5); a = estimate(D,F,[.9;.7;-.4;.8*ones(3*(1-full),1);repmat([.8;0;0;.8;0;.8],full,1)]);
    d = 4:6; if full, d = [4 7 9]; end, b = a.bhat; e = zeros(1,numel(b)); e(d) = 1; b(d) = log(abs(b(d))); F.ExpB = e; F.HessEstFix = 3; c = estimate(D,F,b); worst = 0;
    for f = [{'DetailsA','DetailsV'},repmat({'DetailsVcov','DetailsVcor'},1,full)], gap = max(abs(c.(f{1})-a.(f{1})),[],'all'); worst = max(worst,gap); assert(gap < 2e-3,'MXL, ExpB, FullCov %d: %s is %s, without ExpB %s.',full,f{1},mat2str(c.(f{1}),3),mat2str(a.(f{1}),3)); end
    assert(abs(c.LL-a.LL) < 1e-6 && max(abs(exp(c.bhat(d))-abs(a.bhat(d)))) < 1e-3,'MXL, ExpB: Results.bhat must keep the logarithms.');
    fprintf('MXL_EXPB_PASS FullCov %d: tables differ from the model without ExpB by %.1e\n',full,worst);
end
end

function part_backup()
D = choices(12,60); F = struct('Dist',[0 0 0],'MaxIter',2,'HessEstFix',1); b = [.9;.7;-.8;.5;.5;.5];
for full = 0:1
    F.FullCov = full; if full, b = [.9;.7;-.8;.5;0;0;.5;0;.5]; end, a = estimate(D,F); G = F; G.B_backup = b*ones(1,60); c = estimate(D,G); G.B_backup = b; d = estimate(D,G);
    assert(isequal(a.b0_old,c.b0_old) && isequal(a.bhat,c.bhat) && isequal(d.b0_old,b),'MXL, FullCov %d: starting values with a matrix or a vector in B_backup.',full);
end
fprintf('MXL_BACKUP_MATRIX_PASS\n');
end

function part_files()
% The second of two stages (another algorithm) replaces the file of the first, a run with more draws starts from its estimates and keeps
% it; names of the files, and the title in the table.
global B_backup B_backup_auto %#ok<GVMIS>
kept = {B_backup,B_backup_auto}; folder = tempname; mkdir(folder); tidy = onCleanup(@() tidyFiles(kept,folder)); %#ok<NASGU>
B_backup = []; B_backup_auto = []; D = choices(2,60); E = struct('NP',60,'NCT',6,'NAlt',3,'Display',1,'SaveTxtOutput',0,'OutputDir',folder,'ProjectName','files','CheckSeparation',0,'NRep',20,'GPU','cpu'); %#ok<NASGU>
[~,I,R,E,O] = evalc('DataCleanDCE(D,E)'); O.Display = 'off'; E.Dist = [0 0 1]; [~,R.MNL] = evalc('MNL(I,R,E,O)'); T = O; T.Algorithm = 'trust-region'; T.Hessian = 'user-supplied'; T.MaxIter = 3; %#ok<NASGU>
file = @(name) fullfile(folder,[name '.xlsx']); [text,first] = evalc('MXL(I,R,E,T)'); R.MXL_d = first;
assert(strcmp(first.OutputFile,file('MXL_d_results_files')) && ~contains(text,'Backup)') && startsWith(first.R_out{1,1},'MXL (no correlations)'),'MXL, first run: %s, title "%s".',first.OutputFile,first.R_out{1,1});
[text,second] = evalc('MXL(I,R,E,O)'); R.MXL_d = second;
assert(isequal(second.b0_old,first.bhat) && second.LL > first.LL && strcmp(second.OutputFile,first.OutputFile) && contains(text,'This run continues from the previous run of the same model') && contains(text,['This run replaces the file of the previous stage: ' file('MXL_d_results_files')]) ...
    && numel(dir(fullfile(folder,'MXL*.xlsx'))) == 1,'MXL, second run with another algorithm: file %s.',second.OutputFile);
E.NRep = 40; [text,third] = evalc('MXL(I,R,E,O)');
assert(isequal(third.b0_old,second.bhat) && strcmp(third.OutputFile,file('MXL_d_results_files(1)')) && contains(text,['The existing file is kept (EstimOpt.xlsOverwrite = 1 replaces it): ' file('MXL_d_results_files')]),'MXL, second run with more draws: file %s.',third.OutputFile);
O.MaxIter = 2; E.ImportanceSampling = 'fixed'; [~,r] = evalc('MXL(I,R,E,O)'); names = {r.OutputFile,r.IS.OutputFile}; E = rmfield(E,'ImportanceSampling'); E.Spike = [1 0 0]; [~,r] = evalc('MXL(I,R,E,O)'); names{3} = r.OutputFile;
E.FullCov = 1; [~,r] = evalc('MXL(I,R,E,O)'); names{4} = r.OutputFile; E = rmfield(E,'Spike'); [~,r] = evalc('MXL(I,R,E,O)'); names{5} = r.OutputFile;
[~,names] = fileparts(names); assert(isequal(names,{'MXL_d_results_files(2)','MXL_d_IS_results_files','MXL_d_spike_results_files','MXL_spike_results_files','MXL_results_files'}) && startsWith(r.R_out{1,1},'MXL (with correlations)'),'Names of the results files: %s.',strjoin(names,', '));
fprintf('MXL_FILES_PASS %s\n',strjoin(names,', '));
end

function tidyFiles(kept,folder)
global B_backup B_backup_auto %#ok<GVMIS>
B_backup = kept{1}; B_backup_auto = kept{2}; rmdir(folder,'s');
end

function part_arguments()
D = choices(12,60); F = struct('Dist',[0 0 1],'MaxIter',2,'HessEstFix',1); a = estimate(D,F,[]); F.Arguments = 3; b = estimate(D,F,[]);
assert(isequal(a.bhat,b.bhat) && isequal(a.LL,b.LL),'MXL(INPUT,EstimOpt,OptimOpt): LL %.6f, with Results_old %.6f.',b.LL,a.LL);
message = ''; try, MXL(struct(),struct()); catch ME, message = ME.message; end
assert(contains(message,'Too few input arguments'),'MXL with two arguments: "%s".',message);
fprintf('MXL_THREE_ARGUMENTS_PASS\n');
end

function part_zero()
D = choices(2,100); D.Xa = [D.Xa(:,1:2),zeros(size(D.Xa,1),1),D.Xa(:,3)]; F = struct('Dist',[0 0 0 1],'HessEstFix',5); a = estimate(D,F); G = F; G.HessEstFix = 0; [c,text] = estimate(D,G);
assert(isequal(find(isnan(c.std))',[3 7]) && se(c,a) < 1e-3 && contains(text,'HessEstFix from 0 to 5') && c.stats(9) == 8,'MXL, an attribute that is always 0: SE %s, with HessEstFix = 5 %s.',mat2str(c.std',3),mat2str(a.std',3));
b = a.bhat; b(6) = 0; for h = [0 3 5], F.HessEstFix = h; F.BActive = [1 1 1 1 1 0 1 1]; c = estimate(D,F,b); assert(isequal(find(isnan(c.std))',[3 6 7]) && c.stats(9) == 7,'MXL, a parameter held at 0 and an attribute that is always 0, HessEstFix = %d: SE %s.',h,mat2str(c.std',3)); end
fprintf('MXL_ZERO_PARAMETER_PASS\n');
end

function gap = se(a,b)
free = isfinite(b.std); gap = max(abs(a.std(free)./b.std(free)-1));
if ~any(free) || any(~isfinite(a.std(free))), gap = Inf; end
end

function f = likelihood(r)
% Negative log-likelihood of each respondent at other parameters, with the draws of an estimated model.
f = @(b) LL_mxl(r.INPUT.YY,r.INPUT.XXa,r.INPUT.XXm,r.INPUT.Xs,r.err,setfield(r.EstimOpt,'NumGrad',0),b); %#ok<SFLD>
end

function D = choices(seed,N,sdlog)
% Two normal and one lognormal coefficient (of minus the cost); 6 choice tasks, 3 alternatives. sdlog: standard deviation of its logarithm.
if nargin < 3, sdlog = .5; end
s = RandStream('mt19937ar','Seed',seed); D.Xa = [randn(s,18*N,2),-randi(s,4,18*N,1)/2]; a = [.9 .7 -.4]+[.8 .6 sdlog].*randn(s,N,3); a(:,3) = exp(a(:,3));
v = reshape(sum(D.Xa.*a(repelem((1:N)',18),:),2),3,[]); [~,k] = max(v-log(-log(rand(s,3,6*N))),[],1); Y = zeros(3,6*N); Y(sub2ind(size(Y),k,1:6*N)) = 1; D.Y = Y(:);
end

function [r,text,R] = estimate(I,F,start)
% DataCleanDCE, MNL and MXL, quietly. F: fields of EstimOpt, and Algorithm, Hessian and MaxIter of the
% optimizer. start: starting values, a structure of earlier results, or [] to call MXL without any.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
E = struct('NP',numel(I.Y)/18,'NCT',6,'NAlt',3,'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName','mxl_options','CheckSeparation',0,'NRep',50,'GPU','cpu'); %#ok<NASGU>
if isfield(F,'Draws'), E.Draws = F.Draws; end, if isfield(F,'ConstVarActive') && F.ConstVarActive == 1, E.ConstVarActive = 1; end
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); O.Display = 'off'; M = E; M.ConstVarActive = 0; P = optimoptions('fminunc','Algorithm','quasi-newton','Display','off'); P.GradObj = 'on'; %#ok<NASGU>
backup = []; if isfield(F,'B_backup'), backup = F.B_backup; F = rmfield(F,'B_backup'); end
for f = fieldnames(F)'
    if any(strcmp(f{1},{'Algorithm','Hessian','HessianApproximation','MaxIter'})), O.(f{1}) = F.(f{1}); else, E.(f{1}) = F.(f{1}); end
    if any(strcmp(f{1},{'NLTVariables','NLTType','WTP_space','WTP_matrix'})), M.(f{1}) = F.(f{1}); end
end
if nargin < 3 || isnumeric(start) && ~isempty(start), B_backup = []; [~,R.MNL] = evalc('MNL(I,R,M,P)'); end
if nargin > 2 && (isstruct(start) || isempty(start)), R = start; elseif nargin > 2, name = 'MXL_d'; if isfield(F,'FullCov') && F.FullCov, name = 'MXL'; end, R.(name).b0 = start; end
B_backup = backup; if isfield(E,'Arguments'), E = rmfield(E,'Arguments'); [text,r] = evalc('MXL(I,E,O)'); else, [text,r] = evalc('MXL(I,R,E,O)'); end
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

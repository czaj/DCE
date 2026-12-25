function test_lcmxl_options(parts)
% LCMXL: options that stopped the model, were ignored or gave another model than the one
% asked for (synthetic data, a few seconds each part).
% 'constvaractive'  EstimOpt.ConstVarActive = 1 (fmincon with equality constraints): LCMXL
%          stopped before the estimation (the fmincon options have no HessUpdate property),
%          and the constraints held the parameters with BActive = 0 at zero instead of their
%          starting values. The result equals the one of fminunc with the same BActive.
% 'constant'  Dist = -1 (a coefficient without variation in its class) with pseudo-random
%          (Draws = 1) or Latin hypercube draws (Draws = 2): the draws of that coefficient
%          were set to zero only for the quasi-random draws, otherwise it was normally
%          distributed with its st. deviation held at the starting value. The likelihood
%          equals a direct computation with a constant coefficient for every type of draws.
% 'distributions'  Dist = 3 ... 7 (triangular, Weibull, sinh-arcsinh, Johnson) are listed in the
%          header and are not implemented: such a coefficient was normal with pseudo-random
%          draws and mean + sd*u, u uniform on (0,1), with quasi-random draws, without a
%          word. The model now stops with the error LCMXL:Dist; -1, 0, 1 and 2 still run.
% 'scores'  EstimOpt.Scores = 1 with unavailable alternatives: the model stopped after the
%          estimation (BayesScoresLCMXL assumed NAlt alternatives in every completed task).
%          Posterior class probabilities and posterior means of the coefficients equal a
%          direct computation, with unavailable alternatives and skipped choice tasks.
% 'start'  starting values. From MNL with scale covariates (INPUT.Xs) the blocks were in the
%          wrong order (the first st. deviations started at 0, the scale parameters at 0.3)
%          and the model with correlations stopped ("Arrays have incompatible sizes"). From
%          the model without correlations (LCMXL_d) the st. deviations were squared, so the
%          model with correlations did not start at the likelihood LCMXL_d had reached.
%          From MNL in WTP-space with the cost entered with a plus sign the logarithm of the
%          negative cost coefficient was complex and the optimizer refused to start.
% 'nsdsim'  EstimOpt.NSdSim (draws for the standard errors of the class shares) was ignored:
%          10000 draws were used whatever its value.
% 'nomnl0'  Results_old without the constants-only model of DataCleanDCE (MNL0), starting
%          values given: LCMXL stopped after the estimation. The two statistics that need
%          the model are NaN, everything else is there, also in the table (which had none of
%          the fit statistics).
% 'oneclass'  EstimOpt.NClass = 1 stopped after the estimation with an unrelated message;
%          it is refused at the start with the error LCMXL:NClass.
% 'censored'  Dist = 2 with a number of available alternatives that differs between the
%          choice tasks of a respondent: the utilities were arranged by the respondent's
%          average number of available alternatives. With 2 or 4 of 4 available (3 on
%          average) alternatives of different tasks were put together and the likelihood was
%          wrong without a word; with an average that is not a whole number the model stopped
%          ("Size arguments must be real integers"). It equals a direct computation.
% 'unused'  covariates of means (INPUT.Xm) and EstimOpt.BActiveClass, which LCMXL does not have,
%          were ignored without a word: now a warning for each.
% 'labels'  Draws = 7 (MLHS) had no description in the output: the row "Simulation with" was
%          empty. With a user-supplied Hessian and ApproxHess = 0 the output said "analytical",
%          although the model always supplies BHHH.
% 'hessian'  standard errors when the Hessian the optimizer returns (HessEstFix = 0, the default)
%          is not the observed one: with a numerical gradient (NumGrad = 1, which LCMXL itself
%          sets for Dist = 2) fminunc differenced a gradient that is a finite difference and
%          there were no standard errors; with ConstVarActive = 1 fmincon returned its
%          quasi-Newton approximation; with L-BFGS, or when an output function of the user stops
%          it, fminunc returns none and LCMXL stopped after the estimation. They equal those of
%          the analytical gradient under fminunc with the same BActive.
% 'kinks'  Dist = 2 with trust-region and the user-supplied (BHHH) Hessian: the standard errors come
%          from that matrix, also with the default Hessian. The numerical Hessian, which replaces
%          it where the gradient is numerical, is not positive definite because max(b,0) has a kink
%          wherever a draw crosses zero, and there were no standard errors. The same with the Hessian
%          that trust-region builds itself, for which LCMXL supplies the BHHH matrix, too.
% 'gradient'  unavailable alternatives, two monetary attributes in WTP-space, a coefficient that
%          is lognormal in one class only: LCMXL switched to the numerical gradient ("not
%          supported by analytical gradient"), much slower and, with the default Hessian, without
%          standard errors, although its likelihood has the analytical gradient. It equals
%          central differences, is used, and there are standard errors.
% 'dispersion'  Dist = -1 with correlations (FullCov = 1): only the row of the constant coefficient
%          in the Cholesky factor was held, at its starting values: from LCMXL_d its column stayed
%          free without any effect on the likelihood, the default Hessian gave no standard errors
%          and k counted those loadings; with loadings in the given starting values the
%          coefficient was random. The table showed the starting value (0.3) as the st. deviation
%          of a constant coefficient. Rows and columns are zero and held, as in MXL.
% 'robust'  EstimOpt.RobustStd = 1: the sandwich covariance (Results.ihess) was symmetric only up
%          to rounding, so with an ill-conditioned Hessian mvnrnd refused it and LCMXL stopped
%          after the estimation. It is symmetric.
% 'stream'  the draws are seeded with EstimOpt.Seed1; the caller's random stream was left at that
%          seed, so data drawn after every estimation of a simulation study were the same from
%          the second replication on. The stream is as it was, also when it is a RandStream
%          object of the caller (one substream per replication); the draws of the model as well.
% 'skipped'  covariates of class membership that are empty (NaN) in the rows of skipped choice
%          tasks: they were read from the first row of every respondent, so LCMXL stopped if a
%          first choice task was skipped. The result is the one with values in every row.
% 'dist'   EstimOpt.Dist as a matrix, coefficients by classes, the form in which LCMXL returns it in
%          Results.EstimOpt: it was repeated for every class again and the model stopped.
% 'checks'  EstimOpt.HessEstFix = 6 stopped LCMXL after the estimation; starting values made from
%          results of a model with another number of classes gave a reshape error in the
%          likelihood. Now the errors LCMXL:HessEstFix and LCMXL:StartingValues.
% 'flat'   parameters without curvature (an attribute that never varies) were left out of the
%          number of parameters, k, and so of AIC and BIC; LC and MXL count them.
% 'syntax'  the call without earlier results that the header documents, LCMXL(INPUT,EstimOpt,
%          OptimOpt), stopped with an error about a property of the optimizer options. It works;
%          the starting values then come from the backup, or the error says there are none.
% 'backup'  GWMNL leaves a matrix in the global B_backup, one column per respondent. With as many
%          rows as LCMXL has parameters it was taken for starting values and LCMXL stopped. It is
%          not used; a vector of the right length is.
% 'held'   trust-region with the Hessian it builds itself did not hold a parameter with
%          BActive = 0: it moved, and the table showed it as held. It stays at its starting
%          value, and the solution is that of the quasi-Newton algorithm.
% 'zero'   an attribute without any effect (it never varies) gets no standard errors, the other
%          parameters keep theirs with the default Hessian also if the model has a constant
%          coefficient (its st. deviation is held at 0) or if coefficients without effect start at
%          0: fminunc differences with a step of 0 for a parameter that is exactly 0 (NaN). The
%          numerical Hessian (HessEstFix = 3) finds the parameters without effect as well.
if nargin < 1, parts = {'constvaractive','constant','distributions','scores','start','nsdsim','nomnl0','oneclass','censored','unused','labels','hessian','kinks','gradient','dispersion','robust','stream','skipped','dist','checks','flat','syntax','backup','held','zero'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Equality constraints (fmincon)
function part_constvaractive()
[I,E,b] = choices(); b(1) = .9; active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active;
held = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R1,F,O] = prepare(I,E); R1.MNL = R.MNL; F.BActive = active;
assert(isa(O,'optim.options.Fmincon'),'DataCleanDCE should return fmincon options for ConstVarActive = 1.');
r = estimate(held.bhat,J,R1,F,O,[]); % from the solution of fminunc: the two optimizers need not reach the same local maximum
assert(abs(r.bhat(1)-b(1)) < 1e-8 && isnan(r.std(1)),'LCMXL, ConstVarActive = 1: the held parameter is %.6f, its starting value %.6f.',r.bhat(1),b(1));
assert(abs(r.LL-held.LL) < 1e-4 && max(abs(r.bhat-held.bhat)) < 1e-2,'LCMXL, ConstVarActive = 1: LL %.6f, with fminunc and the same BActive %.6f; estimates differ by %.2g.',r.LL,held.LL,max(abs(r.bhat-held.bhat)));
assert(all(isfinite(r.std(2:end))) && r.stats(9) == numel(b)-1,'LCMXL, ConstVarActive = 1: standard errors of the free parameters or the number of parameters.');
fprintf('LCMXL_CONSTVARACTIVE_PASS LL %.6f (fminunc %.6f), held parameter %.6f\n',r.LL,held.LL,r.bhat(1));
end

%% A coefficient without variation in its class, by type of draws
function part_constant()
[I,E,b] = choices(); E.Dist = [-1 0 1]; Dist = repmat([-1;0;1],1,2);
for draws = [1 2 3 6]
    F = E; F.Draws = draws;
    [J,R,F,O] = prepare(I,F);
    r = estimate(b,J,R,F,O,0);
    LL = -sum(directLCMXL(J,r.EstimOpt,b,r.err,Dist));
    assert(all(r.err([1 4],:) == 0,'all'),'LCMXL, Dist = -1, Draws %d: the constant coefficient has draws (largest %.2f).',draws,max(abs(r.err([1 4],:)),[],'all'));
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'LCMXL, Dist = -1, Draws %d: LL %.10f, direct with a constant coefficient %.10f.',draws,r.LL,LL);
    fprintf('LCMXL_CONSTANT_PASS Draws %d: LL %.6f\n',draws,LL);
end
end

%% Distributions that LCMXL does not have
function part_distributions()
[I,E,b] = choices();
for dist = 3:7
    F = E; F.Dist = [0 dist 1]; [J,R,F,O] = prepare(I,F); id = '';
    try
        estimate(b,J,R,F,O,0);
    catch problem
        id = problem.identifier;
    end
    assert(strcmp(id,'LCMXL:Dist'),'LCMXL, Dist = %d: expected the error LCMXL:Dist, got "%s".',dist,id);
end
F = E; F.Dist = [-1 2 1 0 0 1]; [J,R,F,O] = prepare(I,F); r = estimate(b,J,R,F,O,0);
LL = -sum(directLCMXL(J,r.EstimOpt,b,r.err,reshape(F.Dist,3,2)));
assert(abs(r.LL-LL) < 1e-9*abs(LL),'LCMXL, Dist = [-1 2 1; 0 0 1]: LL %.10f, direct %.10f.',r.LL,LL);
fprintf('LCMXL_DISTRIBUTIONS_PASS Dist 3-7 stop with LCMXL:Dist; -1, 0, 1, 2 give LL %.6f\n',LL);
end

%% Individual scores with unavailable alternatives and skipped choice tasks
function part_scores()
[I,E,b] = choices(true); E.Scores = 1; Dist = repmat([0;0;1],1,2);
[J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,5);
[nll,posterior,scores] = directLCMXL(J,r.EstimOpt,r.bhat,r.err,Dist);
assert(abs(r.LL+sum(nll)) < 1e-9*abs(r.LL),'LCMXL with unavailable alternatives: LL %.10f, direct %.10f.',r.LL,-sum(nll));
gapP = max(abs(r.PScores-posterior),[],'all'); gapB = max(abs(r.BScores-scores),[],'all');
assert(gapP < 1e-10 && gapB < 1e-10,'LCMXL, Scores with unavailable alternatives: posterior class probabilities differ by %.2g, posterior means of the coefficients by %.2g.',gapP,gapB);
fprintf('LCMXL_SCORES_MISSING_PASS differences from the direct computation: %.1e (classes), %.1e (coefficients)\n',gapP,gapB);
end

%% Starting values from MNL with a scale covariate, and from the model without correlations
function part_start()
[I,E,b] = choices(); K = 3; C = 2;
rng(9,'twister'); I.Xs = repelem(double(rand(E.NP,1) > .5),E.NAlt*E.NCT,1);
[J,R,F,O] = prepare(I,E);
rng(7,'twister'); [r,text] = estimate([],J,R,F,O,0);
start = initialValues(text);
assert(numel(start) == 2*K*C+C+1 && all(start(K*C+(1:K*C)) == .3) && all(start(2*K*C+(1:C)) == 0),...
    'LCMXL_d, starting values from MNL with Xs: st. deviations %s (0.3 expected), scale parameters %s (0 expected).',mat2str(start(K*C+(1:K*C))'),mat2str(start(2*K*C+(1:C))'));
assert(all(abs(r.b0_old(:)-start) <= .05*abs(start)+1e-12),'LCMXL: Results.b0_old is not the vector of starting values that was printed (to two digits).');
F.FullCov = 1; rng(7,'twister'); [~,text] = estimate([],J,R,F,O,0);
full = initialValues(text); Q = K*(K+1)/2;
assert(numel(full) == K*C+Q*C+C+1 && all(full(K*C+1:end-1) == 0),'LCMXL, starting values from MNL with Xs: the factors and the scale parameters start at 0.');
F.FullCov = 0; d = estimate([b(1:2*K*C);zeros(C,1);b(end)],J,R,F,O,8);
R.LCMXL_d = d; F.FullCov = 1; r = estimate([],J,R,F,O,0);
assert(abs(r.LL-d.LL) < 1e-8*abs(d.LL),'LCMXL from LCMXL_d: LL at the starting values %.8f, LL of LCMXL_d %.8f.',r.LL,d.LL);
I = rmfield(I,'Xs'); I.Xa(:,3) = -I.Xa(:,3); E.WTP_space = 1; [J,R,F,O] = prepare(I,E);
w = estimate([],J,R,F,O,0);
assert(R.MNL.bhat(3) < 0 && isreal(w.b0_old) && isfinite(w.LL),'LCMXL_d in WTP-space from MNL with a negative cost coefficient: complex starting values.');
fprintf('LCMXL_START_PASS from MNL with Xs: st. deviations 0.3, scale 0; from LCMXL_d: LL %.6f at the start\n',r.LL);
end

%% Number of draws for the standard errors of the class shares
function part_nsdsim()
[I,E,b] = choices();
[J,R,F,O] = prepare(I,E);
many = estimate(b,J,R,F,O,3);
F.NSdSim = 50; few = estimate(b,J,R,F,O,3); again = estimate(b,J,R,F,O,3);
assert(isequal(few.bhat,many.bhat) && isequal(few.PClass_mean,many.PClass_mean),'LCMXL: NSdSim must not change the estimates or the class shares.');
assert(~isequal(few.PClass_std,many.PClass_std) && abs(few.PClass_std(1)/many.PClass_std(1)-1) < .5,'LCMXL: NSdSim = 50 gives the standard errors of 10000 draws (%.6f, %.6f).',few.PClass_std(1),many.PClass_std(1));
assert(isequal(few.PClass_std,again.PClass_std),'LCMXL: the simulated standard errors of the class shares differ between two identical calls.');
expected = [100*few.PClass_mean;0 0;100*few.PClass_std;2*normcdf(-few.PClass_mean./few.PClass_std)];
assert(max(abs(few.PClass-expected(:)')) < 1e-10 && isequal(few.PClass(1:4),few.PClass1),'LCMXL: Results.PClass should hold share (%%), 0, st. error (%%) and p-value of every class, as in LC and HLC.');
fprintf('LCMXL_NSDSIM_PASS SE of the share of class 1: %.5f with 50 draws, %.5f with 10000\n',few.PClass_std(1),many.PClass_std(1));
end

%% Results_old without MNL0
function part_nomnl0()
[I,E,b] = choices();
[J,R,F,O] = prepare(I,E);
with = estimate(b,J,R,F,O,5);
r = estimate(b,J,rmfield(R,'MNL0'),F,O,5);
assert(isequal(r.bhat,with.bhat) && isequaln(r.std,with.std),'LCMXL without Results_old.MNL0: estimates or standard errors differ.');
assert(all(isnan(r.stats(2:3))) && isequal(r.stats([1 4:9]),with.stats([1 4:9])),'LCMXL without Results_old.MNL0: LL at constants and McFadden''s pseudo-R2 should be NaN, the other statistics as with it.');
out = tempname; mkdir(out); tidy = onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
F.Display = 1; F.OutputDir = out; r = estimate(b,J,rmfield(R,'MNL0'),F,O,1);
first = r.R_out(:,1); first(~cellfun(@ischar,first)) = {''}; row = @(name) r.R_out{strcmp(first,name),2};
assert(isequal(row('LL at convergence'),r.LL) && isequal(row('k (parameters)'),numel(b)) && isempty(row('LL at constant(s) only')),'LCMXL without Results_old.MNL0: the table has no log-likelihood or number of parameters.');
fprintf('LCMXL_NO_MNL0_PASS LL %.6f\n',r.LL);
end

%% One class
function part_oneclass()
[I,E,b] = choices(); E.NClass = 1; E.Dist = [0 0 1]; id = '';
[J,R,F,O] = prepare(I,E);
try
    estimate(b([1:3 7:9]),J,R,F,O,3);
catch problem
    id = problem.identifier;
end
assert(strcmp(id,'LCMXL:NClass'),'LCMXL with NClass = 1: expected the error LCMXL:NClass, got "%s".',id);
fprintf('LCMXL_ONE_CLASS_PASS\n');
end

%% Dist = 2 with unavailable alternatives
function part_censored()
Dist = repmat([0;2;1],1,2); examples = {'even',true}; LL = zeros(1,2);
for k = 1:2 % 2 or 4 available alternatives, 3 on average; then 2 or 3, with skipped choice tasks
    [I,E,b] = choices(examples{k}); E.Dist = [0 2 1];
    [J,R,F,O] = prepare(I,E);
    r = estimate(b,J,R,F,O,0);
    LL(k) = -sum(directLCMXL(J,r.EstimOpt,b,r.err,Dist));
    assert(abs(r.LL-LL(k)) < 1e-9*abs(LL(k)),'LCMXL, Dist = 2 with unavailable alternatives (example %d): LL %.10f, direct %.10f.',k,r.LL,LL(k));
end
fprintf('LCMXL_CENSORED_MISSING_PASS LL %.6f and %.6f\n',LL);
end

%% Inputs that LCMXL does not use
function part_unused()
[I,E,b] = choices(); rng(15,'twister'); I.Xm = repelem(randn(E.NP,1),E.NAlt*E.NCT,1); E.BActiveClass = [1 0 1];
[J,R,F,O] = prepare(I,E);
[r,text] = estimate(b,J,R,F,O,0);
assert(contains(text,'INPUT.Xm') && contains(text,'BActiveClass') && numel(r.bhat) == numel(b),'LCMXL with INPUT.Xm and BActiveClass: no warning that they are not used.');
fprintf('LCMXL_UNUSED_INPUT_PASS\n');
end

%% Rows of the output that describe the draws and the Hessian
function part_labels()
[I,E,b] = choices(); out = tempname; mkdir(out); tidy = onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
E.Draws = 7; E.Display = 1; E.OutputDir = out; E.ApproxHess = 0;
[J,R,F,O] = prepare(I,E); O.Algorithm = 'trust-region'; O.Hessian = 'user-supplied';
[r,text] = estimate(b,J,R,F,O,1);
first = r.R_out(:,1); first(~cellfun(@ischar,first)) = {''}; row = @(name) char(r.R_out{strcmp(first,name),2});
assert(contains(row('Simulation with'),'MLHS'),'LCMXL, Draws = 7: the output does not describe the draws ("%s").',row('Simulation with'));
assert(contains(row('Hessian'),'user-supplied, BHHH') && ~contains(text,'user-supplied, analytical, '),'LCMXL, user-supplied Hessian with ApproxHess = 0: the output says "%s", the model supplies BHHH.',row('Hessian'));
fprintf('LCMXL_LABELS_PASS %s; %s\n',row('Simulation with'),row('Hessian'));
end

%% Standard errors when the optimizer does not return the observed Hessian
function part_hessian()
[I,E,b] = choices(); I.Xa(:,2) = []; E.Dist = [0 1]; b = b([1 3 4 6 7 9 10 12 13]); % few parameters: the numerical Hessian takes long
active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 5; held = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R1,F,O] = prepare(I,E); R1.MNL = R.MNL; F.BActive = active; F.HessEstFix = 0;
r = estimate(held.bhat,J,R1,F,O,[]); free = active == 1; ratio = r.std(free)./held.std(free);
assert(r.EstimOpt.HessEstFix == 5 && all(isfinite(ratio)) && max(abs(ratio-1)) < .02,...
    'LCMXL, ConstVarActive = 1: HessEstFix used %d (5 expected), standard errors relative to those of fminunc %.3f to %.3f.',r.EstimOpt.HessEstFix,min(ratio),max(ratio));
E.ConstVarActive = 0; [J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 0; F.NumGrad = 1;
c = estimate(held.bhat,J,R,F,O,[]); q = c.std(free)./held.std(free);
assert(c.EstimOpt.HessEstFix == 3 && all(isfinite(q)) && max(abs(q-1)) < .02,'LCMXL, NumGrad = 1 with the default Hessian: HessEstFix used %d (3 expected), %d of %d standard errors, relative to those of the analytical gradient %.3f to %.3f.',c.EstimOpt.HessEstFix,sum(isfinite(q)),sum(free),min(q),max(q));
F.NumGrad = 0; O.HessianApproximation = 'lbfgs'; l = estimate(held.bhat,J,R,F,O,[]); p = l.std(free)./held.std(free);
assert(l.EstimOpt.HessEstFix == 5 && all(isfinite(p)) && max(abs(p-1)) < .02,'LCMXL, L-BFGS with the default Hessian: HessEstFix used %d (5 expected), %d of %d standard errors, relative to those of BFGS %.3f to %.3f.',l.EstimOpt.HessEstFix,sum(isfinite(p)),sum(free),min(p),max(p));
[J,R,F,O] = prepare(I,E); F.HessEstFix = 0; O.OutputFcn = @(x,values,state) strcmp(state,'iter') && values.iteration >= 3; s = estimate(b,J,R,F,O,[]);
assert(s.exitf == -1 && s.EstimOpt.HessEstFix == 5,'LCMXL, stopped by an output function: exit flag %d, HessEstFix used %d (5 expected).',s.exitf,s.EstimOpt.HessEstFix);
fprintf('LCMXL_OPTIMIZER_HESSIAN_PASS relative standard errors: ConstVarActive = 1 %.4f to %.4f, NumGrad = 1 %.4f to %.4f, L-BFGS %.4f to %.4f\n',min(ratio),max(ratio),min(q),max(q),min(p),max(p));
end

%% Dist = 2 with the BHHH Hessian of the trust-region algorithm
function part_kinks()
[I,E,b] = choices(); E.Dist = [0 2 1]; [J,R,F,O] = prepare(I,E); O.Algorithm = 'trust-region';
for hessian = {'user-supplied','off'}
    O.Hessian = hessian{1}; F.HessEstFix = 1; one = estimate(b,J,R,F,O,2); F.HessEstFix = 0; r = estimate(b,J,R,F,O,2);
    assert(r.EstimOpt.HessEstFix == 0 && all(isfinite(r.std)) && max(abs(r.std./one.std-1)) < 1e-4,'LCMXL, Dist = 2 with trust-region, Hessian %s: HessEstFix used %d (0 expected), %d of %d standard errors.',hessian{1},r.EstimOpt.HessEstFix,sum(isfinite(r.std)),numel(b));
end
fprintf('LCMXL_KINKS_PASS\n');
end

%% The caller's random stream
function part_stream()
[I,E,b] = choices();
for draws = [6 1] % quasi-random; from the global stream itself
    E.Draws = draws; [J,R,F,O] = prepare(I,E);
    rng(20261224,'twister'); expected = rand(1,3);
    rng(20261224,'twister'); drawn = rand; r1 = estimate(b,J,R,F,O,1); drawn(2) = rand; r2 = estimate(b,J,R,F,O,1); drawn(3) = rand;
    assert(isequal(drawn,expected),'LCMXL, Draws = %d: the caller''s random stream was changed (drew %s, expected %s).',draws,mat2str(drawn,6),mat2str(expected,6));
    assert(isequal(r1.err,r2.err) && isequal(r1.bhat,r2.bhat) && isequal(r1.PClass,r2.PClass),'LCMXL, Draws = %d: two identical calls gave different results.',draws);
    own = RandStream('mrg32k3a','Seed',5); before = RandStream.setGlobalStream(own); putStream = onCleanup(@() RandStream.setGlobalStream(before)); % a caller with a stream of his or her own
    own.Substream = 3; expected = rand(1,2); own.Substream = 3; drawn = rand; estimate(b,J,R,F,O,1); drawn(2) = rand;
    assert(RandStream.getGlobalStream == own && isequal(drawn,expected),'LCMXL, Draws = %d: the caller''s own stream object is not the global stream any more, or its state has changed.',draws);
    clear putStream
end
fprintf('LCMXL_RANDOM_STREAM_PASS\n');
end

%% Class-membership covariates that are empty in the rows of skipped choice tasks
function part_skipped()
[I,E,b] = choices(); rng(17,'twister'); I.Xc = repelem(randn(E.NP,1),E.NAlt*E.NCT,1); b = [b;.2];
skipped = false(E.NCT,E.NP); skipped(1,1:3:end) = true; skipped(4,2:3:end) = true;
I.MissingInd = double(repelem(skipped(:),E.NAlt,1)); I.Y(I.MissingInd == 1) = NaN;
K = I; K.Xc(I.MissingInd == 1) = NaN;
[J,R,F,O] = prepare(I,E); full = estimate(b,J,R,F,O,3);
[J,R,F,O] = prepare(K,E); r = estimate(b,J,R,F,O,3);
assert(all(isfinite(r.INPUT.XXc),'all') && isequal(r.bhat,full.bhat) && r.LL == full.LL,'LCMXL with empty covariates in the rows of skipped choice tasks: LL %.6f, with values in every row %.6f.',r.LL,full.LL);
fprintf('LCMXL_SKIPPED_ROWS_PASS LL %.6f\n',r.LL);
end

%% The returned options used again
function part_dist()
[I,E,b] = choices(); E.Dist = [0 0 1 1 0 0]; [J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,0); F.Dist = r.EstimOpt.Dist; again = estimate(b,J,R,F,O,0);
assert(isequal(size(F.Dist),[3 2]) && again.LL == r.LL && isequal(again.EstimOpt.Dist,r.EstimOpt.Dist),'LCMXL, Dist as a matrix: LL %.6f, as a vector %.6f.',again.LL,r.LL);
fprintf('LCMXL_DIST_MATRIX_PASS LL %.6f\n',r.LL);
end

%% Options and starting values that cannot be used
function part_checks()
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); ids = {'',''};
R.LC.bhat = [b(1:6);.1;.1;.1;.3;.3]; % results of LC with three classes
try, estimate([],J,R,F,O,0); catch problem, ids{1} = problem.identifier; end
F.HessEstFix = 6;
try, estimate(b,J,R,F,O,0); catch problem, ids{2} = problem.identifier; end
assert(isequal(ids,{'LCMXL:StartingValues','LCMXL:HessEstFix'}),'LCMXL: expected the errors LCMXL:StartingValues and LCMXL:HessEstFix, got "%s" and "%s".',ids{:});
fprintf('LCMXL_CHECKS_PASS\n');
end

%% The analytical gradient where LCMXL used the numerical one
function part_gradient()
examples = {'unavailable alternatives',true,struct();'lognormal in one class only',false,struct('Dist',[0 0 1 0 0 0]);'two monetary attributes',false,struct('WTP_space',2,'WTP_matrix',3,'Dist',[0 1 1])};
for k = 1:3
    [I,E,b] = choices(examples{k,2}); [J,R,F,O] = prepare(I,E); f = examples{k,3}; for name = fieldnames(f)', F.(name{1}) = f.(name{1}); end
    r = estimate(b,J,R,F,O,0); num = zeros(E.NP,numel(b));
    fun = @(x) LL_lcmxl(r.INPUT.YY,r.INPUT.XXa,r.INPUT.XXc,r.INPUT.Xs,r.err,r.EstimOpt,x); [~,g] = fun(b);
    for i = 1:numel(b), h = zeros(numel(b),1); h(i) = 1e-5*max(1,abs(b(i))); num(:,i) = (fun(b+h)-fun(b-h))/(2*h(i)); end
    gap = max(abs(g-num),[],'all')/max(abs(num),[],'all');
    assert(r.EstimOpt.NumGrad == 0 && gap < 1e-6,'LCMXL, %s: NumGrad %d, analytical gradient differs from central differences by %.1e.',examples{k,1},r.EstimOpt.NumGrad,gap);
end
[I,E,b] = choices(true); [J,R,F,O] = prepare(I,E); F.HessEstFix = 0; r = estimate(b,J,R,F,O,[]);
assert(all(isfinite(r.std)) && r.EstimOpt.HessEstFix == 0,'LCMXL, unavailable alternatives with the default Hessian: %d of %d standard errors.',sum(isfinite(r.std)),numel(b));
fprintf('LCMXL_GRADIENT_PASS largest difference from central differences %.1e\n',gap);
end

%% A coefficient without variation in the model with correlations
function part_dispersion()
[I,E,b] = choices(); K = 3; C = 2; E.Dist = [-1 0 1]; [J,R,F,O] = prepare(I,E);
d = estimate(b,J,R,F,O,10); assert(isequal(d.DetailsV(1,[1 5]),[0 0]) && all(isnan(d.DetailsV(1,[3 7]))),'LCMXL_d, Dist = -1: st. deviation of the constant coefficient %s.',mat2str(d.DetailsV(1,[1 5]),3));
R.LCMXL_d = d; F.FullCov = 1; F.HessEstFix = 0; r = estimate([],J,R,F,O,[]);
held = [K*C+(1:3),K*C+6+(1:3)]; free = setdiff(1:numel(r.bhat),held); % the first column of the two factors holds the first row as well
assert(all(r.bhat(held) == 0) && all(isfinite(r.std(free))) && r.stats(9) == numel(free),'LCMXL, Dist = -1 with correlations: loadings of the constant coefficient %s, %d of %d standard errors, k = %d.',mat2str(r.bhat(held)',3),sum(isfinite(r.std(free))),numel(free),r.stats(9));
F.Dist = [0 -1 1]; L = [.5;.2;.1;.5;.1;.3]; zero = L; zero([2 4 5]) = 0; R = rmfield(R,'LCMXL_d'); % column-packed factor; row and column of the second coefficient
a = estimate([b(1:K*C);L;L;b(end)],J,R,F,O,0); z = estimate([b(1:K*C);zero;zero;b(end)],J,R,F,O,0);
assert(a.LL == z.LL && isequal(a.bhat,z.bhat),'LCMXL, Dist = -1 with loadings in the starting values: LL %.6f, without them %.6f.',a.LL,z.LL);
fprintf('LCMXL_CONSTANT_CORRELATED_PASS LL %.6f, %d free parameters\n',r.LL,numel(free));
end

%% Symmetry of the robust covariance
function part_robust()
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); F.RobustStd = 1; F.HessEstFix = 5;
r = estimate(b,J,R,F,O,[]);
assert(isequal(r.ihess,r.ihess') && all(isfinite(r.std)),'LCMXL, RobustStd = 1: the covariance matrix is not symmetric (largest difference %.1e).',max(abs(r.ihess-r.ihess'),[],'all'));
fprintf('LCMXL_ROBUST_SYMMETRIC_PASS\n');
end

%% Number of parameters with an attribute that has no effect
function part_flat()
[I,E,b] = choices(); I.Xa(:,2) = 0; [J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,3); none = [2 5 8 11];
assert(isequal(find(isnan(r.std))',none) && r.stats(9) == numel(b) && abs(r.stats(5)-(2*numel(b)-2*r.LL)/r.stats(7)) < 1e-12,'LCMXL with an attribute without effect: k = %d (%d expected), AIC/n %.6f.',r.stats(9),numel(b),r.stats(5));
fprintf('LCMXL_FLAT_PARAMETERS_PASS k = %d\n',r.stats(9));
end

%% The call with three arguments
function part_syntax()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); O.MaxIter = 3; full = estimate(b,J,R,F,O,3); message = '';
B_backup = b; [~,r] = evalc('LCMXL(J,F,O)');
B_backup = []; try, evalc('LCMXL(J,F,O)'); catch problem, message = problem.message; end
assert(isequal(r.bhat,full.bhat) && r.LL == full.LL && contains(message,'No starting values available'),'LCMXL(INPUT,EstimOpt,OptimOpt): LL %.6f, with Results_old %.6f; without starting values: "%s".',r.LL,full.LL,message);
fprintf('LCMXL_SYNTAX_PASS LL %.6f\n',r.LL);
end

%% A matrix in the global backup of starting values
function part_backup()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); O.MaxIter = 1; L = [.5;.2;.1;.5;.1;.3]; %#ok<ASGLU>
for full = [0 1]
    F.FullCov = full; if full, b = [b(1:6);L;L;b(end)]; end
    B_backup = repmat(b,1,4); [~,r] = evalc('LCMXL(J,R,F,O)');
    B_backup = b; [~,s] = evalc('LCMXL(J,R,F,O)');
    assert(numel(r.b0_old) == numel(b) && ~isequal(r.b0_old(:),b) && isequal(s.b0_old(:),b),'LCMXL, FullCov = %d, with a matrix in B_backup: %d starting values for %d parameters.',full,numel(r.b0_old),numel(b));
end
fprintf('LCMXL_BACKUP_PASS\n');
end

%% Held parameters with the trust-region algorithm
function part_held()
[I,E,b] = choices(); b(2) = b(2)+.3; [J,R,F,O] = prepare(I,E); F.BActive = ones(1,numel(b)); F.BActive(2) = 0;
quasi = estimate(b,J,R,F,O,[]); O.Algorithm = 'trust-region'; O.Hessian = 'off';
r = estimate(b,J,R,F,O,20); stay = estimate(quasi.bhat,J,R,F,O,[]);
assert(r.bhat(2) == b(2) && stay.bhat(2) == b(2) && abs(stay.LL-quasi.LL) < 1e-6,'LCMXL, trust-region: a parameter held at %.4f ends at %.4f; LL from the quasi-Newton solution %.6f (%.6f).',b(2),r.bhat(2),stay.LL,quasi.LL);
fprintf('LCMXL_HELD_TRUST_REGION_PASS LL %.6f, quasi-Newton %.6f\n',r.LL,quasi.LL);
end

%% Parameters that are exactly zero and an attribute without effect
function part_zero()
[I,E,b] = choices(); I.Xa(:,2) = 0; E.Dist = [-1 0 1]; [J,R,F,O] = prepare(I,E); F.HessEstFix = 0; none = [2 5 8 11]; held = [7 10];
for start = [0 1]
    c = b; if start == 0, c(none) = 0; end
    r = estimate(c,J,R,F,O,10); missing = find(isnan(r.std))'; expected = sort([none held]);
    assert(isequal(missing,expected) && r.stats(9) == numel(b)-2,'LCMXL, an attribute without effect and a constant coefficient: no standard errors at %s (%s expected), k = %d.',mat2str(missing),mat2str(expected),r.stats(9));
end
I.Y = I.Y(1:300); I.Xa = I.Xa(1:300,2:3); E.NP = 20; E.NRep = 2; E.Dist = [0 1]; none = [1 3 5 7]; % the numerical Hessian takes long: a small model, not estimated
[J,R,F,O] = prepare(I,E); F.HessEstFix = 3; r = estimate(b([2 3 5 6 8 9 11 12 13]),J,R,F,O,0);
assert(isequal(find(r.EstimOpt.BLimit),none),'LCMXL, the numerical Hessian: %s taken for parameters without effect (%s expected).',mat2str(find(r.EstimOpt.BLimit)),mat2str(none));
fprintf('LCMXL_ZERO_PARAMETERS_PASS\n');
end

%% Helpers
function [I,E,b] = choices(missing)
% Synthetic choices of two latent classes with three normally distributed coefficients in
% each (the third one, of minus the cost, is lognormal in the model). b is the parameter
% vector of the model without correlations: [means by class; st. deviations by class;
% class membership], used as starting values. missing = true: the last alternative is
% unavailable in about a third of the choice tasks and every second respondent skips a task.
% missing = 'even': four alternatives in six choice tasks, the second and the third of them
% unavailable in the odd tasks.
rng(6,'twister'); N = 100; T = 5; A = 3; K = 3; even = nargin > 0 && ischar(missing);
if even, T = 6; A = 4; end
X = zeros(A,T,N,K); X(1:A-1,:,:,1) = randi([0 1],A-1,T,N); X(1:A-1,:,:,2) = randn(A-1,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; S = [.5 .4;.4 .5;.3 .3]; theta = .3; Y = zeros(A,T,N); M = false(A,T,N);
if even, M(2:3,1:2:T,:) = true;
elseif nargin > 0 && missing, M(A,rand(T,N) < 1/3) = true; for n = 1:2:N, M(:,2+mod(n,T-1),n) = true; end, end
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); a = B(:,c)+S(:,c).*randn(K,1); a(3) = B(3,c)*exp(S(3,c)*randn);
    u = reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(A,T))); u(M(:,:,n)) = -Inf;
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
Y(M) = NaN;
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if any(M(:)), I.MissingInd = double(M(:)); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'WTP_space',0,'FullCov',0,'Dist',[0 0 1],'NRep',20,'Drawskeep',1);
M = B; M(3,:) = log(M(3,:));
b = [M(:);S(:);theta];
end

function start = initialValues(text)
% The vector in the printed line "Initial values: [...]" (two significant digits).
values = regexp(text,'Initial values: \[([^\]]*)\]','tokens','once');
start = sscanf(values{1},'%f');
end

function [I,R,E,O] = prepare(I,E)
if ~isfield(E,'Display'), E.Display = 0; end
if ~isfield(E,'OutputDir'), E.OutputDir = tempdir; end
E.SaveTxtOutput = 0; E.ProjectName = 'test_lcmxl_options'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
if E.ConstVarActive == 0, [~,R.MNL] = evalc('MNL(I,R,E,O)'); end % with constraints MNL would ask for its own BActive
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LCMXL from the starting values b ([] = the model's own); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; name = 'LCMXL_d'; if E.FullCov == 1, name = 'LCMXL'; end
if ~isempty(b), R.(name).b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LCMXL(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function [nll,posterior,scores] = directLCMXL(I,E,b,err,Dist)
% Minus simulated log-likelihood of every respondent of the model without correlations,
% from the draws of the model (rows: coefficients by class, columns: draws by respondent);
% posterior class probabilities and posterior means of the coefficients (N x K).
% b = [means K x C; st. deviations K x C; class membership]; Dist: K x C, -1 constant,
% 0 normal, 1 lognormal, 2 normal censored at zero.
N = E.NP; T = E.NCT; A = E.NAlt; C = E.NClass; R = E.NRep; K = size(I.Xa,2);
m = reshape(b(1:K*C),K,C); s = reshape(b(K*C+(1:K*C)),K,C); share = [1/(1+exp(-b(end))),1/(1+exp(b(end)))];
nll = zeros(N,1); posterior = zeros(N,C); scores = zeros(N,K);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); P = zeros(1,C); means = zeros(K,C);
    for c = 1:C
        a = m(:,c)+s(:,c).*err((c-1)*K+(1:K),(n-1)*R+(1:R)); d = Dist(:,c);
        a(d == -1,:) = repmat(m(d == -1,c),1,R); a(d == 1,:) = exp(a(d == 1,:)); a(d == 2,:) = max(a(d == 2,:),0);
        p = ones(1,R);
        for t = 1:T
            r = rows((t-1)*A+(1:A)); y = I.Y(r); ok = ~isnan(y);
            if ~any(ok), continue, end
            u = exp(I.Xa(r(ok),:)*a); u = u./sum(u,1); y = y(ok); p = p.*u(y == 1,:);
        end
        P(c) = mean(p); means(:,c) = a*p'/sum(p);
    end
    nll(n) = -log(P*share'); posterior(n,:) = P.*share/(P*share'); scores(n,:) = (means*posterior(n,:)')';
end
end

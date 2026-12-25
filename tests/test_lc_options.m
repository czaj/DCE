function test_lc_options(parts)
% LC: options that stopped the model, were ignored or were mixed up (synthetic data, seconds).
% 'start'  starting values from MNL with scale covariates (INPUT.Xs): the MNL estimates
%          [attributes; scale] were repeated by class, while LC takes the attributes of all
%          classes first and the scale parameters of all classes after them, so attribute
%          coefficients started from scale estimates and the other way round.
% 'bactive'  EstimOpt.BActive together with EstimOpt.BActiveClass: the parameter that was to
%          be held at its starting value was estimated, and reported without a standard
%          error. It stays at its starting value; the likelihood equals a direct computation. A
%          coefficient that is equal in all classes is held also if BActive has the zero in the
%          place of the second class only (it was estimated).
% 'constvaractive'  EstimOpt.ConstVarActive = 1 (fmincon with equality constraints): LC stopped
%          before the estimation (the fmincon options have no HessUpdate property), and the
%          constraints held the parameters with BActive = 0 at zero instead of their starting
%          values. The result equals the one of fminunc with the same BActive.
% 'nomnl0'  Results_old without the constants-only model of DataCleanDCE (MNL0), starting
%          values given: LC stopped after the estimation. The two statistics that need the
%          model (LL at constants, McFadden's pseudo-R2) are NaN, everything else is there, also
%          in the table (which had none of the fit statistics).
% 'oneclass'  EstimOpt.NClass = 1 stopped after the estimation with an unrelated message;
%          it is refused at the start with the error LC:NClass.
% 'trialpoints'  a trial point of the optimizer without a finite likelihood (here: an attribute
%          in units a thousand times smaller, so that the first step is far too long) stopped
%          LC: "Supplied function ... returned NaN". The optimizer now rejects such points and
%          goes on (Results.RejectedEvaluations counts them, a warning says so, and another one if
%          it stopped before the maximum, as here); starting values without a finite likelihood
%          stop with the error LC:NonFiniteStart, also with RealMin = 1 and a numerical gradient,
%          where NaN became the logarithm of realmin and the starting values were returned as the
%          solution.
% 'unused'  covariates of means (INPUT.Xm), which LC does not have: with given starting values
%          they were ignored without a word, with starting values from MNL the model stopped
%          with "Run correct MNL options". Now a warning and an error that names the reason.
% 'hessian'  standard errors when the Hessian the optimizer returns (HessEstFix = 0, the default)
%          is not the observed one: with NumGrad = 1, and with BActive and missing choice tasks,
%          where LC takes the numerical gradient itself, fminunc differenced a gradient that is a
%          finite difference (no standard errors, or wrong ones); with ConstVarActive = 1 fmincon
%          returned its quasi-Newton approximation; with L-BFGS fminunc returns none and LC
%          stopped after the estimation. They equal those of the numerical Hessian. The same when an
%          output function of the user stops fminunc, which then returns no Hessian either.
% 'robust'  EstimOpt.RobustStd = 1: the sandwich covariance (Results.ihess) was symmetric only up
%          to rounding, so with an ill-conditioned Hessian the simulation of the class shares
%          failed and their standard errors were missing without a word. It is symmetric.
% 'em'     the EM algorithm (EstimOpt.EM = 1) with held parameters (BActive): the vector of the
%          whole model was given to the MNL of every class and to the class-membership model, so
%          holding a coefficient of class 1 held it in every class, and holding any other one
%          stopped LC ("... the gradient should have 3 elements"). EM leaves the held parameter
%          and only that one at its starting value, raises the likelihood and stays at the
%          solution of the direct estimation; EMMaxIter = n runs n iterations (it ran n-1). The same
%          with the trust-region algorithm and the Hessian it builds itself (EM stopped).
% 'skipped'  covariates of class membership that are empty (NaN) in the rows of skipped choice
%          tasks: they were read from the first row of every respondent, so LC stopped if a first
%          choice task was skipped. The result is the one with the values given in every row.
% 'checks'  EstimOpt.HessEstFix = 6 stopped LC after the estimation ("Unrecognized field name
%          "hess""): now the error LC:HessEstFix at the start; starting values of a wrong length
%          were dropped without a word when Display = 0.
% 'trustregion'  OptimOpt.Algorithm = 'trust-region' with missing choice tasks: LC switched the
%          user-supplied gradient off and fminunc refused to start. It uses the numerical gradient
%          with the BHHH Hessian; from the solution of the quasi-Newton algorithm it does not move.
% 'syntax'  the call without earlier results that the header documents, LC(INPUT,EstimOpt,OptimOpt),
%          stopped with an error about a property of the optimizer options. It works; the
%          starting values then come from the backup, or the error says that there are none.
% 'backup'  GWMNL leaves a matrix in the global B_backup, one column per respondent. With as many
%          rows as LC has parameters it was taken for starting values and LC stopped. It is not
%          used; a vector of the right length is.
% 'held'   trust-region with the Hessian it builds itself did not hold a parameter with
%          BActive = 0: it moved, and the table showed it as held. It stays at its starting
%          value, and the solution is that of the quasi-Newton algorithm.
% 'zero'   an attribute without any effect (it never varies) gets no standard errors, the other
%          parameters keep theirs. With the default Hessian they had none if a coefficient of that
%          attribute started at 0, or if another parameter was held at 0: fminunc differences with
%          a step of 0 for a parameter that is exactly 0 and returns NaN. With the numerical Hessian
%          (HessEstFix = 3) they had none either: the cross terms of a parameter without effect are
%          rounding noise, not 0.
if nargin < 1, parts = {'start','bactive','constvaractive','nomnl0','oneclass','trialpoints','unused','hessian','robust','em','skipped','checks','trustregion','syntax','backup','held','zero'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Starting values from MNL with scale covariates
function part_start()
[I,E] = choices(1); K = 3; C = 2;
[I,R,E,O] = prepare(I,E);
mnl = R.MNL.bhat(:);
assert(all(mnl(1:K) > 0) && mnl(K+1) < 0,'The example needs positive attribute coefficients and a negative scale coefficient in MNL.');
rng(7,'twister'); r = estimate([],I,R,E,O,0);
start = r.b0_old(:); jitter = r.EstimOpt.jitter1;
attributes = reshape(start(1:K*C),K,C)./mnl(1:K); scale = start(K*C+(1:C))/mnl(K+1);
assert(all(attributes(:) >= 0 & attributes(:) <= jitter) && all(scale >= 0 & scale <= jitter),...
    'LC, starting values from MNL with Xs: start/MNL should lie in [0,%.1f]; attributes %s, scale %s.',jitter,mat2str(attributes,3),mat2str(scale',3));
fprintf('LC_START_SCALE_PASS start/MNL: attributes %s, scale %s\n',mat2str(attributes,3),mat2str(scale',3));
end

%% A parameter held at its starting value, another one equal in both classes
function part_bactive()
[I,E,b] = choices(0); E.BActiveClass = [1 0 1]; b(5) = b(2); b(1) = .8;
[I,R,E,O] = prepare(I,E);
free = estimate(b,I,R,E,O,[]);
E.BActive = ones(1,numel(b)); E.BActive(1) = 0;
[r,text] = estimate(b,I,R,E,O,[]);
assert(r.DetailsA(1,1) == b(1) && isnan(r.DetailsA(1,3)),'LC, BActive with BActiveClass: the held parameter is %.6f (start %.6f), its standard error %g.',r.DetailsA(1,1),b(1),r.DetailsA(1,3));
assert(r.DetailsA(2,1) == r.DetailsA(2,5) && ~contains(text,'not currently support'),'LC, BActive with BActiveClass: the second coefficient must be equal in both classes, without a message that the combination is not supported.');
full = [reshape(r.DetailsA(:,1:4:end),[],1);reshape(r.DetailsV(:,1:4:end-4),[],1)];
LL = -sum(directLC(I,r.EstimOpt,full));
assert(abs(r.LL-LL) < 1e-9*abs(LL) && r.LL < free.LL && r.LL > free.LL-5,'LC, BActive with BActiveClass: LL %.6f, direct %.6f, without BActive %.6f.',r.LL,LL,free.LL);
assert(all(isfinite(r.std(2:end))) && r.stats(9) == numel(b)-2,'LC, BActive with BActiveClass: standard errors of the free parameters or the number of parameters (%d).',r.stats(9));
E.BActive = ones(1,numel(b)); E.BActive(5) = 0; s = estimate(b,I,R,E,O,[]);
assert(s.DetailsA(2,1) == b(2) && s.DetailsA(2,5) == b(2) && isnan(s.DetailsA(2,3)) && s.stats(9) == numel(b)-2,'LC, BActive with BActiveClass: a coefficient equal in both classes and held in the second one is %.6f (start %.6f).',s.DetailsA(2,1),b(2));
fprintf('LC_BACTIVE_BACTIVECLASS_PASS LL %.6f (%.6f without BActive)\n',r.LL,free.LL);
end

%% Equality constraints (fmincon)
function part_constvaractive()
[I,E,b] = choices(0); b(1) = .8; active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active;
held = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R1,F,O] = prepare(I,E); R1.MNL = R.MNL; F.BActive = active;
assert(isa(O,'optim.options.Fmincon'),'DataCleanDCE should return fmincon options for ConstVarActive = 1.');
r = estimate(b,J,R1,F,O,[]);
assert(abs(r.bhat(1)-b(1)) < 1e-8 && isnan(r.std(1)),'LC, ConstVarActive = 1: the held parameter is %.6f, its starting value %.6f.',r.bhat(1),b(1));
assert(abs(r.LL-held.LL) < 1e-4 && max(abs(r.bhat-held.bhat)) < 1e-2,'LC, ConstVarActive = 1: LL %.6f, with fminunc and the same BActive %.6f; estimates differ by %.2g.',r.LL,held.LL,max(abs(r.bhat-held.bhat)));
assert(all(isfinite(r.std(2:end))) && r.stats(9) == numel(b)-1,'LC, ConstVarActive = 1: standard errors of the free parameters or the number of parameters.');
fprintf('LC_CONSTVARACTIVE_PASS LL %.6f, held parameter %.6f\n',r.LL,r.bhat(1));
end

%% Results_old without MNL0
function part_nomnl0()
[I,E,b] = choices(0);
[I,R,E,O] = prepare(I,E);
with = estimate(b,I,R,E,O,[]);
r = estimate(b,I,rmfield(R,'MNL0'),E,O,[]);
assert(isequal(r.bhat,with.bhat) && isequaln(r.std,with.std),'LC without Results_old.MNL0: estimates or standard errors differ.');
assert(all(isnan(r.stats(2:3))) && isequal(r.stats([1 4:9]),with.stats([1 4:9])),'LC without Results_old.MNL0: LL at constants and McFadden''s pseudo-R2 should be NaN, the other statistics as with it.');
out = tempname; mkdir(out); tidy = onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
E.Display = 1; E.OutputDir = out; r = estimate(b,I,rmfield(R,'MNL0'),E,O,[]);
first = r.R_out(:,1); first(~cellfun(@ischar,first)) = {''}; row = @(name) r.R_out{strcmp(first,name),2};
assert(isequal(row('LL at convergence'),r.LL) && isequal(row('k (parameters)'),numel(b)) && isempty(row('LL at constant(s) only')),'LC without Results_old.MNL0: the table has no log-likelihood or number of parameters.');
fprintf('LC_NO_MNL0_PASS LL %.6f\n',r.LL);
end

%% One class
function part_oneclass()
[I,E,b] = choices(0); E.NClass = 1; id = '';
[I,R,E,O] = prepare(I,E);
try
    estimate(b(1:3),I,R,E,O,[]);
catch problem
    id = problem.identifier;
end
assert(strcmp(id,'LC:NClass'),'LC with NClass = 1: expected the error LC:NClass, got "%s".',id);
fprintf('LC_ONE_CLASS_PASS\n');
end

%% Trial points and starting values without a finite likelihood
function part_trialpoints()
[I,E,b] = choices(0);
[I,R,E,O] = prepare(I,E);
good = estimate(b,I,R,E,O,[]);
J = I; J.Xa(:,3) = 1000*J.Xa(:,3); start = b; start([3 6]) = b([3 6])/1000; % the same model with the third attribute in other units
first = estimate(start,J,R,E,O,0);
[r,text] = estimate(start,J,R,E,O,[]);
assert(good.RejectedEvaluations == 0 && r.RejectedEvaluations > 0 && contains(text,'without a finite likelihood were rejected'),'LC: %d trial points rejected with the attribute in other units (some and a warning expected), %d with the original one (none expected).',r.RejectedEvaluations,good.RejectedEvaluations);
assert(r.LL > good.LL-.01 || contains(text,'stopped before the maximum'),'LC with a badly scaled attribute: no warning that the optimizer stopped %.2f log-likelihood points below the maximum.',good.LL-r.LL);
assert(all(isfinite(r.bhat)) && r.LL > first.LL && r.LL <= good.LL+1e-6,'LC with a badly scaled attribute: LL %.6f, at the starting values %.6f, at the optimum in the original units %.6f.',r.LL,first.LL,good.LL);
id = '';
try
    estimate(1e4*ones(size(b)),I,R,E,O,[]);
catch problem
    id = problem.identifier;
end
assert(strcmp(id,'LC:NonFiniteStart'),'LC, starting values without a finite likelihood: expected the error LC:NonFiniteStart, got "%s".',id);
[K,F,start] = choices(0); skipped = false(F.NCT,F.NP); skipped(2,1:3:end) = true; start(3) = NaN; id = '';
K.MissingInd = double(repelem(skipped(:),F.NAlt,1)); K.Y(K.MissingInd == 1) = NaN; [K,S,F,P] = prepare(K,F); F.RealMin = 1;
try, estimate(start,K,S,F,P,[]); catch problem, id = problem.identifier; end
assert(strcmp(id,'LC:NonFiniteStart'),'LC, NaN in the starting values with RealMin = 1 and a numerical gradient: expected the error LC:NonFiniteStart, got "%s".',id);
fprintf('LC_TRIAL_POINTS_PASS LL %.6f from %.6f after %d rejected trial points (optimum %.6f)\n',r.LL,first.LL,r.RejectedEvaluations,good.LL);
end

%% Inputs that LC does not use
function part_unused()
[I,E,b] = choices(0); rng(15,'twister'); I.Xm = repelem(randn(E.NP,1),E.NAlt*E.NCT,1);
[I,R,E,O] = prepare(I,E);
[r,text] = estimate(b,I,R,E,O,0);
assert(contains(text,'INPUT.Xm') && numel(r.bhat) == numel(b),'LC with INPUT.Xm: no warning that the covariates of means are not used.');
message = '';
try
    estimate([],I,R,E,O,0);
catch problem
    message = problem.message;
end
assert(contains(message,'INPUT.Xm'),'LC with INPUT.Xm, starting values from MNL: the error should name the reason, it says "%s".',message);
fprintf('LC_UNUSED_INPUT_PASS\n');
end

%% Standard errors when the optimizer does not return the observed Hessian
function part_hessian()
[I,E,b] = choices(0); active = ones(1,numel(b)); active(2) = 0;
[J,R,F,O] = prepare(I,E); F.HessEstFix = 3; reference = estimate(b,J,R,F,O,[]);
F.HessEstFix = 0; F.NumGrad = 1; check('NumGrad = 1',estimate(reference.bhat,J,R,F,O,[]),reference,3);
F.NumGrad = 0; for name = {'lbfgs',{'lbfgs',7}}, P = O; P.HessianApproximation = name{1}; check('L-BFGS',estimate(reference.bhat,J,R,F,P,[]),reference,5); end
P = O; P.OutputFcn = @(x,values,state) strcmp(state,'iter') && values.iteration >= 3; s = estimate(b,J,R,F,P,[]);
assert(s.exitf == -1 && s.EstimOpt.HessEstFix == 5 && s.LL < reference.LL,'LC, stopped by an output function: exit flag %d, HessEstFix used %d (5 expected).',s.exitf,s.EstimOpt.HessEstFix);
[J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 3; reference = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 0; check('ConstVarActive = 1',estimate(reference.bhat,J,R,F,O,[]),reference,5);
E.ConstVarActive = 0; skipped = false(E.NCT,E.NP); skipped(2,1:3:end) = true; skipped(4,2:3:end) = true;
I.MissingInd = double(repelem(skipped(:),E.NAlt,1)); I.Y(I.MissingInd == 1) = NaN;
[J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 3; reference = estimate(b,J,R,F,O,[]);
F.HessEstFix = 0; check('BActive with missing choice tasks',estimate(reference.bhat,J,R,F,O,[]),reference,3);
end

function check(name,r,reference,used)
free = isfinite(reference.std); ratio = r.std(free)./reference.std(free);
assert(r.EstimOpt.HessEstFix == used && all(isfinite(ratio)) && max(abs(ratio-1)) < .01,...
    'LC, %s: HessEstFix used %d (%d expected), %d of %d standard errors, relative to the numerical Hessian %.3f to %.3f.',name,r.EstimOpt.HessEstFix,used,sum(isfinite(ratio)),numel(ratio),min(ratio),max(ratio));
fprintf('LC_OPTIMIZER_HESSIAN_PASS %s: standard errors relative to the numerical Hessian %.4f to %.4f\n',name,min(ratio),max(ratio));
end

%% EM algorithm with parameters held at their starting values
function part_em()
[I,E,b] = choices(1); n = numel(b); b(1) = .8; names = {'coefficient of class 1','coefficient of class 2','scale of class 2','class membership'};
[J,R,F,O] = prepare(I,E); at = [1 5 8 9]; gap = zeros(1,4);
for k = 1:4
    F.EM = 0; F.BActive = ones(1,n); F.BActive(at(k)) = 0; direct = estimate(b,J,R,F,O,[]); first = estimate(b,J,R,F,O,0);
    F.EM = 1; F.EMPolishMaxIter = 0; F.EMMaxIter = 20; r = estimate(b,J,R,F,O,[]); stay = estimate(direct.bhat,J,R,F,O,[]); gap(k) = direct.LL-stay.LL;
    assert(r.bhat(at(k)) == b(at(k)) && nnz(r.bhat == b) == 1,'LC, EM with a held %s: parameters %s kept their starting values, %d expected.',names{k},mat2str(find(r.bhat == b)'),at(k));
    assert(r.LL > first.LL+1 && ~r.EM.LLdecreased && abs(gap(k)) < 1e-4,'LC, EM with a held %s: LL %.6f from %.6f; started at the solution of the direct estimation %.6f (%.6f).',names{k},r.LL,first.LL,stay.LL,direct.LL);
end
trust = O; trust.Algorithm = 'trust-region'; trust.Hessian = 'off'; F.EMMaxIter = 5;
for k = 1:4
    F.BActive = ones(1,n); F.BActive(at(k)) = 0; r = estimate(b,J,R,F,trust,[]); s = estimate(b,J,R,F,O,[]);
    assert(r.bhat(at(k)) == b(at(k)) && abs(r.LL-s.LL) < 1e-2,'LC, EM with a held %s and trust-region: it ends at %.4f (start %.4f), LL %.6f, quasi-Newton %.6f.',names{k},r.bhat(at(k)),b(at(k)),r.LL,s.LL);
end
F.EMMaxIter = 3; r = estimate(b,J,R,F,O,[]);
assert(r.EM.iterations == 3 && r.EM.hitMaxIter && numel(r.EM.LLtrace) == 4,'LC, EMMaxIter = 3: %d iterations.',r.EM.iterations);
fprintf('LC_EM_BACTIVE_PASS direct estimation minus EM started there: %s\n',mat2str(gap,2));
end

%% Class-membership covariates that are empty in the rows of skipped choice tasks
function part_skipped()
[I,E,b] = choices(0); rng(17,'twister'); I.Xc = repelem(randn(E.NP,1),E.NAlt*E.NCT,1); b = [b;.2];
skipped = false(E.NCT,E.NP); skipped(1,1:3:end) = true; skipped(4,2:3:end) = true;
I.MissingInd = double(repelem(skipped(:),E.NAlt,1)); I.Y(I.MissingInd == 1) = NaN;
K = I; K.Xc(I.MissingInd == 1) = NaN;
[J,R,F,O] = prepare(I,E); full = estimate(b,J,R,F,O,5);
[J,R,F,O] = prepare(K,E); r = estimate(b,J,R,F,O,5);
assert(all(isfinite(r.INPUT.XXc),'all') && isequal(r.bhat,full.bhat) && r.LL == full.LL,'LC with empty covariates in the rows of skipped choice tasks: LL %.6f, with values in every row %.6f.',r.LL,full.LL);
fprintf('LC_SKIPPED_ROWS_PASS LL %.6f\n',r.LL);
end

%% Options and starting values that cannot be used
function part_checks()
[I,E,b] = choices(0); [J,R,F,O] = prepare(I,E); id = '';
[~,text] = estimate(b(1:5),J,R,F,O,0);
assert(contains(text,'Incorrect no. of starting values'),'LC, Display = 0: no warning that starting values of a wrong length are not used.');
F.HessEstFix = 6;
try, estimate(b,J,R,F,O,0); catch problem, id = problem.identifier; end
assert(strcmp(id,'LC:HessEstFix'),'LC, HessEstFix = 6: expected the error LC:HessEstFix, got "%s".',id);
fprintf('LC_CHECKS_PASS\n');
end

%% Trust-region algorithm with a numerical gradient
function part_trustregion()
[I,E,b] = choices(0); skipped = false(E.NCT,E.NP); skipped(2,1:3:end) = true;
I.MissingInd = double(repelem(skipped(:),E.NAlt,1)); I.Y(I.MissingInd == 1) = NaN;
[J,R,F,O] = prepare(I,E); quasi = estimate(b,J,R,F,O,[]);
O.Algorithm = 'trust-region'; first = estimate(b,J,R,F,O,0); r = estimate(b,J,R,F,O,[]); stay = estimate(quasi.bhat,J,R,F,O,[]);
assert(r.exitf > 0 && r.LL > first.LL+1 && abs(stay.LL-quasi.LL) < 1e-6,'LC, trust-region with missing choice tasks: LL %.6f from %.6f; from the quasi-Newton solution %.6f (%.6f).',r.LL,first.LL,stay.LL,quasi.LL);
fprintf('LC_TRUST_REGION_PASS LL %.6f, quasi-Newton %.6f\n',r.LL,quasi.LL);
end

%% Symmetry of the robust covariance
function part_robust()
[I,E,b] = choices(1); [J,R,F,O] = prepare(I,E); F.RobustStd = 1; F.HessEstFix = 5;
r = estimate(b,J,R,F,O,[]);
assert(isequal(r.ihess,r.ihess') && all(isfinite(r.std)) && all(isfinite(r.PClass([3 7]))),'LC, RobustStd = 1: the covariance matrix is not symmetric (largest difference %.1e).',max(abs(r.ihess-r.ihess'),[],'all'));
fprintf('LC_ROBUST_SYMMETRIC_PASS\n');
end

%% The call with three arguments
function part_syntax()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(0); [J,R,F,O] = prepare(I,E); O.MaxIter = 3; full = estimate(b,J,R,F,O,3); message = '';
B_backup = b; [~,r] = evalc('LC(J,F,O)');
B_backup = []; try, evalc('LC(J,F,O)'); catch problem, message = problem.message; end
assert(isequal(r.bhat,full.bhat) && r.LL == full.LL && contains(message,'No starting values available'),'LC(INPUT,EstimOpt,OptimOpt): LL %.6f, with Results_old %.6f; without starting values: "%s".',r.LL,full.LL,message);
fprintf('LC_SYNTAX_PASS LL %.6f\n',r.LL);
end

%% A matrix in the global backup of starting values
function part_backup()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(0); [J,R,F,O] = prepare(I,E); O.MaxIter = 1; %#ok<ASGLU>
B_backup = repmat(b,1,4); [~,r] = evalc('LC(J,R,F,O)');
B_backup = b'; [~,s] = evalc('LC(J,R,F,O)');
assert(numel(r.b0_old) == numel(b) && ~isequal(r.b0_old(:),b) && isequal(s.b0_old(:),b),'LC with a matrix in B_backup: %d starting values for %d parameters.',numel(r.b0_old),numel(b));
fprintf('LC_BACKUP_PASS\n');
end

%% Held parameters with the trust-region algorithm
function part_held()
[I,E,b] = choices(0); b(2) = b(2)+.3; [J,R,F,O] = prepare(I,E); F.BActive = ones(1,numel(b)); F.BActive(2) = 0;
quasi = estimate(b,J,R,F,O,[]); O.Algorithm = 'trust-region'; O.Hessian = 'off';
r = estimate(b,J,R,F,O,[]); stay = estimate(quasi.bhat,J,R,F,O,[]);
assert(r.bhat(2) == b(2) && stay.bhat(2) == b(2) && r.exitf > 0 && abs(stay.LL-quasi.LL) < 1e-6,'LC, trust-region: a parameter held at %.4f ends at %.4f; LL from the quasi-Newton solution %.6f (%.6f).',b(2),r.bhat(2),stay.LL,quasi.LL);
fprintf('LC_HELD_TRUST_REGION_PASS LL %.6f, quasi-Newton %.6f\n',r.LL,quasi.LL);
end

%% Parameters that are exactly zero and an attribute without effect
function part_zero()
[I,E,b] = choices(0); I.Xa(:,2) = 0; none = [2 5]; n = numel(b); [J,R,F,O] = prepare(I,E); F.HessEstFix = 0;
start = b; start(none) = 0; r = estimate(start,J,R,F,O,[]);
assert(isequal(find(isnan(r.std))',none) && r.stats(9) == n,'LC, an attribute without effect whose coefficients start at 0: no standard errors at %s (%s expected), k = %d.',mat2str(find(isnan(r.std))'),mat2str(none),r.stats(9));
F.BActive = ones(1,n); F.BActive(1) = 0; start = b; start(1) = 0; r = estimate(start,J,R,F,O,[]);
assert(isequal(find(isnan(r.std))',[1 none]) && r.stats(9) == n-1,'LC, an attribute without effect and a parameter held at 0: no standard errors at %s (%s expected), k = %d.',mat2str(find(isnan(r.std))'),mat2str([1 none]),r.stats(9));
F = rmfield(F,'BActive'); F.HessEstFix = 3; r = estimate(b,J,R,F,O,[]);
assert(isequal(find(isnan(r.std))',none) && r.stats(9) == n,'LC, an attribute without effect and the numerical Hessian: no standard errors at %s (%s expected), k = %d.',mat2str(find(isnan(r.std))'),mat2str(none),r.stats(9));
fprintf('LC_ZERO_PARAMETERS_PASS\n');
end

%% Helpers
function [I,E,b] = choices(S)
% Synthetic choices of two latent classes with three attributes and S respondent-specific
% scale covariates (0/1) that lower the scale in both classes. b is the full parameter
% vector [attributes by class; scale by class; class membership].
rng(5,'twister'); N = 100; T = 5; A = 3; K = 3; C = 2;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; bs = repmat(-.8,S,C); theta = .3;
xs = double(rand(N,S) > .5); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); scale = 1; if S > 0, scale = exp(xs(n,:)*bs(:,c)); end
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c)*scale,A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if S > 0, I.Xs = repelem(xs,A*T,1); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',C,'WTP_space',0);
b = [B(:);bs(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lc_options'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
if E.ConstVarActive == 0, [~,R.MNL] = evalc('MNL(I,R,E,O)'); end % with constraints MNL would ask for its own BActive
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LC from the starting values b ([] = the model's own, from MNL); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; if ~isempty(b), R.LC.b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function nll = directLC(I,E,b)
% Minus log-likelihood of every respondent; b = [attributes K x C; scale S x C; membership].
N = E.NP; T = E.NCT; A = E.NAlt; C = E.NClass; K = size(I.Xa,2); S = 0; if isfield(I,'Xs'), S = size(I.Xs,2); end
B = reshape(b(1:K*C),K,C); bs = reshape(b(K*C+(1:S*C)),S,C); theta = [reshape(b((K+S)*C+1:end),1,C-1),0];
share = exp(theta)/sum(exp(theta)); nll = zeros(N,1);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); P = ones(1,C);
    for c = 1:C
        for t = 1:T
            r = rows((t-1)*A+(1:A)); scale = 1;
            if S > 0, scale = exp(I.Xs(r(1),:)*bs(:,c)); end
            p = exp(I.Xa(r,:)*B(:,c)*scale); p = p/sum(p);
            P(c) = P(c)*p(I.Y(r) == 1);
        end
    end
    nll(n) = -log(P*share');
end
end

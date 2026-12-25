function test_mdcev_options(parts,outDir)
% Options of MDCEV and MMDCEV that stopped a run, were left out without a word, or gave
% something other than the output says. Small fixed data (vce_fixture), a few optimizer
% iterations, CPU; only the part 'labels' writes results files, into outDir (default: tempdir).
% 'constraints' EstimOpt.ConstVarActive = 1 ends with the error MDCEV:ConstraintsUnsupported or
%               MMDCEV:ConstraintsUnsupported, also with Display = 1, where it stopped while
%               printing the options ('HessUpdate' of fmincon options).
% 'bactive'     a parameter with BActive = 0 keeps its starting value with every optimizer
%               setting: it moved with OptimOpt.GradObj = 'off' and with trust-region without a
%               user-supplied Hessian, and was still reported as held. An empty BActive means
%               no constraint, also with a fixed coefficient (Dist = -1), an empty ConstVarActive
%               or HessEstFix the default; a BActive of wrong length is an error (MDCEV:BActive,
%               MMDCEV:BActive).
% 'held'        holding a parameter changes nothing else: the optimizer settings stay as given, so
%               with HessEstFix = 0 the standard errors come from the observed Hessian also with
%               trust-region and its built-in Hessian (they were BHHH standard errors), in MMDCEV
%               also when only the standard deviation of a fixed coefficient is held.
%               OptimOpt.HessianFcn = 'objective', the current name of Hessian = 'user-supplied', works
%               (the models stopped: "Output argument h ... not assigned").
% 'kept'        HessEstFix = 0 where fminunc keeps no observed Hessian. NumGrad = 1: it differenced the
%               numerical gradient again and no standard error was reported; L-BFGS: it returns no
%               Hessian and the models stopped after the estimation. HessEstFix is changed to 3 or
%               5 with a message; the standard errors are those of the analytical gradient and
%               HessEstFix = 5, the estimates do not change.
% 'start'       default starting values of MDCEV with covariates of the profile (INPUT.Xu):
%               0.5 for the constant and 0 for the covariates of every profile parameter;
%               of MMDCEV_d for a lognormal coefficient: the logarithm of the MDCEV estimate
%               (it started at exp(estimate), and at NaN for an estimate above 709).
% 'nonfinite'   trial points of the optimizer without a finite likelihood are rejected and counted
%               (both models stopped there: "Supplied function ... returned NaN"); starting values
%               without one are the error MDCEV:NonFiniteStart or MMDCEV:NonFiniteStart.
% 'fixed'       MMDCEV with FullCov = 1 and a fixed coefficient (Dist = -1): its Cholesky loadings
%               are zero whatever the starting values, so the reported standard deviations and
%               MMDCEV_demand agree with the likelihood, which gives that coefficient no draws.
% 'messages'    Display = 0 prints nothing; RobustStd = 1 is recorded as not applied; a SpecProfile
%               of wrong size and covariates that vary where the models take one value give a
%               warning; demand without INPUT.I gives MDCEV:Income / MMDCEV:Income. ClusterSE = 1 is
%               the error MDCEV:ClusterSE: it made the standard errors smaller where the tasks of a
%               respondent are correlated.
% 'labels'      Display = 1: 'Optimization algorithm', the heading of a profile with alphas and gammas,
%               in MMDCEV the estimation method (simulated) and the draws, which its table did not name;
%               a warning (MDCEV:NotAtMaximum, MMDCEV:NotAtMaximum) when the optimizer stopped before
%               the maximum, as it does with an attribute in the ten thousands: 87 log-likelihood points
%               below it, with exit flag 2 and standard errors for all parameters;
%               a model without profile parameters (SpecProfile of zeros) prints its table (it stopped
%               in genOutput after the estimation).
% 'nocurvature' a good that nobody consumes: its gamma has no effect on the likelihood and gets no
%               standard error; with HessEstFix = 3 the other parameters keep theirs (all were NaN,
%               because differences of the likelihood leave rounding noise off the diagonal).
if nargin < 1 || isempty(parts), parts = {'constraints','bactive','held','kept','start','nonfinite','fixed','messages','labels','nocurvature'}; end
if nargin < 2 || isempty(outDir), outDir = tempdir; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    if strcmp(p{1},'labels'), part_labels(outDir); else, feval(['part_' p{1}]); end
end
fprintf('test_mdcev_options passed\n');
end

%% ConstVarActive = 1
function part_constraints()
for m = {'MDCEV','MMDCEV'}
    [I,E,R] = entry(m{1},2,0,0,0);
    E.ConstVarActive = 1; E.BActive(end) = 0;
    O = optimoptions('fmincon','Algorithm','interior-point','Display','off'); O.GradObj = 'on'; % as DataCleanDCE_MDCEV prepares them
    for display = 0:1
        E.Display = display; id = '';
        try, estimate(m{1},I,R,E,O); catch ex, id = ex.identifier; end
        assert(strcmp(id,[m{1} ':ConstraintsUnsupported']),'%s, ConstVarActive = 1, Display = %d: error "%s".',m{1},display,id);
    end
    fprintf('%s_CONSTRAINTS_PASS\n',m{1});
end
end

%% BActive
function part_bactive()
settings = {{'Algorithm','quasi-newton','GradObj','off'}, ...
            {'Algorithm','trust-region','GradObj','on','Hessian','off'}, ...
            {'Algorithm','trust-region','GradObj','on','Hessian','user-supplied'}, ...
            {'Algorithm','quasi-newton','GradObj','on'}};
for m = {'MDCEV','MMDCEV'}
    [I,E,R,b] = entry(m{1},2,0,0,0); E.HessEstFix = 1;
    k = numel(b); E.BActive(k) = 0;
    for s = settings
        O = optimset(s{1}{:},'MaxIter',5,'Display','off','FinDiffType','central');
        r = estimate(m{1},I,R,E,O);
        assert(r.bhat(k) == b(k),'%s, %s: the parameter with BActive = 0 moved from %.6f to %.6f.',m{1},strjoin(s{1},' '),b(k),r.bhat(k));
        assert(any(abs(r.bhat(1:k-1)-b(1:k-1)) > 1e-6) && isnan(r.std(k)),'%s, %s: the free parameters must move and the held one has no standard error.',m{1},strjoin(s{1},' '));
    end
    O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',2,'Display','off');
    E.BActive = []; E.ConstVarActive = []; E.HessEstFix = []; r = estimate(m{1},I,R,E,O);
    assert(all(r.EstimOpt.BActive == 1) && numel(r.EstimOpt.BActive) == k,'%s: an empty BActive must mean no constraint.',m{1});
    assert(r.EstimOpt.ConstVarActive == 0 && r.EstimOpt.HessEstFix == 0,'%s: empty ConstVarActive and HessEstFix must mean the defaults.',m{1});
    if strcmp(m{1},'MMDCEV') % the entry of the standard deviation of a fixed coefficient is set by the model
        F = E; F.Dist(2) = -1; r = estimate(m{1},I,R,F,O);
        assert(isequal(find(r.EstimOpt.BActive == 0),F.NVarA+2) && numel(r.EstimOpt.BActive) == k,'MMDCEV: an empty BActive with a fixed coefficient.');
    end
    E.BActive = [ones(1,k-2) 0]; id = '';
    try, estimate(m{1},I,R,E,O); catch ex, id = ex.identifier; end
    assert(strcmp(id,[m{1} ':BActive']),'%s, BActive one element short: error "%s".',m{1},id);
    fprintf('%s_BACTIVE_PASS\n',m{1});
end
end

%% Held parameters leave the optimizer and the kind of standard errors alone
function part_held()
settings = {{'Algorithm','trust-region','GradObj','on','Hessian','off'},{'Algorithm','quasi-newton','GradObj','off','Hessian','off'}};
for m = {'MDCEV','MMDCEV'}
    if strcmp(m{1},'MDCEV')
        [I,E,b] = simulated(300,1,[0;0],1); E.BActive = [1 1 1 1 1 0];      % the scale
    else
        [I,E,b] = simulated(80,4,[.6;0],1); b = [b(1:2);.6;0;b(3:end)]; E.NRep = 32; E.Draws = 6; E.FullCov = 0; E.Dist = [0 -1]; % no BActive
    end
    R = struct(m{1},struct('b0',b)); R.([m{1} '_d']) = R.(m{1});
    E.HessEstFix = 5; r = estimate(m{1},I,R,E,optimset('Algorithm','quasi-newton','GradObj','on','Hessian','off','MaxIter',500,'Display','off','TolFun',1e-9,'TolX',1e-9));
    free = isfinite(r.std); assert(sum(~free) == 1 && r.exitf > 0,'%s: one parameter is held, the others have standard errors.',m{1});
    for s = settings
        O = optimset(s{1}{:},'MaxIter',500,'Display','off','FinDiffType','central','TolFun',1e-9,'TolX',1e-9);
        E.HessEstFix = 0; q = estimate(m{1},I,R,E,O);
        assert(isequal({q.OptimOpt.Algorithm,q.OptimOpt.GradObj,q.OptimOpt.Hessian},{O.Algorithm,O.GradObj,O.Hessian}),'%s, %s: the settings of the optimizer were changed.',m{1},strjoin(s{1},' '));
        assert(isequal(isfinite(q.std),free) && max(abs(q.std(free)./r.std(free)-1)) < 1e-2,'%s, %s, HessEstFix = 0: standard errors [%s], from the observed Hessian [%s].',m{1},strjoin(s{1},' '),num2str(q.std'),num2str(r.std'));
        assert(abs(q.LL-r.LL) < 1e-5,'%s, %s: LL %.6f, %.6f with quasi-newton.',m{1},strjoin(s{1},' '),q.LL,r.LL);
    end
    O = optimoptions('fminunc','Algorithm','trust-region','SpecifyObjectiveGradient',true,'Display','off'); P = O; O.HessianFcn = 'objective'; P.Hessian = 'user-supplied';
    q = estimate(m{1},I,R,E,O); r = estimate(m{1},I,R,E,P);
    assert(isequal(q.bhat,r.bhat) && isequaln(q.std,r.std),'%s: HessianFcn = ''objective'' and Hessian = ''user-supplied'' must be the same.',m{1});
    fprintf('%s_HELD_PASS\n',m{1});
end
end

%% Standard errors where the optimizer keeps no observed Hessian
function part_kept()
settings = {{1,'quasi-newton','bfgs'},{0,'quasi-newton','lbfgs'},{1,'trust-region','bfgs'}};   % NumGrad, algorithm, approximation
for m = {'MDCEV','MMDCEV'}
    if strcmp(m{1},'MDCEV'), [I,E,b] = simulated(200,1,[0;0],1);
    else, [I,E,b] = simulated(60,3,[.6;.5],1); b = [b(1:2);.6;.5;b(3:end)]; E.NRep = 16; E.Draws = 6; E.FullCov = 0; E.Dist = [0 0]; settings(3) = []; end
    R = struct(m{1},struct('b0',b)); R.([m{1} '_d']) = R.(m{1}); gap = 0;
    options = @(a,u,h) optimoptions('fminunc','Algorithm',a,'SpecifyObjectiveGradient',true,'HessianApproximation',u,'Hessian',h,'FiniteDifferenceType','forward','Display','off','OptimalityTolerance',1e-3);
    for s = settings
        O = options(s{1}{2:3},'off'); E.NumGrad = s{1}{1}; used = 5-2*E.NumGrad; name = sprintf('%s, NumGrad = %d, %s, %s',m{1},s{1}{:});
        E.HessEstFix = 5; reference = estimate(m{1},I,R,E,O); E.HessEstFix = 0; [r,text] = estimate(m{1},I,R,E,O);
        assert(isequal(r.bhat,reference.bhat) && isequal(r.LL,reference.LL),'%s: the estimates must not depend on HessEstFix.',name);
        gap = max([gap;abs(r.std./reference.std-1)]);
        assert(r.EstimOpt.HessEstFix == used && contains(text,sprintf('Changing EstimOpt.HessEstFix from 0 to %d',used)) && gap < 1e-4, ...
            '%s: HessEstFix %d, standard errors [%s], with HessEstFix = 5 [%s].',name,r.EstimOpt.HessEstFix,num2str(r.std'),num2str(reference.std'));
    end
    if strcmp(m{1},'MDCEV')                                                     % the optimizer returns the BHHH matrix, no differences
        r = estimate(m{1},I,R,E,options('trust-region','bfgs','user-supplied'));
        assert(E.NumGrad == 1 && r.EstimOpt.HessEstFix == 0 && all(isfinite(r.std)),'%s: trust-region with the user-supplied Hessian.',m{1});
    end
    fprintf('%s_KEPT_PASS standard errors differ by at most %.1e\n',m{1},gap);
end
end

%% Default starting values with covariates of the profile
function part_start()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E] = entry('MDCEV',3,0,1,1);
O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',1,'Display','off');
B_backup = []; r = estimate('MDCEV',I,struct,E,O);
K = E.NVarA; block = r.b0_old(K+K*E.NVarM+1:end-1);
assert(isequal(block(:)',repmat([0.5 zeros(1,E.NVarU)],1,E.NVarP)),'MDCEV: starting values of the profile block are [%s].',num2str(block(:)'));
assert(r.b0_old(end) == 0 && all(r.b0_old(K+1:K+K*E.NVarM) == 0),'MDCEV: starting values of the mean shifters and of the scale.');
fprintf('MDCEV_START_PASS\n');
[I,E] = entry('MMDCEV',2,0,0,0); E.Dist = [0 1 1];             % one normal and two lognormal coefficients
m = [0.1; 800; -0.2; 0.2; 0.1; -0.1];                           % MDCEV estimates: a large and a negative coefficient
B_backup = []; [r,text] = estimate('MMDCEV',I,struct('MDCEV',struct('bhat',m)),E,O);
assert(isequal(r.b0_old(:)',[0.1 log(800) log(1.01) 0.1 0.1 0.1 0.2 0.1 -0.1]),'MMDCEV: starting values from MDCEV are [%s].',num2str(r.b0_old(:)'));
assert(contains(text,'not positive'),'MMDCEV: no warning for a lognormal coefficient with a negative MDCEV estimate.');
fprintf('MMDCEV_START_PASS\n');
end

%% Points without a finite likelihood
function part_nonfinite()
O = optimoptions('fminunc','Algorithm','quasi-newton','SpecifyObjectiveGradient',true,'Display','off','FunValCheck','on','MaxIterations',1e4,'MaxFunctionEvaluations',1e5); % FunValCheck as DataCleanDCE_MDCEV sets it
for m = {'MDCEV','MMDCEV'}
    rejected = zeros(1,4);
    for k = 1:4 % quantities in the thousands and starting values in their units, the default before December 2026: the first steps are far too long
        if strcmp(m{1},'MDCEV'), [I,E] = simulated(120,1,[0;0],1,6+k); sd = [];
        else, [I,E] = simulated(40,3,[.6;.5],1,6+k); E.NRep = 16; E.Draws = 6; E.FullCov = 0; E.Dist = [0 0]; sd = [.1;.1]; end
        I.Y = 1000*I.Y; E = rmfield(E,'Profile'); E.SpecProfile = [1 0 0;0 1 2]; R = struct(m{1},struct('b0',[regress(I.Y,I.Xa);sd;.5;.5;.5;0])); R.([m{1} '_d']) = R.(m{1});
        [r,text] = estimate(m{1},I,R,E,O); rejected(k) = r.RejectedEvaluations;
        assert(isfinite(r.LL) && all(isfinite(r.bhat)) && contains(text,'rejected by the optimizer') == (rejected(k) > 0),'%s: LL %.4f after %d rejected points; printed: %s',m{1},r.LL,rejected(k),strtrim(text));
    end
    assert(any(rejected > 0),'%s: no trial point without a finite likelihood was met.',m{1});
    R.(m{1}).b0(end) = -800; R.([m{1} '_d']) = R.(m{1});                      % a scale of exp(-800) = 0
    for g = {'on','off'}
        P = O; P.GradObj = g{1}; id = ''; try, estimate(m{1},I,R,E,P); catch ex, id = ex.identifier; end
        assert(strcmp(id,[m{1} ':NonFiniteStart']),'%s, starting values without a finite likelihood, GradObj = %s: error "%s".',m{1},g{1},id);
    end
    fprintf('%s_NONFINITE_PASS points rejected: %s\n',m{1},mat2str(rejected));
end
end

%% Fixed coefficient with full covariance
function part_fixed()
[I,E,R,b] = entry('MMDCEV',2,1,0,0); K = E.NVarA;
E.Dist = [-1 0 1]; E.HessEstFix = 1;
L = false(K); L(:,1) = true; L(1,:) = true; fixed = L(tril(true(K)));       % loadings in the row and the column of coefficient 1
assert(all(b(K+find(fixed)) ~= 0),'The fixture must start with non-zero loadings.');
O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',3,'Display','off');
r = estimate('MMDCEV',I,R,E,O);
chol = r.bhat(K+1:K+K*(K+1)/2);
assert(all(chol(fixed) == 0) && all(chol(~fixed) ~= 0),'MMDCEV, FullCov = 1, Dist = -1: loadings of the fixed coefficient are [%s].',num2str(chol(fixed)'));
assert(r.DetailsV(1,1) == 0 && all(r.DetailsV(2:end,1) > 0) && r.DetailsVcov(1,1) == 0,'MMDCEV: a fixed coefficient is reported with a standard deviation of %.4f.',r.DetailsV(1,1));
% demand: results saved with stale loadings give the same prediction as the likelihood implies
r.EstimOpt.NSim = 8; [~,D] = evalc('MMDCEV_demand(r,[])');
stale = r; stale.bhat(K+find(fixed)) = 0.3; [~,Ds] = evalc('MMDCEV_demand(stale,[])');
assert(max(abs(D(:)-Ds(:))) < 1e-12,'MMDCEV_demand gives a fixed coefficient random variation: predictions differ by %.3g.',max(abs(D(:)-Ds(:))));
fprintf('MMDCEV_FIXED_PASS\n');
end

%% Messages
function part_messages()
state = warning('off','hessianInverse:IllConditioned'); restoreWarning = onCleanup(@() warning(state)); %#ok<NASGU> % the models stop after one iteration
for m = {'MDCEV','MMDCEV'}
    [I,E,R] = entry(m{1},2,0,1,1);
    O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',1,'Display','off');
    E.RobustStd = 1;
    [r,text] = estimate(m{1},I,R,E,O);
    assert(isempty(strtrim(text)),'%s with Display = 0 printed: %s',m{1},strtrim(text));
    assert(r.EstimOpt.RobustStd == 0,'%s: RobustStd = 1 is not applied and must not stay in Results.EstimOpt.',m{1});
    E.RobustStd = 0;
    % a SpecProfile that does not fit the number of alternatives is not used: say so
    F = E; F.SpecProfile = [E.SpecProfile, [0;0]]; F.Profile = 2; F.NVarP = 3; Rf = R;
    Rf.(m{1}) = struct('b0',[R.(m{1}).b0(1:end-1); zeros(1+E.NVarU,1); 0]); Rf.([m{1} '_d']) = Rf.(m{1});
    [~,text] = estimate(m{1},I,Rf,F,O);
    assert(contains(text,'SpecProfile is not a 2 x NAlt matrix'),'%s: no warning for a SpecProfile of wrong size.',m{1});
    % covariates that vary where the model takes one value
    J = I; J.Xu(2) = J.Xu(2)+1; [~,text] = estimate(m{1},J,R,E,O);
    assert(contains(text,'INPUT.Xu varies between the alternatives'),'%s: no warning for Xu varying within a task.',m{1});
    J = I; J.Xm(E.NAlt+(1:E.NAlt)) = J.Xm(E.NAlt+(1:E.NAlt))+1; [~,text] = estimate(m{1},J,R,E,O); % the second task of the first respondent
    if strcmp(m{1},'MMDCEV')
        assert(contains(text,'INPUT.Xm varies within respondents'),'MMDCEV: no warning for Xm varying between the tasks of a respondent.');
    else
        assert(isempty(strtrim(text)),'MDCEV takes Xm by task: no warning expected, printed: %s',strtrim(text));
        J = I; J.Xm(2) = J.Xm(2)+1; [~,text] = estimate(m{1},J,R,E,O);
        assert(contains(text,'INPUT.Xm varies between the alternatives'),'MDCEV: no warning for Xm varying within a task.');
    end
    % demand prediction needs the budgets
    r.INPUT = rmfield(r.INPUT,'I'); r.EstimOpt.NSim = 2; id = '';
    try, evalc([m{1} '_demand(r,[])']); catch ex, id = ex.identifier; end
    assert(strcmp(id,[m{1} ':Income']),'%s_demand without INPUT.I: error "%s".',m{1},id);
    if strcmp(m{1},'MDCEV')
        E.ClusterSE = 0; estimate('MDCEV',I,R,E,O); E.ClusterSE = []; estimate('MDCEV',I,R,E,O); % the option switched off
        E.ClusterSE = 1; id = ''; try, estimate('MDCEV',I,R,E,O); catch ex, id = ex.identifier; end
        assert(strcmp(id,'MDCEV:ClusterSE'),'MDCEV with ClusterSE = 1: error "%s".',id);
    end
    fprintf('%s_MESSAGES_PASS\n',m{1});
end
end

%% Printed labels
function part_labels(outDir)
for m = {'MDCEV','MMDCEV'}
    [I,E,R] = entry(m{1},3,0,0,0);
    E.Display = 1; E.OutputDir = outDir; E.SaveTxtOutput = 0; E.ProjectName = ['options_' m{1}];
    O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',2,'Display','off');
    [r,text] = estimate(m{1},I,R,E,O);
    assert(contains(text,'Optimization algorithm') && ~contains(text,'Opmization'),'%s: the line naming the optimization algorithm.',m{1});
    assert(r.diagnostics.MaxNewtonStepSE > .1 && contains(text,'The optimizer stopped before the maximum (exit flag 0)'),'%s: no warning after two iterations, a Newton step of %.2g standard errors before the maximum.',m{1},r.diagnostics.MaxNewtonStepSE);
    heads = r.R_out(cellfun(@ischar,r.R_out));
    assert(any(strcmp(heads,'Coefficients of Alpha- and Gamma-profile')) && ~any(strcmp(heads,'Coefficients of Gamma-profile')), ...
        '%s: a profile with alphas and gammas must not be headed as a gamma profile.',m{1});
    T = r.R_out;
    assert(strcmp(entryOf(T,'Optimization method'),'quasi-newton') && strcmp(entryOf(T,'Gradient'),'user-supplied, analytical') && startsWith(entryOf(T,'Hessian'),'off, '),'%s: the rows on the optimization.',m{1});
    if strcmp(m{1},'MDCEV')
        assert(strcmp(entryOf(T,'Estimation method'),'weighted maximum likelihood'),'MDCEV: estimation method "%s".',entryOf(T,'Estimation method'));
    else
        assert(strcmp(entryOf(T,'Estimation method'),'weighted simulated maximum likelihood') && strcmp(entryOf(T,'Simulation with'),'8 pseudo-random draws'),'MMDCEV: estimation method "%s", simulation with "%s".',entryOf(T,'Estimation method'),entryOf(T,'Simulation with'));
        J = I; J.W = ones(size(I.W)); F = E; F.Draws = 6; r = estimate(m{1},J,R,F,O); T = r.R_out;
        assert(strcmp(entryOf(T,'Estimation method'),'simulated maximum likelihood') && startsWith(entryOf(T,'Simulation with'),'8 Sobol draws with random linear scramble'),'MMDCEV: estimation method "%s", simulation with "%s".',entryOf(T,'Estimation method'),entryOf(T,'Simulation with'));
    end
    E.SpecProfile = zeros(2,E.NAlt); E = rmfield(E,'Profile'); b = R.(m{1}).b0; b = [b(1:end-1-E.NVarP);b(end)]; R = struct(m{1},struct('b0',b)); R.([m{1} '_d']) = R.(m{1});
    r = estimate(m{1},I,R,E,O); heads = r.R_out(cellfun(@ischar,r.R_out));
    assert(numel(r.bhat) == numel(b) && r.EstimOpt.Params == numel(b) && any(strcmp(heads,'Coefficients of scale')) && ~any(contains(heads,'-profile')), ...
        '%s: the table of a model without profile parameters.',m{1});
    fprintf('%s_LABELS_PASS\n',m{1});
end
[I,E] = simulated(300,1,[0;0],1); E.Display = 1; E.OutputDir = outDir; E.SaveTxtOutput = 0; E.ProjectName = 'options_MDCEV'; O = optimoptions('fminunc','Algorithm','quasi-newton','SpecifyObjectiveGradient',true,'Display','off');
[r,text] = estimate('MDCEV',I,struct,E,O); I.Xa(:,2) = 1e4*I.Xa(:,2); [q,scaled] = estimate('MDCEV',I,struct,E,O);
assert(~contains(text,'stopped before the maximum') && (q.LL > r.LL-1e-3 || contains(scaled,'stopped before the maximum')),'MDCEV, attribute in the ten thousands: LL %.4f instead of %.4f without a warning.',q.LL,r.LL);
fprintf('MDCEV_NOTATMAXIMUM_PASS LL %.4f, with an attribute in the ten thousands %.4f and a warning\n',r.LL,q.LL);
end

%% A parameter without effect on the likelihood
function part_nocurvature()
[I,E] = simulated(400,1,[0;0],1e7);                                  % good 3 is too expensive for anybody
Y = reshape(I.Y,3,[]);
assert(all(Y(3,:) == 0) && all(sum(Y > 0,1) > 0),'The fixture must leave good 3 unconsumed.');
O = optimset('Algorithm','quasi-newton','GradObj','on','MaxIter',500,'Display','off','TolFun',1e-8,'TolX',1e-8);
se = zeros(6,2); fix = [5 3];
for k = 1:2
    E.HessEstFix = fix(k); r = estimate('MDCEV',I,struct,E,O); se(:,k) = r.std;
end
free = [1:4 6];                                                     % parameter 5 is the gamma of good 3
assert(isnan(se(5,1)) && all(isfinite(se(free,1))),'MDCEV, HessEstFix = 5: standard errors [%s].',num2str(se(:,1)'));
assert(isnan(se(5,2)) && max(abs(se(free,2)./se(free,1)-1)) < 1e-4, ...
    'MDCEV, HessEstFix = 3 with a good that nobody consumes: standard errors [%s], with HessEstFix = 5 [%s].',num2str(se(:,2)'),num2str(se(:,1)'));
fprintf('MDCEV_NOCURVATURE_PASS\n');
end

%% Helpers
function [I,E,R,b] = entry(model,profile,fullCov,u,m)
% Fixture of the likelihood tests in the layout of the public functions: NAlt*NCT*NP rows.
c = vce_fixture(model,profile,fullCov,u,m,24,8,3,3); E = c.opt; b = c.b;
I = c.data; I.Y = I.Y(:); I.priceMat = I.priceMat(:); I.I = 2000*ones(numel(I.Y),1);
if strcmp(model,'MMDCEV')
    I.Xa = reshape(permute(I.Xa,[1 3 2]),E.NAlt*E.NCT*E.NP,E.NVarA); I.Xm = repelem(I.Xm',E.NAlt*E.NCT,1); I = rmfield(I,'err');
else
    I.Xm = repelem(I.Xm,E.NAlt,1);
end
I.Xu = repelem(I.Xu(:,2:end),E.NAlt,1);
E.Display = 0; E.ConstVarActive = 0; E.HessEstFix = 1; E.Draws = 1; E.Seed1 = 123; E.Seed2 = 456;
R = struct(model,struct('b0',b)); R.([model '_d']) = R.(model);
end

function [I,E,b] = simulated(NP,T,sd,dear,seed)
% Three goods, a dummy of good 1 and one attribute, exact demand of the gamma profile; sd: standard
% deviations of the coefficients over respondents; dear: factor of the price of good 3; seed (7).
if nargin < 5, seed = 7; end
rng(seed,'twister'); A = 3; N = NP*T; beta = [.6;1]; gamma = [.6;1.5;2.5]; sigma = .7;
Xa = zeros(A,N,2); Xa(1,:,1) = 1; Xa(:,:,2) = rand(A,N); E = 4+exp(1+.5*randn(1,N));
price = exp(.5*randn(A,N)); price(3,:) = dear*price(3,:);
bn = repmat(beta,1,N); if any(sd), bn = repelem(beta+sd.*randn(2,NP),1,T); end
Y = zeros(A,N);
for t = 1:N
    mu = exp(reshape(Xa(:,t,:),A,2)*bn(:,t)-sigma*log(-log(rand(A,1))))./price(:,t); [~,order] = sort(mu,'descend');
    for M = 1:A
        i = order(1:M); lambda = sum(gamma(i).*price(i,t).*mu(i))/(E(t)+sum(price(i,t).*gamma(i)));
        if M == A || mu(order(M+1)) <= lambda, Y(i,t) = max(gamma(i).*(mu(i)/lambda-1),0); break, end
    end
end
I = struct('Y',Y(:),'Xa',reshape(Xa,A*N,2),'priceMat',price(:));
E = struct('NP',NP,'NCT',T,'NAlt',A,'Profile',2,'Display',0,'GPU','cpu'); b = [beta;log(gamma);log(sigma)];
end

function [r,text] = estimate(model,I,R,E,O) %#ok<INUSD>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = [];
[text,r] = evalc('feval(model,I,R,E,O)'); r.bhat = r.bhat(:);
end

function v = entryOf(table,name)
% second column of the row of a results table that begins with name
v = table{find(cellfun(@(x) ischar(x) && strcmp(x,name),table(:,1)),1),2};
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

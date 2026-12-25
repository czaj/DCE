function test_lml_options(parts)
% LML: options and data that stopped the model or gave wrong numbers in the output.
% The likelihood is compared with direct(), which computes it one respondent, draw and
% choice task at a time from the grid points of the draws (EstimOpt.Drawskeep = 1).
% 'grid'    A grid point without a draw (few draws for the grid, or Draws = 5) stopped the
%           model after the estimation, in the statistics of the distributions.
% 'draws'   Draws = 2 (Latin hypercube) and NOrder = 1 stopped the model. The likelihood
%           equals the direct computation for every type of draws; the Latin hypercube
%           draws of a respondent fall into NRep different strata.
% 'bounds'  Bounds taken from MXL results with a log-normal coefficient (only the lower
%           bound was a bound of the coefficient, the upper one of its log) and the
%           default bounds in WTP-space stopped with "Lower Bound(s) greater than upper".
% 'held'    BActive was ignored (or an error) with FullCov = 1; the standard error of a
%           held parameter was 0, not NaN, so the table gave it a p-value of 0.
% 'weights' With weights and a numerical gradient the BHHH standard errors (HessEstFix = 1)
%           were NaN (forward differences) or weighted twice (central differences).
% 'missing' The Ben-Akiva-Lerman pseudo-R2 divided by the number of choice tasks of the
%           design instead of the number answered.
% 'table'   The table of parameters listed them attribute by attribute in the order of
%           Results.bhat: the correlation terms of FullCov = 1 (one for each pair of
%           attributes) stood in the rows of single attributes, those beyond a multiple
%           of the number of attributes were left out, and with approximating functions
%           of different sizes (mixed Dist) the rows were shifted.
% 'quick'   Default bounds: the quick MXL_d behind them took FullCov and the constraints of
%           LML: with FullCov = 1 the loadings on the first draw were read as standard
%           deviations, and BActive held parameters of MXL_d or stopped it; it replaced the
%           results file of an MXL_d of the same project. Results of MXL in WTP-space were
%           taken as bounds of coefficients in preference space, and the other way round.
%           The bounds do not depend on INPUT.Xm and Xs and on options of MXL, which LML does
%           not have, nor on LML's own starting values.
% 'start'   FullCov = 1 without own starting values starts from LML_d: at its log-likelihood,
%           also with StepFun (the zeros of the correlation terms stood after its parameters),
%           and not from an LML_d with other NOrder or Dist, with which it stopped.
% 'uneven'  The number of available alternatives differs between the choice tasks of a
%           respondent: the alternatives of different tasks were mixed without a message
%           when their average number is an integer, otherwise the model stopped.
% 'mnl0'    Without the constants-only MNL in Results_old the model stopped after the
%           estimation.
% 'hessian' HessEstFix = 0 with a numerical gradient, with L-BFGS or with ConstVarActive = 1:
%           the optimizer returns no usable Hessian (no standard errors, inaccurate ones or
%           an error after the estimation).
% 'region'  Parameters with BActive = 0 moved when fminunc builds the Hessian from
%           differences of the gradient (trust-region algorithm, OptimOpt.Hessian 'off').
% 'collapse' The estimated distribution of a coefficient collapses on one grid point: the
%           model stopped after the estimation when rounding made its variance negative.
% 'search'  LML_search: for step functions and splines of order 3 and more the random
%           starting values had the wrong length, so that every trial started from zero, and
%           starting values given for FullCov = 1 were not used. With FullCov = 1 all trials
%           failed when the previous order was left out (NaN as starting values). The first
%           trial of FullCov = 1 starts from the same model without correlations.
if nargin < 1, parts = {'grid','draws','bounds','held','weights','missing','table','quick','start','uneven','mnl0','hessian','region','collapse','search'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Grid points without draws
function part_grid()
[I,R,E,O] = choices(struct); lb = E.Bounds(:,1); ub = E.Bounds(:,2);
for v = {{1000,20,6},{100,40,5},{1000,20,1}}
    [E.NGrid,E.NRep,E.Draws] = v{1}{:};
    r = estimate(zeros(6,1),I,R,E,O,0); % all parameters zero: every coefficient is uniform between its bounds
    used = sum(~isnan(r.P),2); total = sum(r.P,2,'omitnan'); D = r.DistStats(:,:,1);
    assert(all(used < E.NGrid) && all(abs(total-1) < 1e-12),'LML, NGrid %d, NRep %d: the probabilities of the grid points used must add to one.',E.NGrid,E.NRep);
    gap = max(abs([D(:,1)-(lb+ub)/2;D(:,2)-(ub-lb)/sqrt(12);D(:,6)-(lb+ub)/2]./[ub-lb;ub-lb;ub-lb]));
    assert(gap < .05,'LML, NGrid %d, NRep %d, Draws %d: mean, standard deviation or median of a uniform coefficient is off by %.3f of its range.',E.NGrid,E.NRep,E.Draws,gap);
    r = estimate(zeros(6,1),I,R,E,O,3);
    assert(all(isfinite(r.DistStats(:,1:2,:)),'all') && r.LL > -1e4,'LML, NGrid %d, NRep %d: estimation with unused grid points.',E.NGrid,E.NRep);
    fprintf('LML_GRID_PASS NGrid %d, NRep %d, Draws %d: %s of the grid points have draws; uniform statistics within %.3f of the range\n',E.NGrid,E.NRep,E.Draws,mat2str(used'),gap);
end
end

%% Types of draws, order 1
function part_draws()
[I,R,E,O] = choices(struct); E.NGrid = 100; E.NRep = 20; K = 3;
for order = [2 1]
    E.NOrder = order; b = .4*(1:K*order)'/order-.5;
    for d = 1:7
        E.Draws = d; r = estimate(b,I,R,E,O,0);
        LL = -sum(direct(I,E,b,r.err));
        assert(isequal(r.bhat,b) && abs(r.LL-LL) < 1e-9*abs(LL),'LML, NOrder %d, Draws %d: LL %.10f, direct %.10f.',order,d,r.LL,LL);
        if d == 2 % 100 grid points, 20 draws: 5 grid points in each stratum
            point = round((r.err-E.Bounds(:,1))./(E.Bounds(:,2)-E.Bounds(:,1))*(E.NGrid-1));
            strata = sort(reshape(floor(point/5),K,E.NRep,E.NP),2);
            assert(all(strata == 0:E.NRep-1,'all'),'LML, Draws 2: the draws of a respondent must fall into NRep different strata.');
        end
    end
    fprintf('LML_DRAWS_PASS NOrder %d, Draws 1-7: LL %.6f with the last type\n',order,LL);
end
end

%% Bounds
function part_bounds()
[I,R,E,O] = choices(struct); E = rmfield(E,'Bounds'); E.Dist = [0 0 1]; m = [1;.8;-1]; s = [.5;.4;.3];
R.MXL_d = struct('bhat',[m;s],'EstimOpt',struct('Dist',[0 0 1],'NVarS',0)); % cost log-normal: -1 and .3 are the mean and sd of its log
want = [m-2*s,m+2*s]; want(3,:) = exp(want(3,:));
r = estimate([],I,R,E,O,2);
assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-12,'LML, bounds from MXL_d: %s, expected %s.',mat2str(r.EstimOpt.Bounds,4),mat2str(want,4));
L = diag(s)+[0 0 0;.2 0 0;.1 -.1 0]; sd = sqrt(sum(L.^2,2)); R = rmfield(R,'MXL_d');
R.MXL = struct('bhat',[m;L(tril(true(3)))],'EstimOpt',struct('Dist',[0 0 1],'NVarS',0));
want = [m-2*sd,m+2*sd]; want(3,:) = exp(want(3,:));
r = estimate([],I,R,E,O,2);
assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-12,'LML, bounds from MXL: %s, expected %s.',mat2str(r.EstimOpt.Bounds,4),mat2str(want,4));
fprintf('LML_BOUNDS_PASS from MXL_d and MXL with a log-normal coefficient: %s\n',mat2str(want(3,:),4));
R = rmfield(R,'MXL'); E.WTP_space = 1; E.Dist = []; % no bounds, no MXL: LML runs a quick MXL_d, log-normal cost in WTP-space
r = estimate([],I,R,E,O,2);
B = r.EstimOpt.Bounds;
assert(all(isfinite(B),'all') && all(B(:,1) < B(:,2)) && B(3,1) > 1e-3 && isfinite(r.LL),'LML in WTP-space with default bounds: %s.',mat2str(B,4));
fprintf('LML_BOUNDS_PASS default bounds in WTP-space: cost between %.3f and %.3f\n',B(3,1),B(3,2));
end

%% Held parameters
function part_held()
[I,R,E,O] = choices(struct);
for full = 0:1
    E.FullCov = full; b = [0;.5;0;0;0;0;zeros(3*full,1)]; E.BActive = ones(1,numel(b)); E.BActive(2) = 0;
    [r,text] = estimate(b,I,R,E,O,5);
    assert(r.bhat(2) == .5 && ~contains(text,'Incorrect no. of constraints'),'LML, FullCov %d: the held parameter is %.4f, not 0.5.',full,r.bhat(2));
    assert(isnan(r.std(2)) && all(r.std([1 3:end]) > 0) && isnan(r.Details(2,4)) && r.stats(9) == numel(b)-1,'LML, FullCov %d: a held parameter has no standard error and no p-value.',full);
    fprintf('LML_HELD_PASS FullCov %d: parameter 2 held at 0.5, LL %.4f\n',full,r.LL);
end
end

%% Weights and a numerical gradient
function part_weights()
[I,R,E,O] = choices(struct('weights',1)); b = [.3;-.2;.4;-.5;.2;.1]; E.HessEstFix = 1;
a = estimate(b,I,R,E,O,0); E.NumGrad = 1; % the same point in all three cases
for type = {'forward','central'}
    O.FinDiffType = type{1}; r = estimate(b,I,R,E,O,0);
    gap = max(abs(r.std./a.std-1));
    assert(any(I.W ~= 1) && isequal(r.bhat,a.bhat) && gap < 1e-4,'LML with weights, %s differences: BHHH standard errors differ from the analytical ones by %.2g.',type{1},gap);
    fprintf('LML_WEIGHTS_PASS %s differences: standard errors within %.1e of the analytical ones\n',type{1},gap);
end
end

%% Missing choice tasks
function part_missing()
[I,R,E,O] = choices(struct('missing',1));
r = estimate(zeros(6,1),I,R,E,O,4);
want = mean(exp(-r.LLdetailed./I.W./E.NCTMiss));
assert(any(E.NCTMiss < E.NCT) && abs(r.stats(4)-want) < 1e-12,'LML: pseudo-R2 %.6f, per choice task answered %.6f.',r.stats(4),want);
LL = -sum(direct(I,E,r.bhat,r.err));
assert(abs(r.LL-LL) < 1e-9*abs(LL),'LML with missing choice tasks: LL %.10f, direct %.10f.',r.LL,LL);
fprintf('LML_MISSING_PASS pseudo-R2 %.4f per choice task answered (%d of %d), LL %.6f\n',want,sum(E.NCTMiss),E.NCT*E.NP,LL);
end

%% Table of parameters
function part_table()
[I,R,E,O] = choices(struct); b = (1:9)'/10;
E.FullCov = 1; r = estimate(b,I,R,E,O,0); % two segments for three attributes, then the pairs (2,1), (3,1), (3,2)
want = NaN(3,4); want(:,1:2) = reshape(b(1:6),3,2); want(2:3,3) = b(7:8); want(3,4) = b(9);
assert(isequaln(r.Details(:,1:4:end),want),'LML, FullCov = 1: coefficients in the table %s.',mat2str(r.Details(:,1:4:end),3));
E.FullCov = 0; E.Dist = [0 4 5]; E.NOrder = 3; r = estimate(b,I,R,E,O,0); % functions with 3, 2 and 4 parameters
want = [.1 .4 .7 NaN;.2 .5 NaN NaN;.3 .6 .8 .9];
assert(isequaln(r.Details(:,1:4:end),want),'LML, Dist [0 4 5]: coefficients in the table %s.',mat2str(r.Details(:,1:4:end),3));
fprintf('LML_TABLE_PASS correlation terms by pair of attributes; functions of different sizes by attribute\n');
end

%% The quick MXL_d of the default bounds
function part_quick() % the MNL of choices(), from which MXL_d starts, starts itself from the last one: 1e-7 apart
[I,R,E,O] = choices(struct); E = rmfield(E,'Bounds');
r = estimate([],I,R,E,O,1); want = r.EstimOpt.Bounds;
for v = {{1,2,0},{0,2,2},{1,2,2},{0,3,2}} % FullCov, NOrder, held parameter of LML
    [E.FullCov,E.NOrder,k] = v{1}{:}; n = 3*E.NOrder+3*E.FullCov; E.BActive = ones(1,n); if k > 0, E.BActive(k) = 0; end
    r = estimate([],I,R,E,O,1);
    assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-12 && isequal(r.EstimOpt.BActive == 1,E.BActive == 1),'LML, FullCov %d, NOrder %d, %d held: default bounds %s, expected %s.',E.FullCov,E.NOrder,k > 0,mat2str(r.EstimOpt.Bounds,4),mat2str(want,4));
end
[I,R,E,O] = choices(struct('constrained',1)); E = rmfield(E,'Bounds'); E.BActive = [1 0 1 1 1 1];
r = estimate([],I,R,E,O,1);
assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-5,'LML, ConstVarActive = 1: default bounds %s, expected %s.',mat2str(r.EstimOpt.Bounds,4),mat2str(want,4));
[I,R,E,O] = choices(struct); E = rmfield(E,'Bounds'); % results of MXL_d in WTP-space are not used for a model in preference space
R.MXL_d = struct('bhat',[2;1.5;.5;.3;.3;.2],'EstimOpt',struct('Dist',[0 0 1],'NVarS',0,'WTP_space',1));
E.Display = 1; E.OutputDir = tempname; mkdir(E.OutputDir); remove = onCleanup(@() rmdir(E.OutputDir,'s')); %#ok<NASGU>
r = estimate([],I,R,E,O,1); files = {dir(fullfile(E.OutputDir,'*.xlsx')).name};
assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-5,'LML: bounds %s from the results of a model in WTP-space.',mat2str(r.EstimOpt.Bounds,4));
assert(isscalar(files) && startsWith(files{1},'LML'),'LML: files written: %s; the quick MXL_d must not write one.',strjoin(files,', '));
[I,R,E,O] = choices(struct); E = rmfield(E,'Bounds'); x = repelem((1:E.NP)'/E.NP,E.NAlt*E.NCT); r = estimate([],I,R,E,O,1); want = r.EstimOpt.Bounds;
for v = {{'INPUT.Xm','Xm',x},{'INPUT.Xs','Xs',x},{'NLTVariables','NLTVariables',1},{'own starting values','',(1:6)'/5}} % LML has as many parameters here as MXL_d
    [name,field,value] = v{1}{:}; J = I; F = E; b = []; covariate = any(strcmp(field,{'Xm','Xs'}));
    if covariate, J.(field) = value; elseif isempty(field), b = value; else, F.(field) = value; end
    [r,text] = estimate(b,J,R,F,O,1);
    assert(max(abs(r.EstimOpt.Bounds-want),[],'all') < 1e-12,'LML with %s: default bounds %s, expected %s.',name,mat2str(r.EstimOpt.Bounds,4),mat2str(want,4));
    assert(contains(text,'not available in the LML model') == covariate,'LML with %s: message about covariates.',name);
end
fprintf('LML_QUICK_PASS default bounds %s also with FullCov = 1, BActive, ConstVarActive = 1, MXL_d results of the other space, Xm, Xs, NLTVariables and own starting values\n',mat2str(want,3));
end

%% Starting values of FullCov = 1
function part_start()
[I,R,E,O] = choices(struct);
for step = 0:1
    if step, E.StepFun = @(b) [double(b(1,:) > 1);double(b(2,:) > 1)]; end
    E.FullCov = 0; R.LML_d = estimate([],I,R,E,O); E.FullCov = 1; r = estimate([],I,R,E,O,0); n = 6+2*step;
    assert(isequal(r.bhat,[R.LML_d.bhat(1:6);zeros(3,1);R.LML_d.bhat(7:n)]) && abs(r.LL-R.LML_d.LL) < 1e-8,'LML, FullCov = 1, step functions %d: starts at LL %.6f, LML_d has %.6f.',step,r.LL,R.LML_d.LL);
    for v = {{3,0},{1,0},{2,2},{2,5}} % NOrder and Dist other than in LML_d
        F = E; [F.NOrder,F.Dist] = v{1}{:}; r = estimate([],I,R,F,O,0); assert(~any(r.bhat) && isfinite(r.LL),'LML, FullCov = 1, NOrder %d, Dist %d after LML_d with NOrder 2, Dist 0: starts at %s.',v{1}{:},mat2str(r.bhat',2));
    end
end
fprintf('LML_START_PASS FullCov = 1 starts at LL %.6f of LML_d of the same specification, otherwise from zeros\n',R.LML_d.LL);
end

%% Choice tasks with different numbers of alternatives
function part_uneven()
for A = [3 4]
    [I,R,E,O] = choices(struct('A',A,'uneven',1)); b = [.3;-.2;.4;-.5;.2;.1]; r = estimate(b,I,R,E,O,0);
    n = E.NAltMissInd; n(n == 0) = NaN; average = E.NAltMiss(max(n,[],1) > min(n,[],1)); LL = -sum(direct(I,E,b,r.err));
    assert(~isempty(average) && any(average == round(average)) == (A == 4) && abs(r.LL-LL) < 1e-9*abs(LL),'LML, %d alternatives, some not available in some choice tasks: LL %.10f, direct %.10f.',A,r.LL,LL);
    fprintf('LML_UNEVEN_PASS %d alternatives, some not available in some choice tasks: LL %.6f\n',A,LL);
end
end

%% No constants-only MNL
function part_mnl0()
[I,R,E,O] = choices(struct); b = [.3;-.2;.4;-.5;.2;.1];
for quiet = 0:1
    E.NoOutput = quiet; a = estimate(b,I,R,E,O,2); r = estimate(b,I,rmfield(R,'MNL0'),E,O,2);
    assert(isequal(r.bhat,a.bhat) && all(isnan(r.stats(2:3))) && isequaln(r.stats([1 4:9]),a.stats([1 4:9])),'LML without MNL0 in Results_old, NoOutput %d: only its log-likelihood and the pseudo-R2 of McFadden are missing.',quiet);
end
fprintf('LML_MNL0_PASS no MNL0 in Results_old: LL %.4f, stats without LL0\n',r.LL);
end

%% Starting values of LML_search
function part_search()
[I,R,E,O] = choices(struct); E.LMLSearchNOrder = 3; E.LMLSearchNTrials = 2; O.MaxIter = 1; E = rmfield(E,'Drawskeep'); %#ok<NASGU>
run = false(2,7,2); run(:,3,:) = true; given = NaN(2,18,7,2); %#ok<NASGU> % step functions (Dist = 4) of order 2 and 3, FullCov 0 and 1, two trials each
[text,~,~,found] = evalc('LML_search(I,R,E,O,given,NaN,[],run)');
first = regexp(text,'Starting values: (\[[^\]]*\])','tokens'); start = cellfun(@(z) str2num(z{1}),first,'UniformOutput',false); %#ok<ST2NM>
assert(numel(start) == 8 && all(cellfun(@any,start([2 4 6 8]))) && all(cellfun(@numel,start) == [3 3 6 6 6 6 9 9]) && all(isfinite(found.LL(:,3,:,:)),'all'),'LML_search: the second trials must start from random values, they started from %s.',strjoin(cellfun(@(z) z{1},first([2 4 6 8]),'UniformOutput',false),', '));
run(:) = false; run(2,3,2) = true; given(2,1:9,3,2) = (1:9)/10; [text,~,~,~] = evalc('LML_search(I,R,E,O,given,NaN,[],run)'); %#ok<ASGLU>
first = regexp(text,'Starting values: (\[[^\]]*\])','tokens','once');
assert(isequal(str2num(first{1}),(1:9)/10),'LML_search: the starting values given for FullCov = 1 were not used (%s).',first{1}); %#ok<ST2NM>
run(:) = false; run(2,1:3,2) = true; [text,~,~,found] = evalc('LML_search(I,R,E,O,[],NaN,[],run)'); % order 3 with correlations, without order 2 and without the model without correlations
first = regexp(text,'Starting values: (\[[^\]]*\])','tokens'); start = cellfun(@(z) str2num(z{1}),first,'UniformOutput',false); %#ok<ST2NM>
assert(all(isfinite(found.LL(2,1:3,2,:)),'all') && ~contains(text,'resulted in estimation error') && ~any([start{[1 3 5]}]) && all(cellfun(@any,start([2 4 6]))),'LML_search, FullCov = 1 without the previous order: LL %s.',mat2str(reshape(found.LL(2,1:3,2,:),3,[]),5));
run(:) = false; run(2,3,:) = true; [text,best] = evalc('LML_search(I,R,E,O,[],NaN,[],run)');
first = regexp(text,'Starting values: (\[[^\]]*\])','tokens');
assert(strcmp(first{3}{1},mat2str([best(2,1:6,3,1) 0 0 0],2)),'LML_search, FullCov = 1, Dist = 4: the first trial starts from %s, the model without correlations has %s.',first{3}{1},mat2str(best(2,1:6,3,1),2));
fprintf('LML_SEARCH_PASS random starting values in the second trials; starting values given for FullCov = 1 are used\n');
end

%% Hessian retained from the optimization
function part_hessian()
for v = {{'a numerical gradient',0,1,'bfgs',3},{'L-BFGS',0,0,'lbfgs',5},{'ConstVarActive = 1',1,0,'',5}}
    [name,constrained,numerical,update,other] = v{1}{:}; [I,R,E,O] = choices(struct('constrained',constrained)); E.NumGrad = numerical; E.BActive = [1 1 1 1 1 1-constrained]; if ~isempty(update), O.HessianApproximation = update; end, if strcmp(update,'lbfgs'), O.MaxIter = 4; end
    k = E.BActive == 1; E.HessEstFix = 0; [r,text] = estimate(zeros(6,1),I,R,E,O); E.HessEstFix = other; a = estimate(zeros(6,1),I,R,E,O);
    assert(r.EstimOpt.HessEstFix == other && contains(text,sprintf('HessEstFix from 0 to %d',other)) && isequal(r.bhat,a.bhat) && all(r.std(k) > 0) && isequaln(r.std,a.std), ...
        'LML with %s and HessEstFix = 0: standard errors %s, with HessEstFix = %d %s.',name,mat2str(r.std(k)',3),other,mat2str(a.std(k)',3));
    fprintf('LML_HESSIAN_PASS %s: HessEstFix = 0 becomes %d\n',name,other);
end
end

%% Held parameters with the trust-region algorithm
function part_region()
[I,R,E,O] = choices(struct); E.BActive = [1 0 1 1 0 1]; b = [0;.5;0;0;-.7;0]; a = estimate(b,I,R,E,O); O.Algorithm = 'trust-region'; O.Hessian = 'off'; r = estimate(b,I,R,E,O);
assert(isequal(r.bhat([2 5]),b([2 5])) && abs(r.LL-a.LL) < 1e-3 && all(isnan(r.std([2 5]))),'LML with trust-region and the built-in Hessian: the parameters held at 0.5 and -0.7 are %s (LL %.5f, quasi-newton %.5f).',mat2str(r.bhat([2 5])',4),r.LL,a.LL);
fprintf('LML_REGION_PASS trust-region with the built-in Hessian: held at 0.5 and -0.7, LL %.5f as with quasi-newton\n',r.LL);
end

%% Distributions on one grid point
function part_collapse()
[I,R,E,O] = choices(struct); E.HessEstFix = 5; O.MaxIter = 0;
for b = [1e4 2e4 3e4 -1e4 -2e4 -3e4;1.5e4 1e4 5e3 -2e4 -1.5e4 -1e4]'
    r = estimate(b,I,R,E,O); d = r.DistStats(:,1:2,1);
    assert(isreal(r.DistStats) && all(isfinite(d(:))) && all(d(:,2) >= 0) && all(d(:,2) < 1e-4),'LML, distributions on one grid point: means and standard deviations %s.',mat2str(d,3));
end
fprintf('LML_COLLAPSE_PASS distributions on one grid point: means %s, standard deviations %s\n',mat2str(d(:,1)',3),mat2str(d(:,2)',3));
end

%% Common
function f = direct(I,E,b,beta)
% Minus log probability of each respondent's choices (N x 1): P = sum_r L(beta_r) w_r / sum_r w_r,
% w_r = exp(b'z_r), z = the powers 1..NOrder of the coefficients normalised to their bounds
% (ordered by power, then by attribute); beta are the K x (NRep*NP) grid points of the draws.
N = E.NP; T = E.NCT; A = E.NAlt; Rn = E.NRep; t = (beta-E.Bounds(:,1))./(E.Bounds(:,2)-E.Bounds(:,1)); z = [];
for o = 1:E.NOrder, z = [z;t.^o]; end %#ok<AGROW>
w = reshape(exp(z'*b(:)),Rn,N); w = w./sum(w,1); f = zeros(N,1);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); X = I.Xa(rows,:); y = reshape(I.Y(rows),A,T); P = 0;
    for r = 1:Rn
        lp = 0; c = beta(:,(n-1)*Rn+r);
        for k = 1:T
            x = X((k-1)*A+(1:A),:); ok = ~isnan(y(:,k)) & ~any(isnan(x),2);
            if any(ok), v = x(ok,:)*c; lp = lp+v(y(ok,k) == 1)-max(v)-log(sum(exp(v-max(v)))); end
        end
        P = P+exp(lp)*w(r,n);
    end
    f(n) = -log(P);
end
end

function [I,R,E,O] = choices(opt)
% Simulated choices: two dummies and -cost with normal coefficients. Options:
% weights = 1; missing = 1 (some choice tasks are missing); A alternatives; uneven = 1 (all
% but the first two alternatives are missing in half of the choice tasks of some
% respondents); constrained = 1 (EstimOpt.ConstVarActive = 1 before DataCleanDCE).
d = struct('weights',0,'missing',0,'A',3,'uneven',0,'constrained',0);
for k = fieldnames(d)', if ~isfield(opt,k{1}), opt.(k{1}) = d.(k{1}); end, end
rng(4,'twister'); N = 50; T = 6; A = opt.A; K = 3; Q = A-1;
X = zeros(A,T,N,K); X(1:Q,:,:,1:2) = randi([0 1],Q,T,N,2); price = [1 2 4 6 8]/2; X(1:Q,:,:,3) = -price(randi(5,Q,T,N));
m = [1.2;1;.6]; s = [.8;.6;.2]; Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*(m+s.*randn(K,1));
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
if opt.missing, for n = 1:3:N, Y(:,[2 5],n) = NaN; end, end
if opt.uneven, for n = 1:4:N, for t = 4:T, Y(1,t,n) = Y(1,t,n)+sum(Y(3:A,t,n)); Y(3:A,t,n) = NaN; end, end, end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}});
if opt.missing || opt.uneven, I.MissingInd = double(isnan(Y(:))); end
if opt.constrained, E.ConstVarActive = 1; end
if opt.weights, w = .5+mod((1:N)',3)/2; I.W = kron(w/mean(w),ones(A*T,1)); end
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'options_LML'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
F = E; F.ConstVarActive = 0; P = optimoptions('fminunc','Algorithm','quasi-newton','GradObj','on','Display','off'); if ~opt.constrained, P = O; end %#ok<NASGU>
[~,R.MNL] = evalc('MNL(I,R,F,P)');
E.WTP_space = 0; E.FullCov = 0; E.Dist = [0 0 0]; E.NOrder = 2; E.NRep = 40; E.NGrid = 100; E.Bounds = [-1 3;-1 3;.05 2]; E.Drawskeep = 1;
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LML from the starting values b (all iterations unless maxIter is given).
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = b(:);
if nargin > 5, O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LML(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

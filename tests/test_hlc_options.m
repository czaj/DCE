function test_hlc_options(parts)
% HLC: data and options that stopped the model (synthetic data, a few seconds each part).
% 'missing'  missing values (NaN) of an ordered-probit or MNL indicator: every NaN was counted
%          as a level of its own, so the model expected more parameters than it has and
%          refused correct starting values ("No starting values available").
%          The log-likelihood equals a direct computation in which a missing indicator
%          drops out of the likelihood of its respondent. The output says how many are missing.
% 'recode'  an MNL indicator whose levels do not start at 1, with missing choices: HLC renumbers
%          the levels from 1, but did so only on the rows of observed choices, so a respondent
%          whose first choice task is missing kept the old code and the indicator seemed to
%          have more levels ("No starting values available", or another model if the number
%          of parameters happened to fit). The likelihood does not depend on the coding.
% 'namesc'  names of two or more class-membership covariates (EstimOpt.NamesC) given as a
%          column stopped the model ("Dimensions of arrays being concatenated are not
%          consistent"); a row worked. Both give the same names.
% 'strnorm'  EstimOpt.StrNorm and EstimOpt.MeaExpNorm with zeros (some covariates of the
%          structural and of the measurement equations not standardised) stopped the
%          model: the means of all columns were subtracted from the selected ones. With a
%          wrong number of entries a warning said "variables not normalized" and the model
%          stopped all the same; it goes on, with the covariates as they are.
% 'auxiliary'  starting values from MIMIC: HLC first estimates an MNL and an LC with the
%          latent variable as a class covariate. They were to be silent (the field was
%          spelt EstimOpt0.DISPLAY), but printed their tables and wrote their results
%          files under the user's project name, replacing the user's own MNL results file
%          and adding an LC one; without Results_old.MNL the auxiliary LC stopped ("run MNL
%          first") although an MNL had just been estimated for it. With covariates of scale in
%          the data, which HLC does not have, the auxiliary models used them and HLC got too
%          many starting values; with EstimOpt.ConstVarActive = 1 the auxiliary MNL stopped
%          ("Constraints not provided"); with EstimOpt.NLTVariables, an option of MNL and MXL, the
%          auxiliary MNL had more parameters than LC could start from; Results.INPUT.Xc was overwritten.
% 'zinb'  a zero-inflated negative binomial indicator (MeaSpecMatrix = 6), which the
%          likelihood, the output and HMNL, HMXL and MIMIC have, stopped HLC ("Initial point
%          must be non-empty"): its parameters were not counted. The log-likelihood equals
%          a direct computation, also in the legacy path (EstimOpt.HybridBlockSize = 0).
% 'constvaractive'  EstimOpt.ConstVarActive = 1 (fmincon with equality constraints) stopped HLC:
%          "Supplied function ... returned NaN when evaluated; FMINCON cannot continue" at a
%          trial point without a finite likelihood. The optimizer now rejects such points;
%          the held parameter keeps its starting value and the likelihood equals the one of
%          fminunc with the same BActive.
% 'legacy'  the legacy likelihood (EstimOpt.HybridBlockSize = 0) with missing data: every
%          respondent with an unavailable alternative or a missing indicator value got
%          -log(realmin) = 708.4 as his or her contribution, and missing values of an
%          ordered or MNL indicator were counted as levels. It equals the direct computation
%          and the default path.
% 'unused'  covariates of means (INPUT.Xm) and of scale (INPUT.Xs), which HLC does not have,
%          were ignored without a word: now a warning.
% 'labels'  Draws = 7 (MLHS) had no description in the output: the row "Simulation with" was
%          empty; the heading of the measurement equations was misspelt, as in HMNL, HMXL, MIMIC.
% 'hessian'  the default, HessEstFix = 5 (differences of the log-likelihood), does not depend on the units of the
%          attributes; standard errors when the Hessian the optimizer returns (HessEstFix = 0)
%          is not the observed one: HLC has no analytical gradient, so with a held parameter
%          (BActive) or NumGrad = 1 fminunc differenced a gradient that is a finite difference
%          and there were no standard errors; with ConstVarActive = 1 fmincon returned its
%          quasi-Newton approximation; with L-BFGS fminunc returns none and HLC stopped after
%          the estimation. They equal second differences of the likelihood. An optimization stopped by
%          the user's OutputFcn (a time limit) returned no Hessian either and HLC stopped as well.
% 'robust'  EstimOpt.RobustStd = 1: the sandwich covariance (Results.ihess) was symmetric only up
%          to rounding, and with an ill-conditioned Hessian HLC stopped after the estimation. It
%          is symmetric.
% 'stream'  the draws are seeded with EstimOpt.Seed1; the caller's random stream was left at that
%          seed, so data drawn after every estimation of a simulation study were the same from
%          the second replication on. The stream is as it was, also when it is a RandStream
%          object of the caller (one substream per replication); the draws of the model as well.
% 'skipped'  structural covariates, indicators, covariates of the measurement equations and of
%          class membership that are empty (NaN) in the rows of skipped choice tasks: they were
%          read from the first row of every respondent, so HLC stopped, or took the indicator
%          for missing, if a first choice task was skipped. The result is the one with the
%          values given in every row.
% 'checks'  EstimOpt.HessEstFix = 6 stopped HLC after the estimation; an unknown MeaSpecMatrix gave
%          "No starting values available"; HMNL results with a scale parameter gave "Unexpected
%          measurement parameter count". Now the errors HLC:HessEstFix, HLC:MeaSpecMatrix and
%          HLC:StartingValues before the estimation. NaN in the starting values with RealMin > 0 or the
%          old likelihood was returned as the solution (exitf = 1): HLC:NonFiniteStart, as with RealMin = 0.
% 'trustregion'  OptimOpt.Algorithm = 'trust-region': HLC switched the user-supplied gradient off
%          and fminunc refused to start. It uses the numerical gradient with the BHHH Hessian; from
%          the solution of the quasi-Newton algorithm it does not move.
% 'flat'   parameters without curvature (an attribute that never varies) were left out of the
%          number of parameters, k, and so of AIC and BIC; LC and MXL count them.
% 'syntax'  the call without earlier results that the header documents, HLC(INPUT,EstimOpt,OptimOpt),
%          stopped with an error about a property of the optimizer options. It works; the
%          starting values then come from the backup, or the error says that there are none.
% 'backup'  GWMNL leaves a matrix in the global B_backup, one column per respondent. With as many
%          rows as HLC has parameters it was taken for starting values and HLC stopped. It is not
%          used; a vector of the right length is.
% 'manyindicators'  21 indicators, the first one zero-inflated Poisson: the estimates of its count
%          part were stored as Results.Xmea21 and replaced by those of indicator 21, in Results
%          and in the table. They are in Results.Xmea2_1; with fewer indicators in Xmea21.
% 'novariation'  a structural covariate and a covariate of the measurement equations that are the
%          same for all respondents were divided by a standard deviation of zero and HLC stopped.
%          It says which they are and leaves their coefficients without standard errors. A column of 0.1,
%          whose standard deviation is 1e-17 and not zero, became a column of -1 and no parameter had
%          a standard error; nor did any with HessEstFix = 0 if these coefficients started at 0
%          (as they do after MIMIC): fminunc differences with a step of 0 for a parameter that is exactly 0.
% 'hmnlstart'  starting values from HMNL: for a model in WTP-space HLC divided the first estimates of
%          HMNL by the cost coefficient also when HMNL was in WTP-space and they were WTP already;
%          with a cost coefficient of 0.01 HLC stopped 66 log-likelihood points below the maximum and
%          reported convergence. The parameter of a lognormal coefficient (Dist = 1) is now its exponent.
if nargin < 1, parts = {'missing','recode','namesc','strnorm','auxiliary','zinb','constvaractive','legacy','unused','labels','hessian','robust','stream','skipped','checks','trustregion','flat','syntax','backup','manyindicators','novariation','hmnlstart'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Missing values of the indicators
function part_missing()
[I,E,b] = choices();
rows = reshape(1:numel(I.Y),E.NAlt*E.NCT,E.NP);
I.Xmea(rows(:,3:7:end),2) = NaN; I.Xmea(rows(:,5:9:end),1) = NaN;
[I,R,E,O] = prepare(I,E);
[r,text] = estimate(b,I,R,E,O,0);
LL = -sum(directHLC(I,r.EstimOpt,b));
assert(numel(r.bhat) == numel(b) && size(r.DetailsM,1) == 7,'HLC with missing indicator values: %d parameters, %d of them in the measurement equations (16 and 7 expected).',numel(r.bhat),size(r.DetailsM,1));
assert(abs(r.LL-LL) < 1e-9*abs(LL),'HLC with missing indicator values: LL %.10f, direct %.10f.',r.LL,LL);
assert(contains(text,'Measurement variable 1 is missing for 11 of 100') && contains(text,'Measurement variable 2 is missing for 14 of 100'),'HLC with missing indicator values: the output does not say how many there are.');
r = estimate(b,I,R,E,O,3);
assert(isfinite(r.LL) && r.LL > LL && r.exitf >= 0,'HLC with missing indicator values does not improve on its starting values.');
fprintf('HLC_MISSING_INDICATORS_PASS LL %.6f at the starting values\n',LL);
end

%% Names of the class-membership covariates
function part_namesc()
[I,E,b] = choices(); rng(12,'twister'); I.Xc = repelem(randn(E.NP,2),E.NAlt*E.NCT,1);
b = [b(1:7);0;0;b(8:end)]; names = {'age';'income'};
for shape = 1:2
    F = E; F.NamesC = names; if shape == 2, F.NamesC = names'; end
    [J,R,F,O] = prepare(I,F);
    r = estimate(b,J,R,F,O,0);
    assert(isequal(r.EstimOpt.NamesC,{'Cons';'age';'income';'LV 1'}),'HLC, NamesC as a %d x %d cell: the names of the class-membership parameters are wrong.',size(F.NamesC));
end
fprintf('HLC_NAMESC_PASS\n');
end

%% Standardising some of the covariates only
function part_strnorm()
[I,E,b] = choices(); rng(13,'twister'); rows = E.NAlt*E.NCT;
second = 3+2*randn(E.NP,1); extra = [1+randn(E.NP,1),5+3*randn(E.NP,1)];
I.Xstr = [I.Xstr,repelem(second,rows,1)]; I.Xmea_exp = repelem(extra,rows,1);
E.StrNorm = [1 0]; E.MeaExpNorm = [0 1];
b = [b(1:9);0;b(10:11);0;0;b(12:13);0;0;b(14:16)]; % a second structural parameter, two covariates in each measurement equation
[J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,0);
xs = r.INPUT.Xstr; xe = r.INPUT.Xmea_exp;
assert(abs(mean(xs(:,1))) < 1e-12 && abs(std(xs(:,1))-1) < 1e-12 && isequal(xs(:,2),second),'HLC, StrNorm = [1 0]: the first structural covariate should be standardised, the second left as it is.');
assert(isequal(xe(:,1),extra(:,1)) && abs(mean(xe(:,2))) < 1e-12 && abs(std(xe(:,2))-1) < 1e-12,'HLC, MeaExpNorm = [0 1]: the second covariate of the measurement equations should be standardised, the first left as it is.');
assert(isfinite(r.LL) && numel(r.bhat) == numel(b),'HLC with StrNorm and MeaExpNorm: no finite likelihood.');
E.StrNorm = [1 1 1]; E.MeaExpNorm = [1 1 1]; [J,R,F,O] = prepare(I,E);
[r,text] = estimate(b,J,R,F,O,0);
assert(contains(text,'variables not normalized') && isequal(r.INPUT.Xstr,[I.Xstr(1:rows:end,1),second]) && isequal(r.INPUT.Xmea_exp,extra),'HLC, three entries in StrNorm and MeaExpNorm for two covariates: expected a warning and the covariates as they are.');
fprintf('HLC_STRNORM_PASS LL %.6f\n',r.LL);
end

%% Starting values from MIMIC: the auxiliary MNL and LC
function part_auxiliary()
[I,E,b] = choices(); out = tempname; mkdir(out); tidy = onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
E.OutputDir = out; E.Display = 1;
[J,R,F,O] = prepare(I,E);
[~,R.MNL] = evalc('MNL(J,R,F,O)'); % the user's own MNL, with its results file
own = dir(fullfile(out,'MNL_results*.xlsx'));
assert(isscalar(own),'The example needs the results file of the user''s MNL.');
R.MIMIC.bhat = b(9:end); % structural and measurement parameters, as MIMIC returns them
pause(1.1);
[r,text] = estimate([],J,R,F,O,2);
files = dir(fullfile(out,'*.xlsx')); names = {files.name}; mnl = files(strcmp(names,own.name));
assert(isfinite(r.LL) && contains(text,'Estimating additional LC'),'HLC did not start from MIMIC.');
assert(mnl.datenum == own.datenum && mnl.bytes == own.bytes,'HLC, starting values from MIMIC: the results file of the user''s MNL was written again.');
assert(~any(startsWith(names,'LC_')) && any(startsWith(names,'HLC_')),'HLC, starting values from MIMIC: results files %s (an HLC file and no LC file expected).',strjoin(names,', '));
assert(isempty(regexp(text,'(^|[^H])(LC|MNL)\s+in preference-space','once')),'HLC, starting values from MIMIC: the table of an auxiliary model was printed.');
r = estimate([],J,rmfield(R,'MNL'),F,O,2);
assert(isfinite(r.LL),'HLC, starting values from MIMIC without Results_old.MNL: no result.');
assert(isequal(r.INPUT.Xc,ones(numel(I.Y),1)),'HLC, starting values from MIMIC: Results.INPUT.Xc is not the constant of the class membership.');
I.Xs = repelem(double(rand(E.NP,1) > .5),E.NAlt*E.NCT,1); E.Display = 0; [J,R,F,O] = prepare(I,E); R.MIMIC.bhat = b(9:end);
r = estimate([],J,R,F,O,2);
assert(isfinite(r.LL) && numel(r.bhat) == numel(b),'HLC, starting values from MIMIC with INPUT.Xs: %d parameters, %d expected.',numel(r.bhat),numel(b));
F.NLTVariables = 2; F.NLTType = 2; s = estimate([],J,R,F,O,0);
assert(numel(s.bhat) == numel(b) && numel(s.MNL.bhat) == 3,'HLC, starting values from MIMIC with EstimOpt.NLTVariables of an earlier MNL: %d parameters, %d expected.',numel(s.bhat),numel(b));
E.ConstVarActive = 1; E.RealMin = 1; [J,R,F,O] = prepare(I,E); R.MIMIC.bhat = b(9:end); F.BActive = ones(1,numel(b)); F.BActive(end) = 0;
r = estimate([],J,R,F,O,2);
assert(isfinite(r.LL) && abs(r.bhat(end)-b(end)) < 1e-8,'HLC, starting values from MIMIC with ConstVarActive = 1: held parameter %.6f, its starting value %.6f.',r.bhat(end),b(end));
fprintf('HLC_AUXILIARY_MODELS_PASS files: %s\n',strjoin(names,', '));
end

%% Zero-inflated negative binomial indicator
function part_zinb()
[I,E,b] = choices(); rng(14,'twister'); x = I.Xstr(1:E.NAlt*E.NCT:end);
counts = poissrnd(exp(.6+.4*x)).*(rand(E.NP,1) > .3);
I.Xmea = repelem(counts,E.NAlt*E.NCT,1); E.MeaSpecMatrix = 6; E.MeaMatrix = 1;
b = [b(1:9);-.8;-.4;.6;.4;log(2)]; % zero inflation (constant, LV), negative binomial (constant, LV), log theta
for legacy = 0:1
    F = E; if legacy, F.HybridBlockSize = 0; end
    [J,R,F,O] = prepare(I,F);
    r = estimate(b,J,R,F,O,0);
    LL = -sum(directHLC(J,r.EstimOpt,b));
    assert(numel(r.bhat) == numel(b) && size(r.DetailsM,1) == 5,'HLC with a ZINB indicator: %d parameters, %d of them in the measurement equation (14 and 5 expected).',numel(r.bhat),size(r.DetailsM,1));
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'HLC with a ZINB indicator (legacy path: %d): LL %.10f, direct %.10f.',legacy,r.LL,LL);
end
fprintf('HLC_ZINB_PASS LL %.6f\n',LL);
end

%% Equality constraints (fmincon)
function part_constvaractive()
[I,E,b] = choices(); b(1) = .9; active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active;
held = estimate(b,J,R,F,O,60);
E.ConstVarActive = 1; [J,R,F,O] = prepare(I,E); F.BActive = active;
assert(isa(O,'optim.options.Fmincon'),'DataCleanDCE should return fmincon options for ConstVarActive = 1.');
first = estimate(b,J,R,F,O,60); % from the same starting values: fmincon tries points without a finite likelihood
assert(abs(first.bhat(1)-b(1)) < 1e-8 && isnan(first.std(1)) && first.LL > held.LL-1,'HLC, ConstVarActive = 1: held parameter %.6f (start %.6f), LL %.4f (fminunc with the same BActive %.4f).',first.bhat(1),b(1),first.LL,held.LL);
r = estimate(held.bhat,J,R,F,O,60); % from the solution of fminunc: the two optimizers need not reach the same local maximum
assert(abs(r.bhat(1)-b(1)) < 1e-8 && abs(r.LL-held.LL) < 1e-3,'HLC, ConstVarActive = 1: LL %.6f from the solution of fminunc with the same BActive (%.6f).',r.LL,held.LL);
fprintf('HLC_CONSTVARACTIVE_PASS LL %.6f (fminunc %.6f), %d trial points rejected\n',first.LL,held.LL,first.RejectedEvaluations);
end

%% The legacy likelihood with unavailable alternatives and missing indicator values
function part_legacy()
[I,E,b] = choices(); A = E.NAlt; T = E.NCT;
rows = reshape(1:numel(I.Y),A*T,E.NP);
I.Xmea(rows(:,3:7:end),2) = NaN; I.Xmea(rows(:,5:9:end),1) = NaN;
y = reshape(I.Y,A,T,E.NP); M = zeros(A,T,E.NP); M(A,2,1:3:end) = 1; % the last alternative of the second task is not available to every third respondent
for n = 1:3:E.NP, if y(A,2,n) == 1, y(:,2,n) = [1;zeros(A-1,1)]; end, end
y(M == 1) = NaN; I.Y = y(:); I.MissingInd = M(:);
[J,R,F,O] = prepare(I,E);
new = estimate(b,J,R,F,O,0); F.HybridBlockSize = 0; old = estimate(b,J,R,F,O,0);
LL = -sum(directHLC(J,new.EstimOpt,b));
assert(abs(new.LL-LL) < 1e-9*abs(LL),'HLC with missing data: LL %.10f, direct %.10f.',new.LL,LL);
assert(abs(old.LL-LL) < 1e-9*abs(LL),'HLC with missing data, legacy path: LL %.10f, direct %.10f.',old.LL,LL);
fprintf('HLC_LEGACY_MISSING_PASS LL %.6f in both paths\n',LL);
end

%% Inputs that HLC does not use
function part_unused()
[I,E,b] = choices(); rng(15,'twister'); I.Xs = repelem(double(rand(E.NP,1) > .5),E.NAlt*E.NCT,1);
[J,R,F,O] = prepare(I,E);
[r,text] = estimate(b,J,R,F,O,0);
assert(contains(text,'INPUT.Xs') && numel(r.bhat) == numel(b),'HLC with INPUT.Xs: no warning that the covariates of scale are not used.');
fprintf('HLC_UNUSED_INPUT_PASS\n');
end

%% Rows and headings of the output
function part_labels()
[I,E,b] = choices(); out = tempname; mkdir(out); tidy = onCleanup(@() rmdir(out,'s')); %#ok<NASGU>
E.Draws = 7; E.Display = 1; E.OutputDir = out;
[J,R,F,O] = prepare(I,E);
[r,text] = estimate(b,J,R,F,O,0);
first = r.R_out(:,1); first(~cellfun(@ischar,first)) = {''};
label = r.R_out(strcmp(first,'Simulation with'),2);
assert(isscalar(label) && ischar(label{1}) && contains(label{1},'MLHS'),'HLC, Draws = 7: the output does not describe the draws.');
assert(numel(strfind(text,'Measurement equation for:')) == 2 && ~contains(text,'easurment'),'HLC: the headings of the two measurement equations.');
fprintf('HLC_LABELS_PASS %s\n',label{1});
end

%% An MNL indicator that is not coded from 1, with missing choice tasks
function part_recode()
[I,E,b] = choices(); E.MeaSpecMatrix = [0 1]; b = [b(1:12);.2;.5;.1;.8;-.3;1.1]; % MNL: constant and LV for the levels 2, 3 and 4
y = reshape(I.Y,E.NAlt,E.NCT,E.NP); M = zeros(size(y)); M(:,1,1:3:end) = 1; y(M == 1) = NaN; % every third respondent skipped the first choice task
I.Y = y(:); I.MissingInd = M(:); LL = zeros(1,2);
for shift = 0:1 % the indicator coded 1 to 4, then 0 to 3
    J = I; J.Xmea(:,2) = J.Xmea(:,2)-shift;
    [J,R,F,O] = prepare(J,E);
    r = estimate(b,J,R,F,O,0);
    assert(numel(r.bhat) == numel(b) && isequal(unique(r.INPUT.Xmea(:,2))',1:4),'HLC, MNL indicator coded from %d: %d parameters (%d expected), levels %s.',1-shift,numel(r.bhat),numel(b),mat2str(unique(r.INPUT.Xmea(:,2))'));
    LL(shift+1) = r.LL;
end
assert(abs(LL(2)-LL(1)) < 1e-10*abs(LL(1)),'HLC: LL %.8f with an MNL indicator coded 1 to 4, %.8f with the same indicator coded 0 to 3.',LL(1),LL(2));
fprintf('HLC_RECODE_PASS LL %.6f with both codings\n',LL(1));
end

%% Standard errors when the optimizer does not return the observed Hessian
function part_hessian()
[I,E,b] = smaller(); active = ones(1,numel(b)); active(1) = 0; E.NRep = 20;
[J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 0;
r = estimate(b,J,R,F,O,60); z = draws(r.EstimOpt); x = r.bhat; free = find(active == 1); n = numel(free); H = zeros(n); s = 1e-3*max(1,abs(x)); D = diag(s);
f = @(y) sum(LL_hlc(r.INPUT.YY,r.INPUT.Xa,r.INPUT.XXc,r.INPUT.Xstr,r.INPUT.Xmea,r.INPUT.Xmea_exp,z,r.EstimOpt,y));
for i = 1:n, for k = 1:i, u = D(:,free(i)); v = D(:,free(k)); H(i,k) = (f(x+u+v)-f(x+u-v)-f(x-u+v)+f(x-u-v))/(4*s(free(i))*s(free(k))); H(k,i) = H(i,k); end, end
reference = sqrt(diag(inv(H))); q = r.std(free)./reference;
assert(r.EstimOpt.HessEstFix == 3 && isnan(r.std(1)) && all(isfinite(q)) && max(abs(q-1)) < .05,'HLC, BActive: HessEstFix used %d (3 expected), %d of %d standard errors, relative to second differences %.3f to %.3f.',r.EstimOpt.HessEstFix,sum(isfinite(q)),n,min(q),max(q));
E.ConstVarActive = 1; [J,R,F,O] = prepare(I,E); F.BActive = active; F.HessEstFix = 0;
c = estimate(x,J,R,F,O,60); p = c.std(free)./reference;
assert(c.EstimOpt.HessEstFix == 3 && all(isfinite(p)) && max(abs(p-1)) < .05,'HLC, ConstVarActive = 1: HessEstFix used %d (3 expected), standard errors relative to second differences %.3f to %.3f.',c.EstimOpt.HessEstFix,min(p),max(p));
E.ConstVarActive = 0; [J,R,F,O] = prepare(I,E); F.HessEstFix = 0; O.HessianApproximation = 'lbfgs'; l = estimate(x,J,R,F,O,0);
assert(l.EstimOpt.HessEstFix == 3 && ~isempty(l.hess),'HLC, L-BFGS: HessEstFix used %d (3 expected).',l.EstimOpt.HessEstFix);
[J,R,F,O] = prepare(I,E); F.HessEstFix = 0; d = estimate(b,J,R,F,O,3); O.OutputFcn = @(v,values,state) strcmp(state,'iter') && values.iteration >= 3; s = estimate(b,J,R,F,O,[]);
assert(s.exitf == -1 && isequal(s.bhat,d.bhat) && isequal(s.hess,d.hess) && isequaln(s.std,d.std),'HLC stopped by OutputFcn after 3 iterations: exit flag %d; its Hessian is not that of the same point after a limit of 3 iterations.',s.exitf);
[J,R,F,O] = prepare(I,E); F.HessEstFix = 5; a = estimate(x,J,R,F,O,0); u = ones(size(x)); u([1 size(J.Xa,2)+1]) = 1e4; J.Xa(:,1) = J.Xa(:,1)*1e4; r = estimate(x./u,J,R,F,O,0); gap = max(abs(r.std.*u./a.std-1)); % the default
assert(gap < 1e-3 && a.EstimOpt.HessEstFix == 5 && r.EstimOpt.HessEstFix == 5,'HLC, HessEstFix = 5: standard errors differ by %.2g when an attribute is multiplied by 1e4 (HessEstFix used %d and %d).',gap,a.EstimOpt.HessEstFix,r.EstimOpt.HessEstFix);
fprintf('HLC_OPTIMIZER_HESSIAN_PASS relative standard errors: BActive %.4f to %.4f, ConstVarActive = 1 %.4f to %.4f\n',min(q),max(q),min(p),max(p));
end

function z = draws(E)
% The draws of the latent variable made from the settings of the model, one row.
E = dceSimulationDefaults(E); rng(E.Seed1); z = -sqrt(2)*erfcinv(2*dceQuasiDraws(E,1))';
end

%% The caller's random stream
function part_stream()
[I,E,b] = choices();
for method = [6 1] % quasi-random draws; draws from the global stream itself
    E.Draws = method; [J,R,F,O] = prepare(I,E);
    rng(20261224,'twister'); expected = rand(1,3);
    rng(20261224,'twister'); drawn = rand; r1 = estimate(b,J,R,F,O,1); drawn(2) = rand; r2 = estimate(b,J,R,F,O,1); drawn(3) = rand;
    assert(isequal(drawn,expected),'HLC, Draws = %d: the caller''s random stream was changed (drew %s, expected %s).',method,mat2str(drawn,6),mat2str(expected,6));
    assert(isequal(r1.LL,r2.LL) && isequal(r1.bhat,r2.bhat) && isequal(r1.PClass,r2.PClass),'HLC, Draws = %d: two identical calls gave different results.',method);
    own = RandStream('mrg32k3a','Seed',5); before = RandStream.setGlobalStream(own); putStream = onCleanup(@() RandStream.setGlobalStream(before)); % a caller with a stream of his or her own
    own.Substream = 3; expected = rand(1,2); own.Substream = 3; drawn = rand; estimate(b,J,R,F,O,1); drawn(2) = rand;
    assert(RandStream.getGlobalStream == own && isequal(drawn,expected),'HLC, Draws = %d: the caller''s own stream object is not the global stream any more, or its state has changed.',method);
    clear putStream
end
fprintf('HLC_RANDOM_STREAM_PASS\n');
end

%% Variables of the respondent that are empty in the rows of skipped choice tasks
function part_skipped()
[I,E,b] = choices(); rng(17,'twister'); rows = E.NAlt*E.NCT;
I.Xc = repelem(randn(E.NP,1),rows,1); I.Xmea_exp = repelem(randn(E.NP,1),rows,1);
b = [b(1:7);.2;b(8:11);.1;b(12:13);.1;b(14:16)]; % one covariate of class membership and one in each measurement equation
skipped = false(E.NCT,E.NP); skipped(1,1:3:end) = true; skipped(4,2:3:end) = true;
I.MissingInd = double(repelem(skipped(:),E.NAlt,1)); I.Y(I.MissingInd == 1) = NaN;
K = I; for name = {'Xstr','Xmea','Xc','Xmea_exp'}, K.(name{1})(I.MissingInd == 1,:) = NaN; end
[J,R,F,O] = prepare(I,E); full = estimate(b,J,R,F,O,2);
[J,R,F,O] = prepare(K,E); r = estimate(b,J,R,F,O,2);
assert(isequal(r.bhat,full.bhat) && r.LL == full.LL && all(isfinite(r.INPUT.Xmea),'all'),'HLC with empty variables in the rows of skipped choice tasks: LL %.6f, with values in every row %.6f.',r.LL,full.LL);
fprintf('HLC_SKIPPED_ROWS_PASS LL %.6f\n',r.LL);
end

%% Options and starting values that cannot be used
function part_checks()
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); ids = {'','',''};
R.HMNL.bhat = [b(1:3);.1;.1;.1;.2;b(9:end)]; % attributes, interactions with the latent variable, a scale parameter, the rest
try, estimate([],J,R,F,O,0); catch problem, ids{1} = problem.identifier; end
F.HessEstFix = 6;
try, estimate(b,J,R,F,O,0); catch problem, ids{2} = problem.identifier; end
F.HessEstFix = 1; F.MeaSpecMatrix = [0 7];
try, estimate(b,J,R,F,O,0); catch problem, ids{3} = problem.identifier; end
assert(isequal(ids,{'HLC:StartingValues','HLC:HessEstFix','HLC:MeaSpecMatrix'}),'HLC: expected the errors HLC:StartingValues, HLC:HessEstFix and HLC:MeaSpecMatrix, got "%s", "%s" and "%s".',ids{:});
c = b; c(1) = NaN; [J,R,F,O] = prepare(I,E); F(2) = F; F(1).RealMin = 1; F(2).HybridBlockSize = 0; ids = {'',''}; % both replace a likelihood that is not finite by a floor
for k = 1:2, try, estimate(c,J,R,F(k),O,2); catch problem, ids{k} = problem.identifier; end, end
assert(all(strcmp(ids,'HLC:NonFiniteStart')),'HLC, NaN in the starting values: expected the error HLC:NonFiniteStart with RealMin = 1 and with the old likelihood, got "%s" and "%s".',ids{:});
fprintf('HLC_CHECKS_PASS\n');
end

%% Trust-region algorithm
function part_trustregion()
[I,E,b] = smaller(); [J,R,F,O] = prepare(I,E); quasi = estimate(b,J,R,F,O,[]);
O.Algorithm = 'trust-region'; first = estimate(b,J,R,F,O,0); r = estimate(b,J,R,F,O,[]); stay = estimate(quasi.bhat,J,R,F,O,[]);
F.BActive = ones(1,numel(b)); F.BActive(2) = 0; held = estimate(b,J,R,F,O,10); assert(held.bhat(2) == b(2) && held.LL > first.LL,'HLC, trust-region: a parameter held at %.4f ends at %.4f.',b(2),held.bhat(2));
assert(r.exitf > 0 && r.LL > first.LL+1 && abs(stay.LL-quasi.LL) < 1e-6,'HLC, trust-region: LL %.6f from %.6f; from the quasi-Newton solution %.6f (%.6f).',r.LL,first.LL,stay.LL,quasi.LL);
fprintf('HLC_TRUST_REGION_PASS LL %.6f, quasi-Newton %.6f\n',r.LL,quasi.LL);
end

%% Symmetry of the robust covariance
function part_robust()
[I,E,b] = smaller(); active = ones(1,numel(b)); active(1) = 0; E.NRep = 20;
[J,R,F,O] = prepare(I,E); F.BActive = active; F.RobustStd = 1; F.HessEstFix = 3;
r = estimate(b,J,R,F,O,60);
assert(isequaln(r.ihess,r.ihess') && isequal(isfinite(r.std(:)'),active == 1),'HLC, RobustStd = 1: %d of %d standard errors, largest difference between the covariance matrix and its transpose %.1e.',sum(isfinite(r.std)),numel(b)-1,max(abs(r.ihess-r.ihess'),[],'all'));
fprintf('HLC_ROBUST_SYMMETRIC_PASS\n');
end

%% Number of parameters with an attribute that has no effect
function part_flat()
[I,E,b] = choices(); I.Xa(:,2) = 0; [J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,3);
assert(isequal(find(isnan(r.std))',[2 5]) && r.stats(9) == numel(b) && abs(r.stats(5)-(2*numel(b)-2*r.LL)/r.stats(7)) < 1e-12,'HLC with an attribute without effect: k = %d (%d expected), AIC/n %.6f.',r.stats(9),numel(b),r.stats(5));
fprintf('HLC_FLAT_PARAMETERS_PASS k = %d\n',r.stats(9));
end

%% The call with three arguments
function part_syntax()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); O.MaxIter = 3; full = estimate(b,J,R,F,O,3); message = '';
B_backup = b; [~,r] = evalc('HLC(J,F,O)');
B_backup = []; try, evalc('HLC(J,F,O)'); catch problem, message = problem.message; end
assert(isequal(r.bhat,full.bhat) && r.LL == full.LL && contains(message,'No starting values available'),'HLC(INPUT,EstimOpt,OptimOpt): LL %.6f, with Results_old %.6f; without starting values: "%s".',r.LL,full.LL,message);
fprintf('HLC_SYNTAX_PASS LL %.6f\n',r.LL);
end

%% A matrix in the global backup of starting values
function part_backup()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,E,b] = choices(); [J,R,F,O] = prepare(I,E); O.MaxIter = 1; message = ''; %#ok<ASGLU>
B_backup = repmat(b,1,4); try, evalc('HLC(J,R,F,O)'); catch problem, message = problem.message; end
B_backup = b; [~,s] = evalc('HLC(J,R,F,O)');
assert(contains(message,'No starting values available') && isequal(s.b0_old(:),b),'HLC with a matrix in B_backup and no other starting values: "%s".',message);
fprintf('HLC_BACKUP_PASS\n');
end

%% Names of the count parts with many indicators
function part_manyindicators()
[I,E,b] = choices(); mea = I.Xmea(:,1); rng(3,'twister'); zip = repelem(poissrnd(2,E.NP,1).*(rand(E.NP,1) > .3),E.NAlt*E.NCT,1);
folder = tempname; mkdir(folder); removeFolder = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
for M = [2 21]
    I.Xmea = [zip,repmat(mea,1,M-1)]; E.MeaSpecMatrix = [5 zeros(1,M-1)]; E.MeaMatrix = ones(1,M); E.Display = 1; E.OutputDir = folder;
    [J,R,F,O] = prepare(I,E); r = estimate([b(1:9);-1;.2;.6;.3;repmat(b(10:12),M-1,1)],J,R,F,O,0);
    if M == 2, field = 'Xmea21'; else, field = 'Xmea2_1'; end
    assert(isfield(r,field) && isequal(r.(field)(:,1),r.bhat(12:13)) && isequal(r.(sprintf('Xmea%d',M))(:,1),r.bhat(end-2:end)) && sum(strcmp(r.R_out(:),'Poisson model')) == 1,...
        'HLC with %d indicators: Results or the table has no count part of the first one (Results.%s).',M,field);
end
fprintf('HLC_MANY_INDICATORS_PASS\n');
end

%% Covariates without variation
function part_novariation()
for value = [2 .1] % the standard deviation of a column of 0.1 is not zero but rounding noise
    [I,E,b] = smaller(); I.Xstr(:,2) = value/2; I.Xmea_exp = repmat(value,size(I.Y)); [J,R,F,O] = prepare(I,E); start = [b(1:7);0;b(8:9);0;b(10)];
    [r,text] = estimate(start,J,R,F,O,3);
    assert(contains(text,'Structural variable 2 is the same for all respondents') && contains(text,'Covariate 1 of the measurement equations is the same') && isequal(find(isnan(r.std))',[8 11]) && all(isfinite(r.PClass)),'HLC with covariates without variation (%g and %g): parameters %s have no standard error (8 and 11 expected).',value/2,value,mat2str(find(isnan(r.std))'));
    F.HessEstFix = 0; r = estimate(start,J,R,F,O,0); % the Hessian of fminunc at the starting values
    assert(all(isfinite(r.hess),'all') && isequal(find(r.EstimOpt.BLimit),[8 11]),'HLC with covariates without variation (%g and %g) whose coefficients are 0: %d elements of the Hessian of the optimizer are not finite, parameters %s have no curvature (8 and 11 expected).',value/2,value,sum(~isfinite(r.hess),'all'),mat2str(find(r.EstimOpt.BLimit)));
end
fprintf('HLC_NO_VARIATION_PASS LL %.6f\n',r.LL);
end

%% Starting values from HMNL
function part_hmnlstart()
[I,E,b] = choices(); rest = [.1;.1;.1;b(9:end)]; % interactions with the latent variable, structural and measurement parameters
for k = 1:3
    F = E; F.WTP_space = double(k < 3); [J,R,F,O] = prepare(I,F);
    if k == 1, h = [40;60;.02]; from = struct('WTP_space',1,'Dist',[0;0;0]); expected = h; w = 'HMNL and HLC in WTP-space';
    elseif k == 2, h = [.8;1.2;.02]; from = struct('WTP_space',0,'Dist',[0;0;0]); expected = [40;60;.02]; w = 'HLC in WTP-space, HMNL in preference space';
    else, h = [.8;1.2;log(.02)]; from = struct('WTP_space',0,'Dist',[0;0;1]); expected = [.8;1.2;.02]; w = 'HMNL with a lognormal cost coefficient'; end
    R.HMNL = struct('bhat',[h;rest],'EstimOpt',from); r = estimate([],J,R,F,O,0); q = r.b0_old(1:6)./[expected;expected]; % random numbers between 0 and 0.8, EstimOpt.jitter1
    assert(all(q >= 0 & q <= .8),'HLC, %s: the starting values are %s times the coefficients of HMNL (0 to 0.8 expected).',w,mat2str(q',3));
end
fprintf('HLC_HMNL_START_PASS\n');
end

%% Helpers
function [I,E,b] = smaller()
% choices() without the second attribute and the ordered indicator, 10 parameters: for the parts that need the numerical Hessian or many iterations.
[I,E,b] = choices(); I.Xa(:,2) = []; I.Xmea(:,2) = []; E.MeaSpecMatrix = 0; E.MeaMatrix = 1; b = b([1 3 4 6:12]);
end

function [I,E,b] = choices()
% Two latent classes with three attributes; membership depends on a latent variable driven
% by x and measured by a continuous indicator (OLS) and one with four ordered levels.
% b: [attributes by class; class membership (constant, LV); structural; OLS (constant, LV,
% log sigma); ordered probit (LV, first threshold, log increments)], used as starting values.
rng(11,'twister'); N = 100; T = 5; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; x = randn(N,1); LV = .6*x+randn(N,1); LV = (LV-mean(LV))/std(LV); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-.3-LV(n))));
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c),A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
mea = [.5+.9*LV+.6*randn(N,1),1+sum(.7*LV+randn(N,1) > [-.8 .1 .9],2)];
I = struct('Y',Y(:),'Xa',reshape(X,[],K),'Xstr',repelem(x,A*T,1),'Xmea',repelem(mea,A*T,1));
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'NLatent',1,'WTP_space',0,'MeaSpecMatrix',[0 2],'MeaMatrix',[1 1],'NRep',30);
b = [B(:);.3;1;.6;.5;.9;log(.6);.7;-.8;log(.9);log(.8)];
end

function [I,R,E,O] = prepare(I,E)
if ~isfield(E,'Display'), E.Display = 0; end
if ~isfield(E,'OutputDir'), E.OutputDir = tempdir; end
E.SaveTxtOutput = 0; E.ProjectName = 'test_hlc_options'; E.GPU = 'cpu'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% HLC from the starting values b ([] = the model's own); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; if ~isempty(b), R.HLC.b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('HLC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function nll = directHLC(I,E,b)
% Minus simulated log-likelihood of every respondent for the model of choices() (or with one
% ZINB indicator, MeaSpecMatrix = 6): draws made here from the settings of the model, latent
% variable standardised over respondents and draws, a missing indicator (NaN) or unavailable
% alternative (NaN in Y) left out.
N = E.NP; T = E.NCT; A = E.NAlt; R = E.NRep; K = size(I.Xa,2); m = 2*K+3; % b(m+1:end): measurement parameters
F = dceSimulationDefaults(E); rng(F.Seed1); z = -sqrt(2)*erfcinv(2*dceQuasiDraws(F,1))';
x = I.Xstr(1:A*T:end); x = (x-mean(x))/std(x); mea = I.Xmea(1:A*T:end,:);
B = reshape(b(1:2*K),K,2); LV = repelem(x'*b(m),1,R)+z; LV = (LV-mean(LV))/std(LV); nll = zeros(N,1);
zinb = isequal(E.MeaSpecMatrix,6);
if ~zinb, threshold = [-Inf;cumsum([b(m+5);exp(b(m+6:m+7))]);Inf]; levels = unique(mea(isfinite(mea(:,2)),2)); end
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); P = ones(1,2); lv = LV((n-1)*R+(1:R));
    for c = 1:2
        for t = 1:T
            r = rows((t-1)*A+(1:A)); y = I.Y(r); ok = ~isnan(y);
            if ~any(ok), continue, end
            p = exp(I.Xa(r(ok),:)*B(:,c)); p = p/sum(p); y = y(ok); P(c) = P(c)*p(y == 1);
        end
    end
    q = 1./(1+exp(-b(m-2)-b(m-1)*lv)); f = q*P(1)+(1-q)*P(2);
    if zinb
        y = mea(n,1); zero = 1./(1+exp(-b(m+1)-b(m+2)*lv)); theta = exp(b(m+5)); u = theta./(theta+exp(b(m+3)+b(m+4)*lv));
        f = f.*((1-zero).*exp(gammaln(theta+y)-gammaln(theta)-gammaln(y+1)).*u.^theta.*(1-u).^y+zero*(y == 0));
    else
        if isfinite(mea(n,1)), f = f.*normpdf(mea(n,1),b(m+1)+b(m+2)*lv,exp(b(m+3))); end
        if isfinite(mea(n,2)), j = find(levels == mea(n,2)); f = f.*(normcdf(threshold(j+1)-b(m+4)*lv)-normcdf(threshold(j)-b(m+4)*lv)); end
    end
    nll(n) = -log(mean(f));
end
end

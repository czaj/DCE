function test_gmxl_options(parts)
% GMXL: options that gave another model than the one printed, a wrong gradient or an error.
% The simulated log-likelihood is compared with direct(), which computes it one
% respondent, draw and choice task at a time from draws made outside the model.
% 'scale'  The scale term is log-normal with every type of draws. With quasi-random
%          draws (Draws = 3-7, the default included) its draws were left uniform on
%          (0,1), so that the scale was log-uniform and tau about 3.5 times too large.
% 'halton' With Halton draws (Draws 3 and 4) the scale has its mean of 1 over all respondents and draws: over the
%          respondents alone, for each draw number, tau was 70 instead of 0.8 when NRep was divisible by the
%          prime number of the scale term. Gradient, and tau against Sobol draws.
% 'constant' A constant coefficient (Dist = -1) has no random part: it kept one with
%          Draws = 1 and 2 and, with FullCov = 1, through its loadings on the other
%          coefficients, which stayed at their starting values and entered the
%          reported standard deviations.
% 'onetask' One choice task per respondent stopped the analytical gradient
%          ("Arrays have incompatible sizes").
% 'xs'     Covariates of scale that differ between the choice tasks of a respondent
%          (e.g. the number of the task): the gradient of their parameters used the
%          values of the first row only.
% 'start'  The model's own starting values: from MNL with covariates of the means
%          (Xm) and from GMXL_d with a fixed gamma they had too many elements and
%          the estimation stopped in the optimizer; a log-normal coefficient with a
%          negative MNL estimate gave complex starting values. Starting values of
%          the wrong length are an error with an identifier.
% 'lognormal' Starting values from MNL of a lognormal coefficient that is large there (a cost in thousands): the
%          standard deviation of its logarithm starts at 1 and the effects of Xm are divided by it, as in
%          MXL (mxl_lognormal_start). Before, GMXL stopped with an error, or far below the maximum.
% 'gamma'  The scale multiplies a log-normal coefficient, sigma*exp(b+eta), with every gamma. With
%          Gamma0 above 0 it multiplied the logarithm, exp(sigma*(b+(1-gamma)*eta)+gamma*eta), so that
%          the log-likelihood depended on the units of the attribute and gamma near 0 was not type II.
% 'weibull' Weibull coefficients (Dist = 5): a constant coefficient next to them was
%          zero, Draws = 1 and 2 gave complex numbers, and together with log-normal
%          or spike coefficients they were treated as normal without a message.
% 'lengths' With gamma fixed (Gamma0 = 0 or 1) BActive may have one entry per element
%          of Results.bhat, like the starting values in Results_old.GMXL_d.b0.
% 'count'  A parameter without curvature has no standard error but was estimated: it is
%          counted in k, AIC and BIC, as in MXL (it was left out).
% 'uneven' The number of available alternatives differs between the choice tasks of a
%          respondent: the alternatives of different tasks were mixed without a message
%          when their average number is an integer, otherwise the model stopped ("Size
%          arguments must be real integers").
% 'respondent' Xm and Xt have one value for each respondent, that of the first row which is
%          not missing (it was the first row, also when missing); the output says so when
%          they differ between the choice tasks.
% 'inputs' Without the constants-only MNL in Results_old the model stopped after the
%          estimation; Gamma0 outside [0,1] is an error with an identifier.
% 'hessian' HessEstFix = 0 with a numerical gradient, with L-BFGS or with ConstVarActive = 1:
%          the optimizer returns no usable Hessian (no standard errors, inaccurate ones or an
%          error after the estimation); it is replaced by the numerical one, or by
%          differences of the analytical gradient.
% 'held'   Parameters with BActive = 0 moved when fminunc builds the Hessian from
%          differences of the gradient (trust-region algorithm, OptimOpt.Hessian 'off').
% 'second' LC with two classes has as many parameters as GMXL_d: a second run of GMXL_d after it must not start
%          from its estimates. Starting values in Results.GMXL_d.b0 come first, without a line about B_backup.
% Part 'scale' also checks that the respondents do not share the draws of the scale
% term (Draws = 5 with the layout 'respondent' removed the scale heterogeneity).
if nargin < 1, parts = {'scale','halton','constant','onetask','xs','start','lognormal','gamma','weibull','lengths','count','uneven','respondent','inputs','hessian','held','second'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Scale term
function part_scale()
[I,R,E,O,b] = choices(struct);
E.Drawskeep = 1;
for d = 1:7
    E.Draws = d; [r,text] = estimate(b,I,R,E,O,0);
    s = r.err(:,end); % robust to the single point at zero of the unscrambled rules
    assert(abs(mean(s < 0)-.5) < .1 && abs(iqr(s)-1.349) < .25,'GMXL, Draws %d: the draws of the scale term are not standard normal (share below zero %.2f, interquartile range %.2f).',d,mean(s < 0),iqr(s));
    LL = -sum(direct(I,E,b,standardNormals(r.EstimOpt,4)));
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'GMXL, Draws %d: LL %.10f, direct %.10f.',d,r.LL,LL);
    % the scale of a respondent is relative to the mean over the respondents, draw by draw:
    % with the same draws for everybody (Draws = 5 in the layout 'respondent') it would be 1
    same = max(abs(std(reshape(s,E.NRep,E.NP),0,2))) == 0;
    assert(~same && abs(r.g(7)) > 1e-8 && (d ~= 5 || (strcmp(r.EstimOpt.SobolLayout,'global') && contains(text,'SobolLayout'))), ...
        'GMXL, Draws %d: all respondents have the same draws of the scale term, so there is no scale heterogeneity (gradient of tau %.2g).',d,r.g(7));
    fprintf('GMXL_SCALE_DRAWS_PASS Draws %d: LL %.6f, interquartile range of the scale draws %.3f, gradient of tau %.3f\n',d,LL,iqr(s),r.g(7));
end
end

%% Constant coefficients
function part_constant()
[I,R,E,O,b] = choices(struct);
for v = {{0,[-1 0 0],6},{0,[-1 0 0],1},{0,[0 -1 0],2},{1,[-1 0 0],6},{1,[0 -1 0],6},{1,[0 0 -1],1},{1,[-1 0 -1],2}}
    [E.FullCov,E.Dist,E.Draws] = v{1}{:}; x = b; fixed = E.Dist == -1; L = diag(b(4:6));
    if E.FullCov == 1, L = L+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7)]; end
    r = estimate(x,I,R,E,O,0);
    LL = -sum(direct(I,E,x,standardNormals(E,4)));
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'GMXL, FullCov %d, Dist %s, Draws %d: LL %.10f, direct %.10f.',E.FullCov,mat2str(E.Dist),E.Draws,r.LL,LL);
    L(fixed,:) = 0; L(:,fixed) = 0; sd = sqrt(sum(L.^2,2));
    assert(max(abs(r.DetailsV(:,1)-sd)) < 1e-12,'GMXL, FullCov %d, Dist %s: reported standard deviations %s, expected %s.',E.FullCov,mat2str(E.Dist),mat2str(r.DetailsV(:,1)',4),mat2str(sd',4));
    r = estimate(x,I,R,E,O,3); n = numel(x); spread = r.bhat(4:n-1);
    if E.FullCov == 1, M = zeros(3); M(tril(true(3))) = spread; spread = [M(fixed,:),M(:,fixed)']; else, spread = spread(fixed); end
    assert(all(spread(:) == 0) && r.LL > LL,'GMXL, FullCov %d, Dist %s: the dispersion parameters of a constant coefficient must stay at zero.',E.FullCov,mat2str(E.Dist));
    fprintf('GMXL_CONSTANT_PASS FullCov %d, Dist %s, Draws %d: LL %.6f\n',E.FullCov,mat2str(E.Dist),E.Draws,LL);
end
end

%% One choice task per respondent
function part_onetask()
[I,R,E,O,b] = choices(struct('T',1));
for full = 0:1
    E.FullCov = full; x = b;
    if full, L = diag(b(4:6))+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7)]; end
    r = estimate(x,I,R,E,O,0); err = standardNormals(E,4);
    LL = -sum(direct(I,E,x,err)); g = differences(I,E,x,err);
    gap = max(abs(r.g(:)-g))/max(abs(g));
    assert(abs(r.LL-LL) < 1e-9*abs(LL) && gap < 1e-6,'GMXL, one choice task, FullCov %d: LL %.10f, direct %.10f, gradient differs by %.2g.',full,r.LL,LL,gap);
    fprintf('GMXL_ONE_TASK_PASS FullCov %d: LL %.6f, gradient difference %.1e\n',full,LL,gap);
end
end

%% Covariates of scale
function part_xs()
% by respondent (the case that worked), by choice task, with missing data, with other covariates
for v = {{'by respondent',struct('NS',2),0,0},{'by task',struct('NS',2,'byTask',1),0,0},{'by task, missing data',struct('NS',1,'byTask',1,'missing',1),1,0}, ...
        {'by task, Xm, Xt, gamma',struct('NS',1,'byTask',1,'NM',1,'NT',1,'missing',1),0,.5}}
    [name,opt,full,gamma] = v{1}{:};
    [I,R,E,O,b] = choices(opt); E.FullCov = full; E.Gamma0 = gamma; E.Draws = 1; x = b;
    if full, L = diag(b(4:6))+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7:end)]; end
    if gamma > 0, x = [x;.3]; end %#ok<AGROW>
    r = estimate(x,I,R,E,O,0); err = standardNormals(E,4);
    LL = -sum(direct(I,E,x,err)); g = differences(I,E,x,err);
    gap = max(abs(r.g(:)-g))/max(abs(g));
    assert(abs(r.LL-LL) < 1e-9*abs(LL) && gap < 1e-6,'GMXL, Xs %s: LL %.10f, direct %.10f, gradient differs by %.2g.',name,r.LL,LL,gap);
    fprintf('GMXL_XS_PASS %s: LL %.6f, gradient difference %.1e\n',name,LL,gap);
end
end

%% Starting values
function part_start()
K = 3;
[I,R,E,O] = choices(struct('NM',1,'NS',1)); mnl = R.MNL.bhat(:); % MNL was estimated with the same Xm and Xs
for full = 0:1
    E.FullCov = full; r = estimate([],I,R,E,O,2); n = K+K+full*K*(K-1)/2;
    assert(numel(r.b0_old) == n+K+1+1 && isequal(r.b0_old(1:K),mnl(1:K)) && isequal(r.b0_old(n+(1:K+1)),mnl(K+1:end)) && isfinite(r.LL), ...
        'GMXL, FullCov %d, starting values from MNL with Xm: %s.',full,mat2str(r.b0_old(:)',4));
    fprintf('GMXL_START_PASS from MNL with Xm and Xs, FullCov %d: %d starting values, LL %.4f after two iterations\n',full,numel(r.b0_old),r.LL);
end
R.MXL_d.bhat = mnl([1:K,1:K]); E.FullCov = 0; % results of a model without the covariates
try, estimate([],I,R,E,O,2); id = ''; catch problem, id = problem.identifier; end
assert(strcmp(id,'GMXL:StartingValues'),'GMXL: starting values of the wrong length must be the error GMXL:StartingValues.');
[I,R,E,O] = choices(struct);
E.FullCov = 0; R.GMXL_d = estimate([],I,R,E,O,3); d = R.GMXL_d.bhat;
E.FullCov = 1; r = estimate([],I,R,E,O,2); % type II from type II: the fixed gamma at the end of GMXL_d.bhat is no parameter
assert(numel(r.b0_old) == 10 && r.b0_old(end) == d(end-1) && isequal(r.b0_old([4 7 9]),d(4:6)) && r.LL >= R.GMXL_d.LL-1e-6,'GMXL from GMXL_d: starting values %s.',mat2str(r.b0_old(:)',4));
E.Gamma0 = .3; r = estimate([],I,R,E,O,2); % gamma estimated here, fixed there: it starts from Gamma0
assert(numel(r.b0_old) == 11 && abs(r.b0_old(end)-log(.3/.7)) < 1e-12 && r.b0_old(end-1) == d(end-1),'GMXL with a free gamma from GMXL_d: starting values %s.',mat2str(r.b0_old(:)',4));
fprintf('GMXL_START_PASS from GMXL_d: 10 starting values with gamma fixed, 11 with gamma free\n');
[I,R,E,O] = choices(struct('flip',1)); E.Dist = [0 0 1]; % the cost enters with a plus: its MNL coefficient is negative
for full = 0:1
    E.FullCov = full; [r,text] = estimate([],I,R,E,O,2);
    assert(R.MNL.bhat(3) < 0 && isreal(r.b0_old) && isreal(r.bhat) && contains(text,'log-normally distributed parameters negative'),'GMXL, FullCov %d: log-normal coefficient with a negative MNL estimate.',full);
end
fprintf('GMXL_START_PASS log-normal coefficient with a negative MNL estimate (%.3f): real starting values and a warning\n',R.MNL.bhat(3));
end

%% Starting values of a large lognormal coefficient
function part_lognormal()
[D,Q,E,O] = choices(struct('NM',1)); E.Dist = [0 0 1]; LL = zeros(1,2);
for j = 1:2
    I = D; I.Xa(:,3) = D.Xa(:,3)/1000^(j-1); R = rmfield(Q,'MNL'); [~,R.MNL] = evalc('MNL(I,R,E,O)'); b = R.MNL.bhat; x = I.Xm; % j = 2: the coefficient of the cost is 1000 times as large
    v = b(3)+b(6)*mean(x); big = v > 1 && abs(b(6))*std(x) > 1; want = [log(b(3));b(6)]; if big, want = [log(v)-b(6)/v*mean(x);b(6)/v]; end
    for full = 0:1
        E.FullCov = full; r = estimate([],I,R,E,O,0); a = r.b0_old; e = 3+3+3*full+3;
        assert(big == (j == 2) && max(abs(a([3 e])-want)) < 1e-10 && (full || a(6) == 1),'GMXL, lognormal cost with an MNL coefficient of %.3g, FullCov %d: starting values %s.',v,full,mat2str(a',3));
    end
    E.FullCov = 0; r = estimate([],I,R,E,O); LL(j) = r.LL;
end
assert(abs(diff(LL)) < .5,'GMXL with a lognormal cost: LL %.4f, with the cost in thousands %.4f.',LL);
fprintf('GMXL_LOGNORMAL_START_PASS LL %.4f, with the cost in thousands %.4f\n',LL);
end

%% Log-normal coefficients and gamma
function part_gamma()
for v = {{struct,0,1},{struct,1,1},{struct,1,.3},{struct('NM',1,'NS',1,'NT',1,'missing',1),0,.3},{struct('NM',1,'NT',1,'NS',1,'byTask',1),1,.3},{struct('A',4,'uneven',1),1,1}}
    [opt,full,gamma] = v{1}{:}; [I,R,E,O,b] = choices(opt); E.FullCov = full; E.Dist = [0 0 1]; E.Gamma0 = gamma; E.Draws = 1; b(3) = log(b(3)); x = b;
    if full, L = diag(b(4:6))+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7:end)]; end
    if gamma < 1, x = [x;-.5]; end %#ok<AGROW>
    err = standardNormals(E,4); LL = -sum(direct(I,E,x,err)); g = differences(I,E,x,err); r = estimate(x,I,R,E,O,0); gap = max(abs(r.g(:)-g))/max(abs(g));
    assert(r.EstimOpt.NumGrad == 0 && abs(r.LL-LL) < 1e-9*abs(LL) && gap < 1e-6,'GMXL, log-normal cost, FullCov %d, Gamma0 %.1f: LL %.10f, direct %.10f, gradient differs by %.2g (NumGrad %d).',full,gamma,r.LL,LL,gap,r.EstimOpt.NumGrad);
    fprintf('GMXL_GAMMA_PASS log-normal cost, FullCov %d, Gamma0 %.1f: LL %.6f, gradient difference %.1e\n',full,gamma,LL,gap);
end
[I,R,E,O,b] = choices(struct); E.Dist = [0 0 1]; b(3) = log(b(3)); J = I; J.Xa(:,3) = J.Xa(:,3)/100; c = b; c(3) = b(3)+log(100); LL = zeros(2,3);
for k = 1:3 % type II, type I, gamma of almost 0
    E.Gamma0 = [0 1 .5]*((1:3)' == k); last = -40*ones(k == 3,1);
    r = estimate([b;last],I,R,E,O,0); LL(1,k) = r.LL; r = estimate([c;last],J,R,E,O,0); LL(2,k) = r.LL; % the cost in hundreds
end
assert(max(abs(diff(LL))) < 1e-8 && abs(LL(1,3)-LL(1,1)) < 1e-8 && abs(LL(1,2)-LL(1,1)) > 1e-3,'GMXL, log-normal cost: LL of type II, type I and gamma = 0 %s, with the cost in other units %s.',mat2str(LL(1,:),10),mat2str(LL(2,:),10));
E.Dist = [-1 -1 1]; E.Gamma0 = 0; a = estimate(b,I,R,E,O,0); E.Gamma0 = 1; r = estimate(b,I,R,E,O,0); % no coefficient that gamma applies to
E.Gamma0 = .5; try, estimate([b;0],I,R,E,O,0); id = ''; catch problem, id = problem.identifier; end
assert(abs(a.LL-r.LL) < 1e-8 && strcmp(id,'GMXL:Gamma0'),'GMXL with constants and a log-normal cost: type II %.10f, type I %.10f; a free gamma must be the error GMXL:Gamma0 (%s).',a.LL,r.LL,id);
fprintf('GMXL_GAMMA_PASS gamma = 0 is type II, LL %.6f, also with the cost in other units; without normal coefficients type I is type II\n',LL(1,1));
E.Gamma0 = 0; E.Dist = [1 1 1]; b(1:2) = log(b(1:2)); L = diag(b(4:6)); told = false(1,5); % only log-normal coefficients: tau is identified with FullCov = 0, or with a normal one, but not from a single coefficient
for k = 1:5
    E.FullCov = double(k > 1 && k < 5); x = b; if E.FullCov, x = [b(1:3);L(tril(true(3)));b(7)]; end, if k == 3, E.Dist = [0 1 1]; end
    if k > 3, E.Dist = 1; E.NVarA = 1; E.NamesA = E.NamesA(1); I.Xa = I.Xa(:,1); x = b([1 4 7]); end
    [~,text] = estimate(x,I,R,E,O,0); told(k) = contains(text,'tau is not identified');
end
assert(isequal(told,[false true false true true]),'GMXL: the warning that tau is not identified, with FullCov 0, 1, with a normal coefficient, and one log-normal coefficient with FullCov 1, 0: %s.',mat2str(told));
fprintf('GMXL_GAMMA_PASS log-normal coefficients only: a warning that tau is not identified with FullCov = 1 or with a single coefficient\n');
end

%% Weibull coefficients
function part_weibull()
[I,R,E,O,b] = choices(struct); b(5) = 1.7; % the second coefficient: scale 1 and shape 1.7
for v = {{[0 5 0],6},{[0 5 0],1},{[0 5 0],2},{[-1 5 0],6},{[5 -1 0],1}}
    [E.Dist,E.Draws] = v{1}{:}; x = b; if E.Dist(1) == 5, x([4 5]) = x([5 4]); end
    r = estimate(x,I,R,E,O,0); err = standardNormals(r.EstimOpt,4);
    err(:,E.Dist == 5) = -log(normcdf(-err(:,E.Dist == 5))); % exponential draws
    LL = -sum(direct(I,E,x,err));
    assert(isreal(r.LL) && abs(r.LL-LL) < 1e-9*abs(LL),'GMXL, Dist %s, Draws %d: LL %.10f, direct %.10f.',mat2str(E.Dist),E.Draws,r.LL,LL);
    fprintf('GMXL_WEIBULL_PASS Dist %s, Draws %d: LL %.6f\n',mat2str(E.Dist),E.Draws,LL);
end
for v = {[1 5 0],[5 2 0]}
    E.Dist = v{1}; E.Draws = 6;
    try, estimate(b,I,R,E,O,0); id = ''; catch problem, id = problem.identifier; end
    assert(strcmp(id,'GMXL:Dist'),'GMXL, Dist %s: Weibull with log-normal or spike coefficients must be the error GMXL:Dist.',mat2str(E.Dist));
end
fprintf('GMXL_WEIBULL_PASS combinations with Dist 1 and 2 are refused\n');
end

%% Lengths with a fixed gamma
function part_lengths()
[I,R,E,O,b] = choices(struct);
for gamma = [0 1]
    E.Gamma0 = gamma; E.BActive = [1 0 1 1 1 1 1]; a = estimate(b,I,R,E,O,3);
    assert(numel(a.bhat) == 8 && a.bhat(8) == gamma && a.bhat(2) == b(2),'GMXL with Gamma0 = %d: bhat.',gamma);
    E.BActive = [1 0 1 1 1 1 1 1]; c = estimate(b,I,R,E,O,3); % one entry per element of bhat
    assert(isequaln(a.bhat,c.bhat) && isequaln(a.std,c.std) && a.LL == c.LL,'GMXL with Gamma0 = %d: BActive with an entry for the fixed gamma must give the same result.',gamma);
    R.GMXL_d.b0 = a.bhat; E = rmfield(E,'BActive'); [c,text] = estimate([],I,R,E,O,0); % starting values of the same length
    assert(isequal(c.b0_old,a.bhat(1:7)) && contains(text,'Using provided GMXL_d starting values'),'GMXL with Gamma0 = %d: starting values as long as bhat.',gamma);
    R = rmfield(R,'GMXL_d');
    fprintf('GMXL_LENGTHS_PASS Gamma0 %d: BActive and b0 with one entry per element of bhat\n',gamma);
end
end

%% Number of parameters
function part_count()
[I,R,E,O,b] = choices(struct('NS',1)); I.Xs(:) = 0; % a covariate of scale that is zero for everybody: its parameter cannot matter
r = estimate(b,I,R,E,O,3); n = numel(b);
assert(isnan(r.std(7)) && all(r.std([1:6 8]) > 0),'GMXL: only the parameter without curvature has no standard error.');
assert(r.stats(9) == n && abs(r.stats(5)-(2*n-2*r.LL)/E.NObs) < 1e-12,'GMXL: k is %d with %d estimated parameters.',r.stats(9),n);
fprintf('GMXL_COUNT_PASS %d parameters, one of them without curvature: k = %d\n',n,r.stats(9));
end

%% Choice tasks with different numbers of alternatives
function part_uneven()
for v = {{struct('A',3,'uneven',1),0,0},{struct('A',4,'uneven',1),0,0},{struct('A',4,'uneven',1),1,0},{struct('A',4,'uneven',1,'missing',1,'NS',1,'byTask',1,'NM',1),0,.5}}
    [opt,full,gamma] = v{1}{:}; [I,R,E,O,b] = choices(opt); E.FullCov = full; E.Gamma0 = gamma; E.Draws = 1; x = b;
    if full, L = diag(b(4:6))+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7:end)]; end
    if gamma > 0, x = [x;.3]; end %#ok<AGROW>
    n = E.NAltMissInd; n(n == 0) = NaN; uneven = max(n,[],1) > min(n,[],1); average = E.NAltMiss(uneven);
    err = standardNormals(E,4); LL = -sum(direct(I,E,x,err)); g = differences(I,E,x,err);
    for numerical = 0:1
        E.NumGrad = numerical; O.FinDiffType = 'central'; r = estimate(x,I,R,E,O,0); gap = max(abs(r.g(:)-g))/max(abs(g));
        assert(any(uneven) && any(average == round(average)) == (opt.A == 4) && abs(r.LL-LL) < 1e-9*abs(LL) && abs(sum(r.LLdetailed)+LL) < 1e-9*abs(LL) && gap < 1e-5, ...
            'GMXL, %d alternatives, some not available in some choice tasks, NumGrad %d: LL %.10f, direct %.10f, gradient differs by %.2g.',opt.A,numerical,r.LL,LL,gap);
    end
    fprintf('GMXL_UNEVEN_PASS %d alternatives, FullCov %d, Gamma0 %.1f: LL %.6f, gradient difference %.1e\n',opt.A,full,gamma,LL,gap);
end
end

%% Covariates with one value for each respondent
function part_respondent()
[I,R,E,O,b] = choices(struct('NM',1,'NT',1,'missing',1)); first = kron(ones(E.NP,1),double((1:E.NAlt*E.NCT)' <= E.NAlt)) == 1;
[a,text] = estimate(b,I,R,E,O,0);
assert(~contains(text,'differs between the choice tasks'),'GMXL: a message about Xm or Xt that do not differ within the respondents.');
J = I; J.Xm(~first) = J.Xm(~first)+1; J.Xt(~first) = 2*J.Xt(~first); % the values of the first choice task are used
[c,text] = estimate(b,J,R,E,O,0);
assert(c.LL == a.LL && contains(text,'INPUT.Xm') && contains(text,'INPUT.Xt'),'GMXL: Xm and Xt that differ between the choice tasks must be reported (LL %.6f, %.6f).',c.LL,a.LL);
Y = reshape(I.Y,[],E.NP); Y(1:E.NAlt,1:5:end) = NaN; I.Y = Y(:); I.MissingInd = double(isnan(I.Y)); I.Xa(isnan(I.Y),:) = NaN; F = E;
n = reshape(sum(reshape(~isnan(I.Y),E.NAlt,[]),1),E.NCT,E.NP); F.NAltMissInd = n; F.NCTMiss = sum(n > 0,1)'; F.NAltMiss = sum(n,1)'./F.NCTMiss; % some first choice tasks are missing
a = estimate(b,I,R,F,O,0); gone = isnan(I.Y); I.Xm(gone) = NaN; I.Xt(gone) = NaN; c = estimate(b,I,R,F,O,0);
assert(isfinite(c.LL) && c.LL == a.LL,'GMXL: Xm and Xt not given in missing rows (LL %.6f, %.6f).',c.LL,a.LL);
fprintf('GMXL_RESPONDENT_PASS Xm and Xt from the first row that is not missing: LL %.6f; reported when they differ within a respondent\n',a.LL);
end

%% Inputs
function part_inputs()
[I,R,E,O,b] = choices(struct); a = estimate(b,I,R,E,O,2); r = estimate(b,I,rmfield(R,'MNL0'),E,O,2);
assert(isequaln(r.bhat,a.bhat) && isequaln(r.std,a.std) && all(isnan(r.stats(2:3))) && isequal(r.stats([1 4:9]),a.stats([1 4:9])),'GMXL without MNL0 in Results_old: only its log-likelihood and the pseudo-R2 of McFadden are missing.');
for gamma = {1.5,-.2,[]}
    E.Gamma0 = gamma{1}; try, estimate(b,I,R,E,O,0); id = ''; catch problem, id = problem.identifier; end
    assert(strcmp(id,'GMXL:Gamma0'),'GMXL with Gamma0 = %s must be the error GMXL:Gamma0.',mat2str(gamma{1}));
end
fprintf('GMXL_INPUTS_PASS no MNL0: LL %.4f, stats without LL0; Gamma0 outside [0,1] is refused\n',r.LL);
end

%% Hessian retained from the optimization
function part_hessian()
[I,R,E,O,b] = choices(struct); E.BActive = [1 1 1 0 0 0 0];
E.Dist = [2 0 -1]; check('a numerical gradient',b.*[1;1;1;1;1;0;1],I,R,E,O,3); E.Dist = [0 0 0]; % the model takes a numerical gradient, and held parameters need GradObj 'on'
P = O; P.HessianApproximation = 'lbfgs'; check('L-BFGS',b,I,R,E,P,5);
[I,R,E,O,b] = choices(struct('constrained',1)); E.BActive = [1 1 1 0 0 0 0]; check('ConstVarActive = 1',b,I,R,E,O,5);
end

function check(name,b,I,R,E,O,other)
E.HessEstFix = 0; [r,text] = estimate(b,I,R,E,O); E.HessEstFix = other; a = estimate(b,I,R,E,O);
assert(r.EstimOpt.HessEstFix == other && contains(text,sprintf('HessEstFix from 0 to %d',other)) && isequal(r.bhat,a.bhat) && all(r.std(1:3) > 0) && isequaln(r.std,a.std), ...
    'GMXL with %s and HessEstFix = 0: standard errors %s, with HessEstFix = %d %s.',name,mat2str(r.std(1:3)',3),other,mat2str(a.std(1:3)',3));
fprintf('GMXL_HESSIAN_PASS %s: HessEstFix = 0 becomes %d\n',name,other);
end

%% Held parameters
function part_held()
[I,R,E,O,b] = choices(struct('NS',1)); E.BActive = [1 1 1 1 0 1 0 0]; k = E.BActive == 0; a = estimate(b,I,R,E,O,40);
P = O; P.Algorithm = 'trust-region'; P.Hessian = 'off'; r = estimate(b,I,R,E,P,40);
assert(isequal(r.bhat(k),b(k)) && isequal(a.bhat(k),b(k)) && abs(r.LL-a.LL) < 1e-3 && all(isnan(r.std(k))),'GMXL with trust-region and the built-in Hessian: the parameters held at %s are %s (LL %.5f, quasi-newton %.5f).',mat2str(b(k)',4),mat2str(r.bhat(k)',4),r.LL,a.LL);
fprintf('GMXL_HELD_PASS trust-region with the built-in Hessian: held at %s, LL %.5f as with quasi-newton\n',mat2str(b(k)',4),r.LL);
end

%% Second runs
function part_second()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
[I,R,E,O,b] = choices(struct); E.NClass = 2; O.OutputFcn = @outputf; O.MaxIter = 2; B_backup = [];
R.GMXL_d.b0 = [b;0]; [~,R.GMXL_d] = evalc('GMXL(I,R,E,O)'); R.LC.b0 = .1*(1:7)'; [~,R.LC] = evalc('LC(I,R,E,O)'); left = B_backup; %#ok<STRNU>
[text,r] = evalc('GMXL(I,R,E,O)'); same = isequal(r.b0_old(1:7),R.LC.bhat(:));
assert(numel(left) == 7 && ~same && ~contains(text,'continues'),'GMXL_d after LC with as many parameters: started from the estimates of LC %d.',same);
R.GMXL_d = r; R.GMXL_d.b0 = [b;0]; [text,r] = evalc('GMXL(I,R,E,O)');
assert(isequal(r.b0_old(1:7),b) && contains(text,'Using provided GMXL_d starting values') && ~contains(text,'Backup'),'GMXL_d with starting values in Results.GMXL_d.b0: "%s".',strjoin(regexp(text,'[^\n]*Backup[^\n]*','match'),' | '));
fprintf('GMXL_SECOND_PASS a second run after LC has starting values of its own; b0 comes first\n');
end

%% The scale with Halton draws
function part_halton()
tau = zeros(2); se = tau; LL = tau;
for K = 2:3 % NRep = 1000 is divisible by 5, the prime of the scale term of two attributes, not by 7, that of three
    [I,R,E,O,b] = choices(struct('N',200)); k = 4-K:3; I.Xa = I.Xa(:,k); E.NVarA = K; E.NamesA = E.NamesA(k); E.Dist = zeros(1,K); E.HessEstFix = 5;
    for d = 1:2, E.Draws = 3*d; E.NRep = 976+24*d; r = estimate(b([k,3+k,7]),I,R,E,O); tau(K-1,d) = r.DetailsTau(1); se(K-1,d) = r.DetailsTau(1,3); LL(K-1,d) = r.LL; end % Halton, scrambled Sobol
end
assert(all(abs(diff(tau,1,2)) < .3*se(:,2)) && all(abs(diff(LL,1,2)) < 1),'GMXL, 2 and 3 attributes: tau %s with 1000 Halton draws, %s (s.e. %s) with 1024 Sobol draws; LL %s and %s.',mat2str(tau(:,1)',4),mat2str(tau(:,2)',4),mat2str(se(:,2)',2),mat2str(LL(:,1)',7),mat2str(LL(:,2)',7));
fprintf('GMXL_HALTON_PASS tau %.3f and %.3f with 1000 Halton draws, %.3f (%.3f) and %.3f (%.3f) with 1024 Sobol draws\n',tau(:,1),[tau(:,2),se(:,2)]');
for v = {{struct,3,0,0},{struct('NM',1,'NT',1),3,1,0},{struct('NS',1,'NT',2,'missing',1),4,0,.3}}
    [opt,d,full,gamma] = v{1}{:}; [I,R,E,O,b] = choices(opt); E.Draws = d; E.NRep = 35; E.FullCov = full; E.Gamma0 = gamma; x = b;
    if full, L = diag(b(4:6))+[0 0 0;.3 0 0;-.2 .25 0]; x = [b(1:3);L(tril(true(3)));b(7:end)]; end
    if gamma > 0, x = [x;-.5]; end %#ok<AGROW>
    err = standardNormals(E,4); LL = -sum(direct(I,E,x,err)); g = differences(I,E,x,err); r = estimate(x,I,R,E,O,0); gap = max(abs(r.g(:)-g))/max(abs(g));
    assert(r.EstimOpt.NumGrad == 0 && abs(r.LL-LL) < 1e-9*abs(LL) && gap < 1e-6,'GMXL, Draws %d, FullCov %d, Gamma0 %.1f: LL %.10f, direct %.10f, gradient differs by %.2g.',d,full,gamma,r.LL,LL,gap);
    fprintf('GMXL_HALTON_PASS Draws %d, FullCov %d, Gamma0 %.1f, %d covariates of tau: LL %.6f, gradient difference %.1e\n',d,full,gamma,size(b,1)-7-3*isfield(opt,'NM')-isfield(opt,'NS'),LL,gap);
end
end

%% Common
function g = differences(I,E,b,err)
% Gradient of minus the log-likelihood by central differences of direct().
g = zeros(numel(b),1);
for k = 1:numel(b)
    h = zeros(size(b)); h(k) = 1e-5*max(1,abs(b(k)));
    g(k) = (sum(I.W.*direct(I,E,b+h,err))-sum(I.W.*direct(I,E,b-h,err)))/(2*h(k));
end
end

function f = direct(I,E,b,err)
% Minus log simulated probability of each respondent's choices (N x 1).
%   sigma = exp(tau*exp(Xt*bt)*e0)/(its mean over respondents, draw by draw; over all draws with Halton draws), e0 the last column of err
%   normal coefficients: beta = sigma*(mu+(1-gamma)*eta)+gamma*eta; spike (Dist 2): max(.,0) of the same
%   log-normal coefficients (Dist 1): beta = sigma*exp(mu+eta), with every gamma
%   mu = a+M*Xm, eta = L*e (zero for a constant coefficient)
%   utility = (Xa.*exp(Xs*bs))*beta
N = E.NP; T = E.NCT; A = E.NAlt; R = E.NRep; K = size(I.Xa,2); Dist = E.Dist(:)'; b = b(:);
names = {'Xm','Xs','Xt'}; n = [0 0 0];
for k = 1:3, if isfield(I,names{k}), n(k) = size(I.(names{k}),2); end, end
a = b(1:K); p = K;
if E.FullCov == 0, L = diag(b(p+(1:K))); p = p+K; else, L = zeros(K); L(tril(true(K))) = b(p+(1:K*(K+1)/2)); p = p+K*(K+1)/2; end
M = reshape(b(p+(1:K*n(1))),K,n(1)); p = p+K*n(1); bs = b(p+(1:n(2))); p = p+n(2); bt = b(p+(1:n(3))); p = p+n(3);
tau = exp(b(p+1)); gamma = E.Gamma0; if gamma ~= 0 && gamma ~= 1, gamma = 1/(1+exp(-b(p+2))); end
first = (0:N-1)'*A*T+1; ct = ones(N,1); if n(3) > 0, ct = exp(I.Xt(first,:)*bt); end
s = exp(tau*reshape(err(:,K+1),R,N).*ct'); if any(E.Draws == [3 4]), s = s/mean(s,'all'); else, s = s./mean(s,2); end, f = zeros(N,1);
for i = 1:N
    rows = (i-1)*A*T+(1:A*T); X = I.Xa(rows,:); y = reshape(I.Y(rows),A,T); mu = a; P = 0;
    if n(2) > 0, X = X.*exp(I.Xs(rows,:)*bs); end
    if n(1) > 0, mu = a+M*I.Xm(first(i),:)'; end
    for r = 1:R
        e = err((i-1)*R+r,1:K)'; e(Dist == -1) = 0; eta = L*e; eta(Dist == -1) = 0;
        beta = s(r,i)*(mu+(1-gamma)*eta)+gamma*eta; beta(Dist == 2) = max(beta(Dist == 2),0);
        w = Dist == 1; beta(w) = s(r,i)*exp(mu(w)+eta(w));
        w = Dist == 5; beta(w) = s(r,i)*mu(w).*e(w).^(1./diag(L(w,w))); % Weibull: exponential draws, the second parameter is the shape
        lp = 0;
        for t = 1:T
            x = X((t-1)*A+(1:A),:); ok = ~isnan(y(:,t)) & ~any(isnan(x),2);
            if any(ok), v = x(ok,:)*beta; lp = lp+v(y(ok,t) == 1)-max(v)-log(sum(exp(v-max(v)))); end
        end
        P = P+exp(lp)/R;
    end
    f(i) = -log(P);
end
end

function err = standardNormals(E,dims)
% The model's draws by variable, (NRep*NP) x dims, made outside the model.
E = dceSimulationDefaults(E); rng(E.Seed1); N = E.NP; R = E.NRep;
if E.Draws == 1
    err = randn(N*R,dims);
elseif E.Draws == 2
    z = lhsnorm(zeros(dims*N,1),eye(dims*N),R); err = zeros(N*R,dims);
    for k = 1:dims, for n = 1:N, err((n-1)*R+(1:R),k) = z(:,(k-1)*N+n); end, end
else
    err = -sqrt(2)*erfcinv(2*dceQuasiDraws(E,dims));
end
end

function [I,R,E,O,b] = choices(opt)
% Simulated choices: two dummies and -cost, with a log-normal scale. Options:
% NM, NS, NT columns of Xm, Xs, Xt; byTask = 1: Xs differs between the choice tasks;
% N respondents; T choice tasks; missing = 1: some choice tasks and some last alternatives are missing;
% flip = 1: the cost enters with a plus sign; A alternatives; uneven = 1: all but the first
% two alternatives are missing in half of the choice tasks of some respondents;
% constrained = 1: EstimOpt.ConstVarActive = 1 before DataCleanDCE.
d = struct('N',50,'NM',0,'NS',0,'NT',0,'byTask',0,'T',6,'missing',0,'flip',0,'A',3,'uneven',0,'constrained',0);
for k = fieldnames(d)', if ~isfield(opt,k{1}), opt.(k{1}) = d.(k{1}); end, end
rng(3,'twister'); N = opt.N; T = opt.T; A = opt.A; K = 3; Q = A-1;
X = zeros(A,T,N,K); X(1:Q,:,:,1:2) = randi([0 1],Q,T,N,2); price = [1 2 4 6 8]/2; X(1:Q,:,:,3) = -price(randi(5,Q,T,N));
m = [1.2;1;.6]; s = [.8;.6;.2]; Y = zeros(A,T,N); who = kron((1:N)',ones(A*T,1));
Xm = randn(N,opt.NM); Xs = .5*randn(N,opt.NS); Xt = .5*randn(N,opt.NT); XsRows = Xs(who,:);
if opt.byTask, XsRows = XsRows+kron(.5*randn(T*N,opt.NS),ones(A,1)); end
for n = 1:N
    a = (m+.3*sum(Xm(n,:))+s.*randn(K,1))*exp(.5*exp(.3*sum(Xt(n,:)))*randn-.125);
    v = (reshape(X(:,:,n,:),A*T,K)*a).*exp(.4*sum(XsRows(who == n,:),2));
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
if opt.missing
    for n = 1:3:N, Y(:,2,n) = NaN; end                                            % a missing choice task
    for n = 2:4:N, Y(1,Y(A,:,n) == 1,n) = 1; Y(A,:,n) = NaN; end                  % the last alternative is missing
end
if opt.uneven, for n = 1:4:N, for t = 4:T, Y(1,t,n) = Y(1,t,n)+sum(Y(3:A,t,n)); Y(3:A,t,n) = NaN; end, end, end
if opt.flip, X(:,:,:,3) = -X(:,:,:,3); end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}});
if opt.missing || opt.uneven, I.MissingInd = double(isnan(Y(:))); end
if opt.NM > 0, I.Xm = Xm(who,:); end
if opt.NS > 0, I.Xs = XsRows; end
if opt.NT > 0, I.Xt = Xt(who,:); end
if opt.constrained, E.ConstVarActive = 1; end
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'options_GMXL'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
F = E; F.ConstVarActive = 0; P = optimoptions('fminunc','Algorithm','quasi-newton','GradObj','on','Display','off'); if ~opt.constrained, P = O; end %#ok<NASGU>
[~,R.MNL] = evalc('MNL(I,R,F,P)');
E.WTP_space = 0; E.FullCov = 0; E.NRep = 40; E.Dist = [0 0 0]; E.Gamma0 = 0;
b = [m;s;.2*ones(K*opt.NM,1);.3*ones(opt.NS,1);.2*ones(opt.NT,1);log(.5)];
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% GMXL from the starting values b (all iterations unless maxIter is given).
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = b(:);
if nargin > 5, O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('GMXL(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

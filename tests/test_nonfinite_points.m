function test_nonfinite_points(models)
% Trial points without a finite likelihood in GMXL, HMNL, HMXL and LCMXL (MXL has
% its own test, test_mxl_nonfinite_points).
% 1. Panel probabilities in draws in which a lognormal coefficient overflows equal
%    an independent computation in logs, in both kernels used by these models.
% 2. The gradient agrees with finite differences where some draws overflow.
% 3. Estimation from starting values whose line search meets points without a
%    finite likelihood ends at an optimum, not always the same one, with a
%    log-likelihood within 2% of the one from ordinary starting values, for LCMXL,
%    whose local optima differ more, above the one of the MNL model (before the
%    fix GMXL and LCMXL aborted with 'Supplied function ... returned NaN', HMNL
%    and HMXL returned the last point with exitf -999). Ordinary starting values
%    reject nothing.
% 4. Starting values without a finite likelihood stop with a clear error, with
%    analytical and with numerical gradients.
if nargin < 1, models = {'GMXL','HMNL','HMXL','LCMXL'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
kernels();
for m = models
    model = m{1};
    [run,start,big,cost,mnl] = fixture(model);

    %% Gradient with overflowing draws
    b = start; b(big) = 300-100*startsWith(model,'H'); % the previous code has no finite likelihood here
    r = run(b,0);
    fd = zeros(numel(b),1);
    for k = 1:numel(b)
        h = 1e-5*max(1,abs(b(k))); e = zeros(size(b)); e(k) = h;
        up = run(b+e,0); down = run(b-e,0);
        fd(k) = -(up.LL-down.LL)/(2*h);
    end
    err = max(abs(r.g(:)-fd)./max(1,abs(fd)));
    assert(isfinite(r.LL) && r.RejectedEvaluations == 0 && err < 1e-5,'%s: gradient at overflow differs from finite differences by %.2g.',model,err);
    fprintf('%s_OVERFLOW_GRADIENT_PASS LL %.4f, max relative difference %.1e\n',model,r.LL,err);

    %% Estimation through rejected points
    ordinary = run(start);
    assert(ordinary.exitf > 0 && ordinary.RejectedEvaluations == 0,'%s: ordinary start: exitflag %d, %d rejected.',model,ordinary.exitf,ordinary.RejectedEvaluations);
    hard = zeros(0,3);
    if strcmp(model,'LCMXL'), lowest = mnl; else, lowest = ordinary.LL-.02*abs(ordinary.LL); end
    shifts = [-5 -8 -11]; if strcmp(model,'LCMXL'), shifts = [-8 -11]; end % each LCMXL run takes longer
    for shift = shifts
        b = start; b(cost) = b(cost)+shift;
        r = run(b);
        assert(~isfield(r,'OptimizationError') && r.exitf > 0 && max(abs(r.g)) < .05,'%s, start %g: exitflag %d, gradient %.2g.',model,shift,r.exitf,max(abs(r.g)));
        assert(r.LL > lowest,'%s, start %g: LL %.4f, required above %.4f.',model,shift,r.LL,lowest);
        hard(end+1,:) = [shift,r.LL,r.RejectedEvaluations]; %#ok<AGROW>
    end
    met = hard(hard(:,1) <= -8,3) > 0; % in LCMXL the corrected gradient alone is enough for one of the starts
    assert(all(met) || strcmp(model,'LCMXL') && any(met),'%s: the hard starting values met no point without a finite likelihood.',model);
    fprintf('%s_REJECTED_POINTS_PASS ordinary LL %.4f%s\n',model,ordinary.LL,sprintf('; start %g: LL %.4f, %d rejected',hard'));

    %% Starting values without a finite likelihood, and beyond the parameter limit
    b = start; b(cost) = 800; numGrad = [0 0];
    if strcmp(model,'LCMXL'), b = start; b([1 4]) = 800; numGrad = [0 1]; end % ties: the limit is not certain
    bad = {b,b};
    if startsWith(model,'H'), bad{2} = start; bad{2}(1) = 2000; end
    for k = 1:2
        try
            run(bad{k},0,numGrad(k));
            error('test:NoError','Starting values without a finite likelihood were accepted.')
        catch problem
            assert(strcmp(problem.identifier,[model ':NonFiniteStart']),'Unexpected: %s %s',problem.identifier,problem.message);
        end
    end
    fprintf('%s_NONFINITE_START_PASS\n',model);
end
end

function kernels()
% mxl_panel_limit (GMXL) and mxl_choice_pages (hybrid models) against pairwise().
rng(20261223,'twister');
A = 3; T = 4; R = 1500; K = 3; N = 5;
for wtp = 0:1
    X = randi([0 2],A*T,K,N); X(:,3,:) = repmat(-[1;2;4],[T,1,N]);
    chosen = false(A*T,1,N);
    for n = 1:N, chosen((0:T-1)*A+randi(A,1,T),1,n) = true; end
    E = randn(K,R,N); E(3,1:200,:) = repmat(linspace(1.6,1.9,200),[1,1,N]);
    mu = [1;-.5;2]; bm = [.2;.1;.3]; VC = diag([1 .8 400]); scale = exp(.4*randn(1,R,N));
    opt = struct('NVarA',K,'NRep',R,'NAlt',A,'NCT',T,'NP',N,'WTP_space',wtp,'WTP_matrix',[],'Dist',[0 0 1],'mCT',0);
    if wtp, opt.WTP_matrix = [3 3]; end
    for tasks = [1 T]
        M = randn(1,tasks,N); if tasks > 1, M = repelem(M,1,A); opt.mCT = 1; else, opt.mCT = 0; end
        [p,S,Sm] = mxl_choice_pages(X,E,M,zeros(A*T,0,N),chosen,true(A*T,1,N),opt,mu,bm,VC,zeros(0,1),0,scale);
        only = mxl_choice_pages(X,E,M,zeros(A*T,0,N),chosen,true(A*T,1,N),opt,mu,bm,VC,zeros(0,1),0,scale);
        for n = 1:N
            base = mu+VC*E(:,:,n);
            [exact,big] = pairwise(chosen(:,1,n),X(:,:,n),M(:,:,n),base,bm,scale(1,:,n),wtp,A,T);
            assert(nnz(big) > 5 && nnz(~big) > 5,'The case must mix ordinary and overflowing draws.');
            assert(max(abs(p(1,:,n)-exact)) < 1e-12,'mxl_choice_pages differs from the exact probabilities: WTP %d, tasks %d.',wtp,tasks);
            given = exact; given(big) = NaN;
            limit = mxl_panel_limit(given,double(chosen(:,1,n)),X(:,:,n),base,M(:,:,n),bm,opt,scale(1,:,n));
            assert(max(abs(limit-exact)) < 1e-12 && isequal(limit(~big),exact(~big)),'mxl_panel_limit differs from the exact probabilities: WTP %d, tasks %d.',wtp,tasks);
        end
        assert(all(isfinite([S(:);Sm(:)])) && isequal(p,only),'Scores or the value-only call: WTP %d, tasks %d.',wtp,tasks);
    end
end
% A tie in the overflowing attribute: no made-up value.
opt = struct('NVarA',3,'NRep',1,'NAlt',3,'NCT',1,'NP',1,'WTP_space',0,'WTP_matrix',[],'Dist',[0 0 1],'mCT',0);
p = mxl_choice_pages([1 0 -1;0 1 -1;0 0 -2],zeros(3,1),zeros(0,1),zeros(3,0),[true;false;false],true(3,1),opt,[1;.5;800],zeros(3,0),zeros(3),zeros(0,1));
assert(isnan(p),'A tie at overflow must stay undefined.');
fprintf('KERNELS_OVERFLOW_PASS\n');
end

function [p,big] = pairwise(chosen,X,M,base,bm,scale,wtp,A,T)
% prod over tasks of 1/sum(exp(V-Vchosen)), the differences formed before the
% lognormal coefficient is applied, which is then used only through its log.
K = size(X,2); R = size(base,2); logp = zeros(1,R); big = false(1,R);
for t = 1:T
    rows = (t-1)*A+(1:A); a = base+bm*M(:,min(rows(1),size(M,2))); D = X(rows,:)-X(rows(chosen(rows)),:);
    if wtp
        s = D(:,1:K-1)*a(1:K-1,:)+D(:,K); V = sign(s).*exp(a(K,:)+log(abs(s))+log(scale));
    else
        V = (D(:,1:K-1)*a(1:K-1,:)).*scale+sign(D(:,K)).*exp(a(K,:)+log(abs(D(:,K)))+log(scale));
    end
    logp = logp-log(sum(exp(V),1)); big = big | a(K,:) > log(realmax);
end
p = exp(logp);
end

function [run,start,big,cost,mnl] = fixture(model)
% Simulated choices with a lognormal cost coefficient (third). run(b,maxIter)
% estimates the model from b with the optimizer options of DataCleanDCE. big: the
% parameter that spreads the log of the cost coefficient over the draws; cost: the
% means of that log; mnl: the log-likelihood of the MNL model of the same data.
% LCMXL has two classes and only lognormal coefficients.
rng(1,'twister'); N = 60; T = 8; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1:2) = randi([0 1],2,T,N,2);
price = [1 2 4 6 8]/2; X(1:2,:,:,3) = -price(randi(5,2,T,N));
xs = randn(N,1); LV = .7*xs+randn(N,1); LV = (LV-mean(LV))/std(LV); mea = .5+.8*LV+.6*randn(N,1);
hybrid = startsWith(model,'H'); classes = strcmp(model,'LCMXL');
mu = [2;1.5;-.3]; sd = [1;.8;.4]*~strcmp(model,'HMNL'); bl = [.5;.3;.2]*hybrid; a = zeros(K,N);
second = classes & rand(1,N) > .6; % drawn for every model: keeps the data with which the aborted estimations were reproduced
for n = 1:N, a(:,n) = mu.*(1-.8*second(n)*[1;1;0])+sd.*randn(K,1)+bl*LV(n); end
a(3,:) = exp(a(3,:));
if hybrid || classes, a(1:2,:) = a(1:2,:).*a(3,:); else, tau = .4; a = a.*exp(tau*randn(1,N)-tau^2/2); end
Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*a(:,n);
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); Y(sub2ind([A,T,N],c,1:T,repmat(n,1,T))) = 1;
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K));
E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'ProjectName',['nonfinite_' model],'SaveTxtOutput',0,'OutputDir',tempdir,...
    'NamesA',{{'x1';'x2';'-cost'}});
big = 6; cost = 3;
if hybrid
    I.Xstr = repelem(xs,A*T,1); I.Xmea = repelem(mea,A*T,1);
    E.NLatent = 1; E.MeaSpecMatrix = 0; E.MeaMatrix = 1; E.StrNorm = 0;
    start = [mu;sd;bl;.6;.5;.8;log(.6)];
    if strcmp(model,'HMNL'), start(4:6) = []; end % big is then the loading of the latent variable
elseif classes
    E.NClass = 2; big = 9; cost = [3 6];
    start = [mu;mu.*[.2;.2;1];sd;sd;.4];
else
    start = [mu;sd;log(.4)];
end
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
assert(strcmp(O.FunValCheck,'on'),'The test needs the default FunValCheck of DataCleanDCE.');
O.Display = 'off'; E.WTP_space = double(hybrid); E.FullCov = 0; E.NRep = 100; E.Dist = [0 0 1];
if classes, E.Dist = ones(1,6); end
E.GPU = 'cpu'; E.HessEstFix = 0; E.RobustStd = 0; E.Scores = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)'); mnl = R.MNL.LL;
run = @(b,varargin) estimate(model,b,I,R,E,O,varargin{:});
end

function r = estimate(model,b,I,R,E,O,maxIter,numGrad) %#ok<INUSL>
global B_backup %#ok<GVMIS>
kept = B_backup; restore = onCleanup(@() putBack(kept)); %#ok<NASGU>
B_backup = b;
if nargin > 6, O.MaxIter = maxIter; end %#ok<NASGU>
if nargin > 7, E.NumGrad = numGrad; end %#ok<NASGU>
[~,r] = evalc('feval(model,I,R,E,O)');
r.g = r.g(:);
end

function putBack(kept)
global B_backup %#ok<GVMIS>
B_backup = kept;
end

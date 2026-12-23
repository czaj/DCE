function test_mxl_nonfinite_points(outDir)
% Trial points at which exp of a lognormal coefficient overflows.
% 1. Panel probabilities of the overflowing draws equal an independent
%    computation from utility differences in logs, and their scores are finite;
%    also with coefficients held at a probability mass (EstimOpt.Spike).
% 2. MXL estimation from starting values whose line search meets points without
%    a finite likelihood reaches the same optimum as ordinary starting values
%    (before the fix: 'Supplied function ... returned NaN', estimation aborted).
% 3. Starting values without a finite likelihood stop with a clear error.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>

%% 1. Choice probabilities at overflow
rng(20261223,'twister');
NAlt = 3; NCT = 4; R = 2000; K = 3;
for wtp = 0:1
    for tasks = [1 NCT]                       % covariates of means: per person or per task
    for held = {[],[0;NaN;NaN],[0;.7;NaN]}    % coefficients at a mass
        X = randi([0 2],NAlt*NCT,K);          % many zeros: 0*Inf
        X(:,3) = -repmat([1;2;4],NCT,1);      % the lognormal attribute has no ties
        Y = zeros(NAlt*NCT,1); Y((0:NCT-1)*NAlt+randi(NAlt,1,NCT)) = 1;
        M = randn(1,tasks); if tasks > 1, M = repelem(M,1,NAlt); end
        E = randn(K,R); E(3,1:200) = linspace(1.6,1.9,200); mu = [1;-.5;2]; bm = [.2;.1;.3]; VC = diag([1 .8 400]);
        opt = struct('NVarA',K,'NRep',R,'WTP_space',wtp,'WTP_matrix',[3 3],'Dist',[0 0 1],'NAlt',NAlt,'NCT',NCT);
        if wtp == 0, opt.WTP_matrix = []; end
        [p,S,Sm] = mxl_choice(Y,X,M,zeros(NCT*NAlt,0),E,opt,mu,bm,VC,[],[],[],held{1});
        [exact,big] = pairwise(Y,X,M,E,mu,bm,VC,wtp,NAlt,NCT,held{1});
        assert(nnz(big) > 5 && nnz(~big) > 5,'The case must mix ordinary and overflowing draws.');
        assert(all(isfinite([p(:);S(:);Sm(:)])),'Non-finite probabilities or scores: WTP %d, tasks %d.',wtp,tasks);
        assert(max(abs(p-exact)) < 1e-12,'Probabilities differ from the exact ones: WTP %d, tasks %d.',wtp,tasks);
        assert(isequal(p,mxl_choice(Y,X,M,zeros(NCT*NAlt,0),E,opt,mu,bm,VC,[],[],[],held{1})),'Value-only call differs.');
        fprintf('MXL_OVERFLOW_PASS WTP=%d tasks=%d held %d overflowing draws %d of %d, max difference %.1e\n',wtp,tasks,nnz(~isnan(held{1})),nnz(big),R,max(abs(p-exact)));
    end
    end
end
% A tie in the overflowing attribute is decided by coefficients that are lost: no made-up value.
X = [1 0 -1;0 1 -1;0 0 0]; opt = struct('NVarA',3,'NRep',1,'WTP_space',0,'WTP_matrix',[],'Dist',[0 0 1],'NAlt',3,'NCT',1);
X(3,3) = -2;
p = mxl_choice([1;0;0],X,zeros(0,1),zeros(3,0),[0;0;0],opt,[1;.5;800],zeros(3,0),zeros(3),[]);
assert(isnan(p),'A tie at overflow must stay undefined.');

%% 2. Estimation through rejected trial points
rng(1,'threefry');
[INPUT,EstimOpt,start] = simulate(60,8);
EstimOpt.OutputDir = outDir;
[INPUT,Results,EstimOpt,OptimOpt] = DataCleanDCE(INPUT,EstimOpt);
OptimOpt.Display = 'off';
assert(strcmp(OptimOpt.FunValCheck,'on'),'The test needs the default FunValCheck of DataCleanDCE.');
EstimOpt.WTP_space = 1; EstimOpt.FullCov = 0; EstimOpt.Dist = [0 0 0 1]; EstimOpt.NRep = 200;
EstimOpt.GPU = 'cpu'; EstimOpt.HessEstFix = 0; EstimOpt.RobustStd = 0; EstimOpt.EffectiveMoments = 0;
Results.MNL = MNL(INPUT,Results,EstimOpt,OptimOpt);
ordinary = estimate(start,INPUT,Results,EstimOpt,OptimOpt);
far = start; far(4) = -8; far(8) = .1;
hard = estimate(far,INPUT,Results,EstimOpt,OptimOpt);
assert(ordinary.RejectedEvaluations == 0 && hard.RejectedEvaluations > 0,'Rejected points: %d and %d.',ordinary.RejectedEvaluations,hard.RejectedEvaluations);
assert(hard.exitf > 0 && max(abs(hard.g)) < 1e-2,'Not converged: exitflag %d, gradient %.2g.',hard.exitf,max(abs(hard.g)));
assert(abs(hard.LL-ordinary.LL) < 1e-6*abs(ordinary.LL) && max(abs(hard.bhat-ordinary.bhat)) < 1e-3,'Different optimum: LL %.8f and %.8f.',hard.LL,ordinary.LL);
fprintf('MXL_REJECTED_POINTS_PASS %d rejected, LL %.6f in both runs\n',hard.RejectedEvaluations,hard.LL);

%% 3. Starting values without a finite likelihood
bad = start; bad(4) = 10; bad(8) = .1;
try
    estimate(bad,INPUT,Results,EstimOpt,OptimOpt);
    error('test:NoError','Starting values without a finite likelihood were accepted.')
catch problem
    assert(strcmp(problem.identifier,'MXL:NonFiniteStart'),'Unexpected: %s %s',problem.identifier,problem.message);
end
fprintf('MXL_NONFINITE_START_PASS\n');
end

function r = estimate(b,INPUT,Results,EstimOpt,OptimOpt)
global B_backup %#ok<GVMIS>
kept = B_backup; restore = onCleanup(@() putBack(kept)); %#ok<NASGU>
B_backup = b;
r = MXL(INPUT,Results,EstimOpt,OptimOpt);
r.bhat = r.bhat(:);
end

function putBack(kept)
global B_backup %#ok<GVMIS>
B_backup = kept;
end

function [p,big] = pairwise(Y,X,M,E,mu,bm,VC,wtp,NAlt,NCT,held)
% prod over tasks of 1/sum(exp(V-Vchosen)), the differences formed before the
% lognormal coefficient is applied, which is then used only through its log.
R = size(E,2); K = size(X,2); base = mu+VC*E; logp = zeros(1,R); big = false(1,R);
for t = 1:NCT
    rows = (t-1)*NAlt+(1:NAlt); c = rows(Y(rows) == 1);
    a = base+bm*M(:,min(rows(1),size(M,2)));
    for k = find(~isnan(held(:)')), a(k,:) = held(k); end
    D = X(rows,:)-X(c,:);
    if wtp
        s = D(:,1:K-1)*a(1:K-1,:)+D(:,K); V = sign(s).*exp(a(K,:)+log(abs(s)));
    else
        V = D(:,1:K-1)*a(1:K-1,:)+sign(D(:,K)).*exp(a(K,:)+log(abs(D(:,K))));
    end
    logp = logp-log(sum(exp(V),1));
    big = big | a(K,:) > log(realmax);
end
p = exp(logp);
end

function [I,E,b] = simulate(N,T)
% Three attributes and minus cost, WTP space, lognormal cost coefficient.
rng(1); A = 3; K = 4; % keeps the generator chosen by the caller
X = zeros(A,T,N,K); X(1:2,:,:,1:3) = randi([0 1],2,T,N,3);
cost = [1 2 4 6 8]; X(1:2,:,:,4) = -cost(randi(5,2,T,N));
b = [2;3;2.5;-.5;1.5;1.5;2;.6];
wtp = b(1:3)+b(5:7).*randn(3,N); rand(3,N); scale = exp(b(4)+b(8)*randn(1,N));
Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*(scale(n)*[wtp(:,n);1]);
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1);
    Y(sub2ind([A,T,N],c,1:T,repmat(n,1,T))) = 1;
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K));
E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'ProjectName','mxl_nonfinite','SaveTxtOutput',0,'NamesA',{{'x1';'x2';'x3';'-cost'}});
end

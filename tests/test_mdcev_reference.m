function test_mdcev_reference(parts)
% MDCEV and MMDCEV against computations that share no code with the package.
% The model is Bhat (2008, Transportation Research Part B 42, 274-303) without an outside
% good: V_k = b'z_k + (alpha_k - 1) ln(x_k/gamma_k + 1) - ln p_k (eq. 10), the Jacobian
% elements c_i = (1 - alpha_i)/(e_i + gamma_i p_i) (eq. 18) and the probability of the
% expenditure pattern (eq. 19), with alpha = 1 - exp(-parameter), gamma = exp(parameter)
% and sigma = exp(last parameter).
% 'likelihood' probs_mdcev (one value per task) and probs_mmdcev (one per respondent, draws
%              given) equal a loop over tasks and draws written from these equations, for
%              alpha, gamma and mixed profiles, grouped parameters, covariates of the profile
%              and of the means, diagonal and full covariance, fixed, normal and lognormal
%              coefficients; the analytical scores equal central finite differences.
% 'density'    the probabilities of all consumption patterns sum and integrate to one
%              (two and three goods), so the expression is a proper density of expenditures.
% 'demand'     Tools/mdcevDemand equals the enumeration algorithm of Pinjari and Bhat (2011),
%              written here independently, also for alphas and gammas that differ between goods.
% 'expected'   MMDCEV_demand and MDCEV_demand equal the expected quantities computed as integrals (two
%              goods, one normal coefficient), task by task. MMDCEV_demand paired the taste draws
%              with error draws that were functions of them (two scrambled Sobol nets with the
%              same point index): single tasks were off by up to 22% whatever NSim.
% 'recovery'   MDCEV on 1500 and MMDCEV on 120 x 5 simulated tasks (exact utility maximisation):
%              the log-likelihood at the estimates equals the loop, exceeds the one at the true
%              values, and every estimate is within four standard errors of the truth.
% 'units'      quantities of about 0.1, 30 and 1000 (alpha, gamma and mixed profile): MDCEV from its default
%              starting values, with the options of DataCleanDCE_MDCEV, ends at the maximum found from the
%              true values; so does MMDCEV started from it. The default start was a regression of the
%              quantities: from quantities in the tens on the optimizer stopped up to thousands of points
%              below the maximum with exit flag 1 and without a standard error, or at NaN.
% Fast (about half a minute), CPU, writes no file. Needs Tools on the path.
if nargin < 1, parts = {'likelihood','density','demand','expected','recovery','units'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    rng(20261224,'twister'); % every part has its own fixed data, whichever parts are run
    feval(['part_' p{1}]);
end
fprintf('test_mdcev_reference passed\n');
end

%% Likelihood and scores
function part_likelihood()
A = 4; N = 30; K = 3;
specs = {[1 2 3 4;0 0 0 0],[0 0 0 0;1 2 3 4],[1 2 0 0;0 0 1 2],[1 1 2 2;0 0 0 0],[0 0 0 0;1 2 2 1],[1 1 0 2;0 1 1 0],[1 0 0 2;0 1 0 0]};
worst = [0 0];
for s = 1:numel(specs)
    for cov = 0:1
        spec = specs{s}; nAlpha = max(spec(1,:));
        o = struct('NAlt',A,'NCT',1,'NP',N,'NVarA',K,'NVarM',cov,'NVarU',cov,'RealMin',0,'GPU','cpu','SpecProfile',spec,'NVarP',nAlpha+max(spec(2,:)));
        [Y,price] = quantities(A,N);
        Xa = randn(A*N,K); Xm = randn(N,cov); Xu = randn(N,cov);
        data = struct('Y',Y,'priceMat',price,'Xa',Xa,'Xm',Xm,'Xu',[ones(N,cov),Xu]);
        beta = .5*randn(K,1); bm = .3*randn(K,cov); coef = [.2+.8*rand(1,o.NVarP); .3*randn(cov,o.NVarP)]; ls = .4*randn;
        b = [beta; bm(:); coef(:); ls];
        [f,g] = probs_mdcev(data,o,b);
        fr = zeros(N,1);
        for t = 1:N
            bt = beta; if cov, bt = bt+bm*Xm(t,:)'; end
            [al,ga] = profile([1,Xu(t,:)]*coef,spec);
            fr(t) = -logProbability(Y(:,t),price(:,t),Xa((t-1)*A+(1:A),:)*bt,al,ga,exp(ls));
        end
        worst = max(worst,[max(abs(f-fr)),differences(@(x) probs_mdcev(data,o,x),b,g)]);
    end
end
assert(worst(1) < 1e-10,'MDCEV: likelihood differs from the loop by %.3g.',worst(1));
assert(worst(2) < 1e-6,'MDCEV: scores differ from finite differences by %.3g (relative).',worst(2));
fprintf('MDCEV_REFERENCE_PASS likelihood %.1e, scores %.1e\n',worst);
A = 3; N = 4; T = 3; R = 5; worst = [0 0];
specs = {[1 2 3;0 0 0],[0 0 0;1 2 3],[1 0 2;0 1 0],[1 1 0;0 1 2]};
for s = 1:numel(specs)
    for fullCov = 0:1
        for dist = {[0 1 0],[-1 0 1]}
            spec = specs{s}; nAlpha = max(spec(1,:)); Dist = dist{1}; cov = mod(s+fullCov,2);
            o = struct('NAlt',A,'NCT',T,'NP',N,'NRep',R,'NVarA',K,'NVarM',cov,'NVarU',cov,'RealMin',0,'GPU','cpu', ...
                'FullCov',fullCov,'Dist',Dist,'SpecProfile',spec,'NVarP',nAlpha+max(spec(2,:)));
            [Y,price] = quantities(A,T*N);
            Xa = .7*randn(A*T,K,N); err = randn(K,R*N); err(Dist == -1,:) = 0; Xm = randn(cov,N); Xu = randn(T*N,cov);
            data = struct('Y',Y,'priceMat',price,'Xa',Xa,'err',err,'Xm',Xm,'Xu',[ones(T*N,cov),Xu]);
            beta = .4*randn(K,1); bm = .3*randn(K,cov); coef = [.2+.8*rand(1,o.NVarP); .3*randn(cov,o.NVarP)]; ls = .3*randn;
            if fullCov, V = tril(.4*randn(K)); V(Dist == -1,:) = 0; V(:,Dist == -1) = 0; v = V(tril(true(K)));
            else, V = diag(.3+.4*rand(K,1)); V(Dist == -1,Dist == -1) = 0; v = diag(V); end
            b = [beta; v; bm(:); coef(:); ls];
            [f,g] = probs_mmdcev(data,o,b);
            fr = zeros(N,1);
            for n = 1:N
                L = zeros(R,1);
                for r = 1:R
                    bt = beta+V*err(:,(n-1)*R+r); if cov, bt = bt+bm*Xm(:,n); end
                    bt(Dist == 1) = exp(bt(Dist == 1)); lp = 0;
                    for t = (n-1)*T+(1:T)
                        [al,ga] = profile([1,Xu(t,:)]*coef,spec);
                        lp = lp+logProbability(Y(:,t),price(:,t),Xa((t-(n-1)*T-1)*A+(1:A),:,n)*bt,al,ga,exp(ls));
                    end
                    L(r) = exp(lp);
                end
                fr(n) = -log(mean(L));
            end
            worst = max(worst,[max(abs(f-fr)./abs(fr)),differences(@(x) probs_mmdcev(data,o,x),b,g)]);
        end
    end
end
assert(worst(1) < 1e-10,'MMDCEV: likelihood differs from the loop by %.3g (relative).',worst(1));
assert(worst(2) < 1e-6,'MMDCEV: scores differ from finite differences by %.3g (relative).',worst(2));
fprintf('MMDCEV_REFERENCE_PASS likelihood %.1e, scores %.1e\n',worst);
end

%% The probabilities of all consumption patterns sum to one
function part_density()
cases = {[1 2;0 0],[.3;-.2],[.4;.9],[1.3;.8],log(.7),5; ...
         [0 0;1 2],[.3;-.2],[.2;-.5],[1.3;.8],log(1.4),5; ...
         [1 0;0 1],[.1;.4],[.7;.3],[1;1],0,3; ...
         [1 0 2;0 1 0],[.3;-.2;.1],[.5;.4;1],[.7;1.6;1.1],log(.6),6};
worst = 0;
for c = 1:size(cases,1)
    [spec,v,prof,price,ls,E] = cases{c,:}; K = numel(v);
    dens = @(X) density(X,price,v,prof,ls,spec);
    total = 0;
    for k = 1:K, X = zeros(K,1); X(k) = E/price(k); total = total+dens(X); end      % one good takes the budget
    pairs = nchoosek(1:K,2);
    for r = 1:size(pairs,1)                                                          % two goods: the expenditure on the second
        total = total+integral(@(e) dens(twoGoods(e,pairs(r,1),pairs(r,2),K,price,E)),0,E,'AbsTol',1e-11,'RelTol',1e-10);
    end
    if K == 3                                                                        % three goods
        fun = @(e2,e3) reshape(dens([max(E-e2(:)'-e3(:)',1e-300)/price(1); max(e2(:)',1e-300)/price(2); max(e3(:)',1e-300)/price(3)]),size(e2));
        total = total+integral2(fun,0,E,0,@(e2) E-e2,'AbsTol',1e-10,'RelTol',1e-9);
    end
    worst = max(worst,abs(total-1));
end
assert(worst < 1e-7,'MDCEV: the probabilities of all consumption patterns sum to 1%+.3g.',worst);
fprintf('MDCEV_DENSITY_PASS %.1e\n',worst);
end

%% Demand
function part_demand()
worst = 0; zeros_ = 0;
for kind = 1:3
    for rep = 1:30
        K = 2+randi(3); al = zeros(K,1); ga = ones(K,1);
        if kind ~= 2, al = 1-exp(-.8*randn(K,1)); end
        if kind ~= 1, ga = exp(.7*randn(K,1)); end
        p = exp(.5*randn(K,1)); E = 2+5*rand; psi = exp(randn(K,1));
        x = mdcevDemand(log(psi./p),p,al,ga,E,[]);
        worst = max([worst,max(abs(x-enumeration(psi,p,al,ga,E))),abs(p'*x-E)]); zeros_ = zeros_+sum(x == 0);
    end
end
assert(worst < 1e-9 && zeros_ > 50,'mdcevDemand differs from the enumeration algorithm by %.3g (%d corner solutions).',worst,zeros_);
fprintf('MDCEV_DEMAND_PASS %.1e, %d goods not consumed\n',worst,zeros_);
end

%% Expected demand, one task at a time
function part_expected()
NP = 8; b = .5; s = 1; gamma = [.7;1.5]; sigma = .6; NSim = 1024;
X = [linspace(-1.5,1.5,NP);zeros(1,NP)]; price = .6+rand(2,NP); E = 2+4*rand(1,NP); fixed = zeros(2,NP); mixed = fixed;
for n = 1:NP
    dx = X(1,n)-X(2,n); q = @(w) firstGood(w,price(:,n),gamma,E(n));          % quantity of good 1 given w = log(psi_1/psi_2)
    logistic = @(l) 1./(4*cosh(l/2).^2);                                      % density of the difference of two extreme value errors
    fixed(1,n) = integral(@(l) q(b*dx+sigma*l).*logistic(l),-40,40,'AbsTol',1e-7,'RelTol',1e-7);
    mixed(1,n) = integral2(@(z,l) q((b+s*z)*dx+sigma*l).*exp(-z.^2/2)/sqrt(2*pi).*logistic(l),-7,7,-30,30,'AbsTol',1e-5,'RelTol',1e-5);
end
fixed(2,:) = (E-price(1,:).*fixed(1,:))./price(2,:); mixed(2,:) = (E-price(1,:).*mixed(1,:))./price(2,:);
r.INPUT = struct('Xa',X(:),'Y',zeros(2,NP),'priceMat',price,'I',E(:),'Xm',[],'Xu',[]); r.bhat = [b;log(gamma);log(sigma)];
r.EstimOpt = struct('NAlt',2,'NCT',1,'NP',NP,'NSim',NSim,'NVarA',1,'NVarM',0,'NVarU',0,'NVarP',2,'SpecProfile',[0 0;1 2],'Display',0);
gap = max(abs(MDCEV_demand(r,[])-fixed)./fixed,[],'all');
assert(gap < .02,'MDCEV_demand differs from the expected quantities by up to %.1f%%.',100*gap);
r.INPUT.Xa = reshape(X,2,1,NP); r.bhat = [b;s;log(gamma);log(sigma)]; r.EstimOpt.FullCov = 0; r.EstimOpt.Dist = 0; r.EstimOpt.NRep = NSim;
for d = {{6,'respondent',.01},{6,'global',.01},{4,'respondent',.03},{1,'respondent',.1}} % type of the taste draws, layout, largest relative error allowed
    m = r; m.EstimOpt.Draws = d{1}{1}; m.EstimOpt.SobolLayout = d{1}{2}; m.EstimOpt = dceSimulationDefaults(m.EstimOpt); % the settings of the draws as MMDCEV stores them
    gapm = max(abs(MMDCEV_demand(m,[])-mixed)./mixed,[],'all');
    assert(gapm < d{1}{3},'MMDCEV_demand, Draws = %d, %s layout: a quantity differs from the expected one by %.1f%%.',d{1}{1:2},100*gapm);
    fprintf('MMDCEV_EXPECTED_DEMAND_PASS Draws = %d, %s layout: largest relative error %.4f (MDCEV %.4f)\n',d{1}{1:2},gapm,gap);
end
end

function x = firstGood(w,p,gamma,E)
% Gamma profile, two goods: both consumed, or a corner.
m1 = exp(w)/p(1); m2 = 1/p(2); lambda = (gamma(1)*p(1)*m1+gamma(2)*p(2)*m2)/(E+gamma'*p);
x = min(max(gamma(1)*(m1./lambda-1),0),E/p(1));
end

%% Parameter recovery through the public functions
function part_recovery()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
O = optimset('Algorithm','quasi-newton','GradObj','on','Hessian','off','MaxIter',500,'Display','off','FinDiffType','central','TolFun',1e-8,'TolX',1e-8);
A = 4; beta = [.6;1;-.5]; sigma = .7;
for profileType = 1:2
    if profileType == 1, spec = [1:A;zeros(1,A)]; prof = -log(1-[.3 -.5 .6 -1.5]); else, spec = [zeros(1,A);1:A]; prof = log([.5 1.5 3 1]); end
    [I,Y,price] = simulate(1500,1,A,beta,zeros(3),prof,spec,sigma,[0 0 0]);
    E = struct('NP',1500,'NCT',1,'NAlt',A,'Profile',profileType,'Display',0,'HessEstFix',3,'GPU','cpu');
    B_backup = []; [~,r] = evalc('MDCEV(I,struct,E,O)');
    truth = [beta; prof(:); log(sigma)];
    LL = [0 0]; [al,ga] = profile(r.bhat(4:7)',spec); [al0,ga0] = profile(prof,spec);
    for t = 1:1500
        z = I.Xa((t-1)*A+(1:A),:);
        LL = LL+[logProbability(Y(:,t),price(:,t),z*r.bhat(1:3),al,ga,exp(r.bhat(end))),logProbability(Y(:,t),price(:,t),z*beta,al0,ga0,sigma)];
    end
    z = (r.bhat-truth)./r.std;
    assert(abs(r.LL-LL(1)) < 1e-7 && LL(1) > LL(2),'MDCEV, Profile %d: LL %.6f, loop %.6f, at the true values %.6f.',profileType,r.LL,LL);
    assert(r.exitf > 0 && all(abs(z) < 4),'MDCEV, Profile %d: exit flag %d, largest |estimate - truth|/se = %.2f.',profileType,r.exitf,max(abs(z)));
    % reported alpha, gamma and sigma, with delta-method standard errors
    if profileType == 1, t = [1-exp(-r.bhat(4:7)), r.std(4:7).*exp(-r.bhat(4:7))]; else, t = [exp(r.bhat(4:7)), r.std(4:7).*exp(r.bhat(4:7))]; end
    assert(max(abs(r.DetailsProfile(:,[1 3])-t),[],'all') < 1e-12 && max(abs(r.DetailsScale([1 3])-exp(r.bhat(end))*[1 r.std(end)])) < 1e-12,'MDCEV: transformed parameters.');
    fprintf('MDCEV_RECOVERY_PASS Profile %d, LL %.4f, largest |z| %.2f\n',profileType,r.LL,max(abs(z)));
end
% MMDCEV: a normal and a lognormal coefficient, gamma profile
N = 120; T = 5; sd = [.5;.6]; beta = [.6;-.2]; prof = log([.6 1.5 2.5]); spec = [0 0 0;1 2 3]; A = 3;
I = simulate(N,T,A,beta,diag(sd),prof,spec,sigma,[0 1]);
E = struct('NP',N,'NCT',T,'NAlt',A,'Profile',2,'Display',0,'HessEstFix',5,'GPU','cpu','NRep',128,'Draws',6,'Dist',[0 1],'FullCov',0);
B_backup = []; [~,m] = evalc('MDCEV(I,struct,E,O)');
B_backup = []; [~,r] = evalc('MMDCEV(I,struct(''MDCEV'',m),E,O)');
truth = [beta; sd; prof(:); log(sigma)]; b = r.bhat; b(3:4) = abs(b(3:4)); z = (b-truth)./r.std;
assert(r.exitf > 0 && r.LL > m.LL && all(abs(z) < 4),'MMDCEV: exit flag %d, LL %.4f (MDCEV %.4f), largest |estimate - truth|/se = %.2f.',r.exitf,r.LL,m.LL,max(abs(z)));
fprintf('MMDCEV_RECOVERY_PASS LL %.4f (MDCEV %.4f), largest |z| %.2f\n',r.LL,m.LL,max(abs(z)));
end

%% Default starting values and the units of the quantities
function part_units()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
A = 4; N = 180; beta = [.6;1;-.5]; sigma = .7; name = {'alpha','gamma','mixed'}; specs = {[1:A;zeros(1,A)],[zeros(1,A);1:A],[1 2 0 0;0 0 1 2]};
for k = 1:3
    for unit = [.1 30 1000]
        alphas = -log(1-[.3 -.5 .6 .1]); gammas = log(unit*[.5 1.5 1 .7]); prof = [alphas(specs{k}(1,:) > 0),gammas(specs{k}(2,:) > 0)];
        I = simulate(N,1,A,beta,zeros(3),prof,specs{k},sigma,[0 0 0],unit); I.I = (1+1e-9)*I.I;
        E = struct('NP',N,'NCT',1,'NAlt',A,'SpecProfile',specs{k},'Display',0,'GPU','cpu','SaveTxtOutput',0,'OutputDir',tempdir);
        B_backup = []; [~,I,R,E,O] = evalc('DataCleanDCE_MDCEV(I,E)');
        B_backup = []; [~,r] = evalc('MDCEV(I,R,E,O)');
        Q = struct('MDCEV',struct('b0',[beta;prof(:);log(sigma)])); B_backup = []; [~,q] = evalc('MDCEV(I,Q,E,O)');
        c = MDCEV0_again(R.MDCEV0,E,O);
        assert(r.exitf > 0 && abs(r.LL-q.LL) < 1e-3 && all(isfinite(r.std)) && max(abs(r.bhat-q.bhat)./q.std) < .02, ...
            'MDCEV, %s profile, quantities of about %g: LL %.4f from the default start, %.4f from the true values, %d of %d standard errors, exit flag %d.',name{k},unit,r.LL,q.LL,sum(isfinite(r.std)),numel(r.std),r.exitf);
        assert(abs(c.LL-R.MDCEV0.LL) < .1,'Constants-only model of DataCleanDCE_MDCEV, %s profile, quantities of about %g: LL %.4f, the maximum is %.4f.',name{k},unit,R.MDCEV0.LL,c.LL);
        if unit == 1000 % MMDCEV on the same tasks taken as a panel of three tasks
            E.NP = N/3; E.NCT = 3; E.NRep = 32; E.FullCov = 0; E.Dist = [0 0 0]; O.MaxIter = 200; R.MDCEV = r; Q = struct('MDCEV',q);
            B_backup = []; [~,r] = evalc('MMDCEV(I,R,E,O)'); B_backup = []; [~,q] = evalc('MMDCEV(I,Q,E,O)');
            assert(abs(r.LL-q.LL) < 1e-2 && r.LL > R.MDCEV.LL-1e-6,'MMDCEV, %s profile, quantities of about %g: LL %.4f after the default start of MDCEV, %.4f after the true values.',name{k},unit,r.LL,q.LL);
        end
        fprintf('MDCEV_UNITS_PASS %s profile, quantities of about %g: LL %.4f\n',name{k},unit,r.LL);
    end
end
end

function r = MDCEV0_again(c,E,O) %#ok<INUSD>
% the constants-only model once more, from its own estimates and with the optimizer of the full model
global B_backup %#ok<GVMIS>
B_backup = []; [~,r] = evalc('MDCEV(c.INPUT,struct(''MDCEV'',struct(''b0'',c.bhat)),E,O)');
end

%% Independent computations
function lp = logProbability(x,p,v,alpha,gamma,sigma)
% One task: Bhat (2008), eqs. (10), (18), (19).
e = p.*x; V = v+(alpha-1).*log(e./(gamma.*p)+1)-log(p);
C = find(x > 0); M = numel(C); c = (1-alpha(C))./(e(C)+gamma(C).*p(C));
lp = log((1/sigma^(M-1))*prod(c)*sum(1./c)*prod(exp(V(C)/sigma))/sum(exp(V/sigma))^M*factorial(M-1));
end

function [alpha,gamma] = profile(u,spec)
% u: one value per profile parameter (alphas first); spec: 2 x NAlt group numbers, 0 = alpha 0 or gamma 1.
A = size(spec,2); alpha = zeros(A,1); gamma = ones(A,1); nAlpha = max(spec(1,:));
for k = 1:A
    if spec(1,k) > 0, alpha(k) = 1-exp(-u(spec(1,k))); end
    if spec(2,k) > 0, gamma(k) = exp(u(nAlpha+spec(2,k))); end
end
end

function x = enumeration(psi,p,alpha,gamma,E)
% Maximise sum_k gamma_k/alpha_k psi_k ((x_k/gamma_k+1)^alpha_k - 1) subject to p'x = E, x >= 0:
% goods enter in the order of psi_k/p_k until the next one is not worth buying.
K = numel(psi); mu = psi./p; [sorted,order] = sort(mu,'descend'); x = zeros(K,1);
for M = 1:K
    i = order(1:M); a = alpha(i); g = gamma(i); q = p(i); m = mu(i);
    if all(a == 0)
        lambda = sum(g.*q.*m)/(E+sum(q.*g));
    else
        spend = @(l) sum(q.*g.*((m./exp(l)).^(1./(1-a))-1))-E;
        high = log(min(m)); low = high-1; while spend(low) < 0, low = low-1; end
        if spend(high) > 0, continue, end
        lambda = exp(fzero(spend,[low high],optimset('TolX',1e-15)));
    end
    if M == K || sorted(M+1) <= lambda
        x(i) = max(g.*((m./lambda).^(1./(1-a))-1),0); return
    end
end
error('test_mdcev_reference:enumeration','No solution of the first-order conditions found.');
end

function [I,Y,price] = simulate(N,T,A,beta,V,prof,spec,sigma,Dist,unit)
% Quantities from exact utility maximisation; the first attribute is a dummy of good 1. unit: size of the quantities (1).
if nargin < 10, unit = 1; end
K = numel(beta); n = N*T; Xa = zeros(A,n,K); Xa(1,:,1) = 1; Xa(:,:,2) = rand(A,n); if K > 2, Xa(:,:,3) = .5*randn(A,n); end
price = exp(.5*randn(A,n)); E = 4+exp(1+.5*randn(1,n)); bn = beta+V*randn(K,N); bn(Dist == 1,:) = exp(bn(Dist == 1,:));
E = E*unit;
[alpha,gamma] = profile(prof,spec); Y = zeros(A,n);
for t = 1:n
    psi = exp(reshape(Xa(:,t,:),A,K)*bn(:,ceil(t/T))-sigma*log(-log(rand(A,1))));
    Y(:,t) = enumeration(psi,price(:,t),alpha,gamma,E(t));
end
I = struct('Y',Y(:),'Xa',reshape(Xa,A*n,K),'priceMat',price(:),'I',repelem(E(:),A,1));
end

function [Y,price] = quantities(A,n)
Y = 5*rand(A,n).*(rand(A,n) < .6);
for t = find(sum(Y > 0,1) == 0), Y(randi(A),t) = 1+rand; end
price = .5+2*rand(A,n);
end

function gap = differences(fun,b,g)
gn = zeros(size(g));
for k = 1:numel(b)
    h = 1e-6*max(1,abs(b(k))); d = zeros(size(b)); d(k) = h;
    gn(:,k) = (fun(b+d)-fun(b-d))/(2*h);
end
gap = max(abs(g-gn),[],'all')/max(1,max(abs(gn),[],'all'));
end

function d = density(X,price,v,prof,ls,spec)
n = size(X,2); A = size(X,1);
o = struct('NAlt',A,'NCT',1,'NP',n,'NVarA',A,'NVarM',0,'NVarU',0,'RealMin',0,'GPU','cpu','SpecProfile',spec,'NVarP',max(spec(1,:))+max(spec(2,:)));
data = struct('Xa',repmat(eye(A),n,1),'Y',X,'priceMat',repmat(price,1,n),'Xm',zeros(n,0),'Xu',zeros(n,0));
d = exp(-probs_mdcev(data,o,[v;prof(1:o.NVarP);ls]))';
end

function X = twoGoods(e,i,j,K,price,E)
X = zeros(K,numel(e)); X(j,:) = max(e,1e-300)/price(j); X(i,:) = max(E-e,1e-300)/price(i);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

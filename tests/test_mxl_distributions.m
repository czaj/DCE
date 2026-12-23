function test_mxl_distributions(parts)
% MXL with distributions other than normal and lognormal (Dist = 3, 4 and 9-17).
% 'gradient'   Dist 4 and 9-17 in different positions, FullCov 0 and 1, preference and
%              WTP space (1 and 2 cost coefficients), covariates of scale, missing choice
%              tasks and alternatives: the likelihood of each respondent equals a direct
%              computation with the quantile functions of the Statistics Toolbox, and the
%              analytical gradient equals its finite differences. Before, the gradient of
%              the second parameter was wrong, and with FullCov = 1 that of the first one
%              and of the covariances as well.
% 'estimate'   the default (analytical gradient) gives the same optimum and standard
%              errors as NumGrad = 1; also with weights and a constrained parameter.
% 'triangular' Dist = 3, which always stopped: likelihood, starting values, estimation.
% 'mixed'      Dist 2, 3 or 5-7 together with 4 or 9-17: numerical gradient with a warning.
if nargin < 1, parts = {'gradient','estimate','triangular','mixed'}; end
settings = parallel.Settings; previous = settings.Pool.AutoCreate;
restorePool = onCleanup(@() restore(settings,previous)); %#ok<NASGU>
settings.Pool.AutoCreate = false;
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Likelihood and gradient of each respondent
function part_gradient()
for d = [4 9:17]
    worst = [0 0]; count = 0; other = 9+mod(d,9); % a second distribution in the same model
    for full = 0:1
        for wtp = 0:2
            for missing = 0:2
                for Dist = {[d 0 1],[0 d 1],[d 1 other],[1 0 d]}
                    D = Dist{1}; if wtp == 2, D = [D(1) D]; end %#ok<AGROW>
                    scale = mod(count,2); count = count+1;
                    C = likelihoodCase(D,full,wtp,missing,scale);
                    name = sprintf('Dist %s, FullCov %d, WTP_space %d, missing %d, Xs %d',mat2str(D),full,wtp,missing,scale);
                    gap = checkCase(C,name); worst = max(worst,gap);
                end
            end
        end
    end
    fprintf('MXL_DISTRIBUTION_PASS Dist %d: %d cases, largest difference of the likelihood %.1e and of the gradient %.1e\n',d,count,worst);
end
end

function gap = checkCase(C,name,gradient)
args = {C.YY,C.XXa,C.XXm,C.Xs,C.err,C.E}; f = LL_mxl(args{:},C.b); direct = directLL(C);
gap = [max(abs(f-direct)./abs(direct)),0];
assert(gap(1) < 1e-9,'%s: likelihood differs from the direct computation by %.2g.',name,gap(1));
if nargin > 2 && ~gradient, return, end
[f2,g] = LL_mxl(args{:},C.b); J = zeros(size(g));
assert(max(abs(f2-f)./abs(f)) < 1e-12,'%s: the likelihood with and without the gradient differs.',name);
for k = 1:numel(C.b)
    e = zeros(size(C.b)); e(k) = 1e-5; J(:,k) = (LL_mxl(args{:},C.b+e)-LL_mxl(args{:},C.b-e))/2e-5;
end
gap(2) = max(abs(g-J),[],'all')/max(1,max(abs(J),[],'all'));
[~,k] = max(max(abs(g-J),[],1));
assert(gap(2) < 1e-6,'%s: gradient differs from finite differences by %.2g (parameter %d: %.6g instead of %.6g).',name,gap(2),k,sum(g(:,k)),sum(J(:,k)));
end

function C = likelihoodCase(Dist,full,wtp,missing,scale)
A = 3; T = 4; N = 5; R = 24; K = numel(Dist); s = RandStream('mt19937ar','Seed',1);
C.XXa = randn(s,A*T,K,N); C.XXa(:,K-max(wtp,1)+1:K,:) = -.6*abs(C.XXa(:,K-max(wtp,1)+1:K,:))-.1;
C.YY = zeros(A*T,N); [~,c] = max(rand(s,A,T*N),[],1); C.YY(sub2ind([A,T*N],c,1:T*N)) = 1;
C.XXm = zeros(0,N); C.Xs = zeros(A*T*N,0); if scale, C.Xs = repelem(randn(s,T*N,1),A,1); end
C.err = -sqrt(2)*erfcinv(2*(.01+.98*rand(s,K,R*N))); C.err(:,1:2) = 0;
drop = false(A,T,N);
if missing >= 1, drop(:,2,1) = true; drop(:,[1 4],3) = true; end % whole choice tasks
if missing == 2 % single alternatives, not the chosen ones; respondents 2 and 4 have tasks of different size
    for t = [1 3], k = find(C.YY((t-1)*A+(1:A),2) == 0,1); drop(k,t,2) = true; end
    for t = 1:T, k = find(C.YY((t-1)*A+(1:A),4) == 0,1); drop(k,t,4) = true; end
end
drop = reshape(drop,A*T,N); C.YY(drop) = NaN; C.XXa(permute(repmat(drop,1,1,K),[1 3 2])) = NaN;
size1 = reshape(sum(reshape(~drop,A,T,N),1),T,N); % alternatives in each task
index = tril(ones(K)); index(index == 1) = 1:K*(K+1)/2; [i1,i2] = find(tril(true(K)));
matrix = []; if wtp == 1, matrix = K*ones(1,K-1); elseif wtp == 2, matrix = K-1+mod(1:K-2,2); end
C.E = struct('NAlt',A,'NCT',T,'NP',N,'NRep',R,'NVarA',K,'NVarM',0,'NVarS',size(C.Xs,2),'Dist',Dist,'WTP_space',wtp,'WTP_matrix',matrix, ...
    'FullCov',full,'Triang',zeros(1,sum(Dist == 3)),'NVarNLT',0,'NLTVariables',[],'NLTType',[],'Johnson',0,'NCTMiss',sum(size1 > 0,1)','NAltMiss',max(size1,[],1)', ...
    'NAltMissInd',size1,'NAltMissIndExp',repelem(size1,A,1),'MissingCT',size1 == 0,'RealMin',0,'ExpB',[],'mCT',0,'NumGrad',0, ...
    'DiagIndex',diag(index),'indx1',i1','indx2',i2');
first = .3+.05*(1:K)'; second = .7+.1*(1:K)'; first(Dist == 0) = .4; second(Dist == 0) = .5; first(Dist == 1) = -.6; second(Dist == 1) = .4;
if full, L = .15*sin(1:K)'*cos(1:K); L = tril(L,-1)+diag(second); second = L(tril(true(K))); end
C.b = [first;second;.2*ones(size(C.Xs,2),1)];
end

function f = directLL(C)
% -log of the simulated probability of the choices of each respondent. The coefficients are the
% quantiles of the distributions at normcdf(z); with FullCov = 1 z has the correlations of the
% rows of L, whose diagonal is 1 for Dist 3, 4 and 9-17 (their second parameter is in its place).
E = C.E; K = E.NVarA; A = E.NAlt; T = E.NCT; first = C.b(1:K);
if E.FullCov, L = zeros(K); L(tril(true(K))) = C.b(K+(1:K*(K+1)/2)); n = K+K*(K+1)/2; else, L = diag(C.b(K+(1:K))); n = 2*K; end
second = diag(L); f = zeros(E.NP,1); lower = zeros(1,K); lower(E.Dist == 3) = E.Triang;
for k = 1:K
    if E.Dist(k) > 2, L(k,k) = 1; L(k,:) = L(k,:)/norm(L(k,:)); end
end
for p = 1:E.NP
    P = 0;
    for r = 1:E.NRep
        z = L*C.err(:,(p-1)*E.NRep+r); a = zeros(K,1);
        for k = 1:K, a(k) = coefficient(E.Dist(k),z(k),first(k),second(k),lower(k)); end
        if E.WTP_space > 0, a(1:end-E.WTP_space) = a(1:end-E.WTP_space).*a(E.WTP_matrix); end
        prob = 1;
        for t = 1:T
            rows = (t-1)*A+(1:A); rows = rows(~isnan(C.YY(rows,p))); if isempty(rows), continue, end
            v = C.XXa(rows,:,p)*a; if E.NVarS, v = v.*exp(C.Xs((p-1)*A*T+rows',:)*C.b(n+1:end)); end
            prob = prob/sum(exp(v-v(C.YY(rows,p) == 1)));
        end
        P = P+prob/E.NRep;
    end
    f(p) = -log(P);
end
end

function x = coefficient(d,z,a,b,lower)
u = normcdf(z); A = exp(a); B = exp(b);
switch d
    case 0, x = a+z;
    case 1, x = exp(a+z);
    case 2, x = max(a+z,0);
    case 3, x = icdf(makedist('Triangular','A',lower,'B',lower+A,'C',lower+A+B),u);
    case 4, x = wblinv(u,A,B);
    case 9, x = icdf(makedist('Loguniform','Lower',A,'Upper',B),u);
    case 10, x = gpinv(u,1/B,A/B,A);
    case 11, x = gpinv(u,1/A,B/A,0);
    case 12, x = icdf('Logistic',u,A,B);
    case 13, x = icdf('Loglogistic',u,a,1/B);
    case 14, x = gevinv(u,0,B,A);
    case 15, x = icdf('tLocationScale',u,A,B,1);
    case 16, x = raylinv(u,A);
    case 17, x = expinv(u,1/A);
end
end

%% Estimation
function part_estimate()
[I,R,E,O] = choices(); weights = .5+mod((1:E.NP)',3)/2; weights = weights/mean(weights);
for v = {{[4 0 1],0},{[10 0 1],0},{[13 0 1],0},{[4 0 1],1}}
    E.Dist = v{1}{1}; E.FullCov = v{1}{2}; J = I; F = E; if E.FullCov == 0, J.W = weights; end
    F.HessEstFix = 3; F.NumGrad = 1; a = estimate([],J,R,F,O); F.NumGrad = 0; r = estimate([],J,R,F,O); F.HessEstFix = 5; h = estimate([],J,R,F,O);
    assert(r.exitf > 0 && abs(r.LL-a.LL) < 1e-4,'MXL, Dist %s, FullCov %d: LL %.6f (exit %d), with the numerical gradient %.6f.',mat2str(E.Dist),E.FullCov,r.LL,r.exitf,a.LL);
    gap = max(abs(h.std./r.std-1)); assert(gap < 1e-3,'MXL, Dist %s: SE with HessEstFix 3 and 5 differ by %.2g.',mat2str(E.Dist),gap);
    fprintf('MXL_ESTIMATION_PASS Dist %s, FullCov %d: LL %.4f, difference from the numerical gradient %.1e, SE of HessEstFix 3 and 5 %.1e\n',mat2str(E.Dist),E.FullCov,r.LL,r.LL-a.LL,gap);
end
E.Dist = [4 0 1]; E.FullCov = 0; E.BActive = [1 1 1 0 1 1]; b = r.bhat([1 2 3 4 7 9]); b(4) = .5; r = estimate(b,I,R,E,O);
assert(r.exitf > 0 && r.bhat(4) == .5,'MXL: a constrained shape parameter must keep its value.');
end

%% Triangular
function part_triangular()
for full = 0:1
    for D = {[3 0 1],[0 3 1],[3 3 1],[1 0 3]}
        for wtp = 0:1
            C = likelihoodCase(D{1},full,wtp,2*wtp,0); C.E.Triang = -.4*(1:sum(D{1} == 3));
            checkCase(C,sprintf('Dist %s, FullCov %d, WTP_space %d',mat2str(D{1}),full,wtp),false);
        end
    end
end
[I,R,E,O] = choices(); E.HessEstFix = 3;
for D = {[3 0 1],[3 3 1]}
    E.Dist = D{1}; E.Triang = -1; start = estimate([],I,R,E,O,0); [r,text] = estimate([],I,R,E,O); m = sum(E.Dist == 3); K = 3;
    expected = log(R.MNL.bhat(1:m)+1);
    assert(max(abs(start.bhat([1:m,K+(1:m)])-[expected;expected])) < 1e-12,'Triangular: starting values of the wrong coefficient.');
    assert(contains(text,'gradient off') && r.exitf > 0 && r.LL > start.LL+1 && all(isfinite(r.std)),'Triangular: no estimates.');
    ends = exp(r.bhat(1:m))-1; assert(max(abs(r.DetailsA(1:m,1)-ends)) < 1e-12 && max(abs(r.DetailsV(1:m,1)-ends-exp(r.bhat(K+(1:m))))) < 1e-12,'Triangular: reported mode and upper end.');
    fprintf('MXL_TRIANGULAR_PASS Dist %s: LL %.4f from %.4f\n',mat2str(E.Dist),r.LL,start.LL);
end
end

%% Distributions without an analytical gradient mixed with those that have one
function part_mixed()
for D = {[2 4 1],[3 9 1],[2 12 1]}
    checkCase(likelihoodCase(D{1},0,0,0,0),mat2str(D{1}),false);
end
[I,R,E,O] = choices();
for D = {[2 4 1],[4 3 1],[5 4 1],[6 4 1],[7 4 1]}
    E.Dist = D{1}; E.HessEstFix = 5; [r,text] = estimate([],I,R,E,O,5);
    assert(contains(text,'user-supplied gradient off') && r.EstimOpt.NumGrad == 1 && r.EstimOpt.HessEstFix == 3 && isfinite(r.LL),'MXL, Dist %s must use the numerical gradient and say so.',mat2str(E.Dist));
    fprintf('MXL_MIXED_PASS Dist %s: LL %.4f\n',mat2str(E.Dist),r.LL);
end
E.Dist = [4 0 1]; [r,text] = estimate([],I,R,E,O,5);
assert(~contains(text,'user-supplied gradient off') && r.EstimOpt.NumGrad == 0 && r.EstimOpt.HessEstFix == 5,'MXL, Dist [4 0 1] must keep the analytical gradient.');
end

%% Common
function [I,R,E,O] = choices()
% Simulated choices: Weibull, normal and lognormal coefficients.
s = RandStream('mt19937ar','Seed',3); N = 100; T = 8; A = 3; X = randn(s,A,T,N,3); X(:,:,:,3) = -abs(X(:,:,:,3)); Y = zeros(A,T,N);
for n = 1:N
    a = [wblinv(rand(s),1.2,1.5);.6+.6*randn(s);exp(.3*randn(s))];
    [~,c] = max(reshape(reshape(X(:,:,n,:),A*T,3)*a,A,T)-log(-log(rand(s,A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],3));
E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}},'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName','distributions'); %#ok<NASGU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.GPU = 'cpu'; E.HessEstFix = 1; E.RobustStd = 0; E.Scores = 0; E.WTP_space = 0; E.FullCov = 0; E.NRep = 64;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = b(:);
if nargin > 5, O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('MXL(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function restore(settings,value)
settings.Pool.AutoCreate = value;
end

function test_mxl_distributions(parts)
% MXL with distributions other than normal and lognormal (Dist = 3-7 and 9-17) and with
% transformed variables (NLTVariables).
% 'gradient'   Dist 4 and 9-17 in different positions, FullCov 0 and 1, preference and
%              WTP space (1 and 2 cost coefficients), covariates of scale, missing choice
%              tasks and alternatives: the likelihood of each respondent equals a direct
%              computation with the quantile functions of the Statistics Toolbox, and the
%              analytical gradient equals its finite differences. Before, the gradient of
%              the second parameter was wrong, and with FullCov = 1 that of the first one
%              and of the covariances as well.
% 'estimate'   the default (analytical gradient) gives the same optimum and standard
%              errors as NumGrad = 1; also with weights and a constrained parameter. With weights the
%              gradient of the weighted likelihood, computed here, is zero at the estimates.
% 'triangular' Dist = 3, which always stopped: likelihood, starting values, estimation.
% 'mixed'      Dist 2, 3 or 5-7 together with 4 or 9-17: numerical gradient with a warning.
% 'scores'     individual scores of every distribution except 5-7: posterior means of the coefficient
%              itself. Before, they were means of the normal draws under it, and Dist 3 stopped.
%              With Xm that vary between choice tasks or alternatives, which stopped, they are means
%              of the average coefficient of the completed tasks; also with transformed variables.
% 'nlt'        Box-Cox and Yeo-Johnson variables: likelihood and gradient as in 'gradient', also
%              at the parameters 0 and 2, and the same optimum as NumGrad = 1. Before, the gradient
%              of the transformation parameter ignored the covariates of scale, and with missing
%              choice tasks or alternatives it stopped. The same with Xm that vary between choice
%              tasks, which always stopped, and the parameters reported with FullCov = 1 and Xm,
%              which were other parameters.
% 'johnson'    Dist 5-7: likelihood and individual scores against the formulas in the header of
%              MXL, also with different ones in a model, which stopped; Dist 5, whose
%              transformation was applied twice: starting values, estimation of known parameters,
%              reported results. Starting values of several coefficients with Dist 6 or 7.
if nargin < 1, parts = {'gradient','estimate','triangular','mixed','scores','nlt','johnson'}; end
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
    worst = [0 0]; count = 0; other = 9+mod(d+(d > 8),9); % a second distribution in the same model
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
gap = [max(abs(f-direct)./abs(direct),[],'includenan'),0]; % NaN is not left out here and below
assert(gap(1) < 1e-9,'%s: likelihood differs from the direct computation by %.2g.',name,gap(1));
if nargin > 2 && ~gradient, return, end
[f2,g] = LL_mxl(args{:},C.b); J = zeros(size(g));
assert(max(abs(f2-f)./abs(f),[],'includenan') < 1e-12,'%s: the likelihood with and without the gradient differs.',name);
h = 1e-5; if isfield(C,'step'), h = C.step; end
for k = 1:numel(C.b)
    e = zeros(size(C.b)); e(k) = h; J(:,k) = (LL_mxl(args{:},C.b+e)-LL_mxl(args{:},C.b-e))/(2*h);
end
gap(2) = max(abs(g-J),[],'all','includenan')/max(1,max(abs(J),[],'all'));
[~,k] = max(max(abs(g-J),[],1,'includenan'),[],'includenan');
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

function [f,score] = directLL(C)
% -log of the simulated probability of the choices of each respondent. The coefficients are the
% quantiles of the distributions at normcdf(z); with FullCov = 1 z has the correlations of the
% rows of L, whose diagonal is 1 for Dist 3-5 and 9-17 (their second parameter is in its place).
% Covariates of the means (XXm) have one column for each respondent or, with mCT, each alternative.
E = C.E; K = E.NVarA; A = E.NAlt; T = E.NCT; first = C.b(1:K);
if E.FullCov, L = zeros(K); L(tril(true(K))) = C.b(K+(1:K*(K+1)/2)); n = K+K*(K+1)/2; else, L = diag(C.b(K+(1:K))); n = 2*K; end
shift = reshape(C.b(n+(1:K*E.NVarM)),K,E.NVarM)*C.XXm; n = n+K*E.NVarM;
second = diag(L); f = zeros(E.NP,1); lower = zeros(1,K); lower(E.Dist == 3) = E.Triang; J = E.Johnson; m = n+E.NVarS;
place = zeros(1,K); size1 = zeros(1,K); place(E.Dist >= 5 & E.Dist <= 7) = C.b(m+E.NVarNLT+(1:J)); size1(E.Dist >= 5 & E.Dist <= 7) = exp(C.b(m+E.NVarNLT+J+(1:J)));
for k = 1:E.NVarNLT, C.XXa(:,E.NLTVariables(k),:) = arrayfun(@(x) transformed(x,C.b(m+k),E.NLTType),C.XXa(:,E.NLTVariables(k),:)); end
for k = 1:K
    if E.Dist(k) > 2 && ~any(E.Dist(k) == [6 7]), L(k,k) = 1; L(k,:) = L(k,:)/norm(L(k,:)); end
end
score = zeros(E.NP,K);
for p = 1:E.NP
    P = 0; if E.mCT, column = (p-1)*A*T+(1:A*T); else, column = p*ones(1,A*T); end
    for r = 1:E.NRep
        z = L*C.err(:,(p-1)*E.NRep+r)+shift(:,column); a = zeros(K,A*T);
        for k = 1:K
            for q = 1:A*T
                if q > 1 && ~E.mCT, a(k,q) = a(k,1); continue, end
                if any(E.Dist(k) == 5:7), a(k,q) = place(k)+size1(k)*johnson(E.Dist(k),z(k,q),first(k),second(k)); else, a(k,q) = coefficient(E.Dist(k),z(k,q),first(k),second(k),lower(k)); end
            end
        end
        own = a(:,1)';
        if E.mCT % the average over the completed tasks, in a task over the available alternatives
            own = zeros(0,K); for t = 1:T, rows = (t-1)*A+(1:A); rows = rows(~isnan(C.YY(rows,p))); if ~isempty(rows), own(end+1,:) = mean(a(:,rows),2)'; end, end %#ok<AGROW>
            own = mean(own,1);
        end
        if E.WTP_space > 0, a(1:end-E.WTP_space,:) = a(1:end-E.WTP_space,:).*a(E.WTP_matrix,:); end
        prob = 1;
        for t = 1:T
            rows = (t-1)*A+(1:A); rows = rows(~isnan(C.YY(rows,p))); if isempty(rows), continue, end
            v = sum(C.XXa(rows,:,p).*a(:,rows)',2); if E.NVarS, v = v.*exp(C.Xs((p-1)*A*T+rows',:)*C.b(n+(1:E.NVarS))); end
            prob = prob/sum(exp(v-v(C.YY(rows,p) == 1)));
        end
        P = P+prob/E.NRep; score(p,:) = score(p,:)+prob/E.NRep*own;
    end
    f(p) = -log(P); score(p,:) = score(p,:)/P;
end
end

function x = coefficient(d,z,a,b,lower)
u = normcdf(z); A = exp(a); B = exp(b);
switch d
    case {-1,0}, x = a+z; % the draws for -1 are zeros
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

function x = johnson(d,z,a,b)
switch d
    case 5, w = a+b^2*log(z+sqrt(z^2+1)); x = (exp(w)-exp(-w))/2;
    case 6, x = 1/(1+exp(-a-z));
    case 7, x = (exp(a+z)-exp(-a-z))/2;
end
end

function t = transformed(x,lambda,type)
if type == 1 % Box-Cox
    if lambda == 0, t = log(x); else, t = (x^lambda-1)/lambda; end
elseif x >= 0 % Yeo-Johnson
    if lambda == 0, t = log1p(x); else, t = ((1+x)^lambda-1)/lambda; end
elseif lambda == 2
    t = -log1p(-x);
else
    t = -((1-x)^(2-lambda)-1)/(2-lambda);
end
end

%% Estimation
function part_estimate()
[I,R,E,O] = choices(); weights = .5+mod((1:E.NP)',3)/2; weights = weights/mean(weights);
for v = {{[4 0 1],0},{[10 0 1],0},{[13 0 1],0},{[4 0 1],1}}
    E.Dist = v{1}{1}; E.FullCov = v{1}{2}; J = I; F = E; if E.FullCov == 0, J.W = weights; end
    F.HessEstFix = 3; F.NumGrad = 1; a = estimate([],J,R,F,O); F.NumGrad = 0; F.Drawskeep = 1; r = estimate([],J,R,F,O); F.HessEstFix = 5; h = estimate([],J,R,F,O);
    if E.FullCov == 0 % the estimates maximise the likelihood weighted with the weights given
        q = r.INPUT; g = zeros(1,numel(r.bhat));
        for k = 1:numel(g), e = zeros(numel(g),1); e(k) = 1e-5; g(k) = (weights'*LL_mxl(q.YY,q.XXa,q.XXm,q.Xs,r.err,r.EstimOpt,r.bhat+e)-weights'*LL_mxl(q.YY,q.XXa,q.XXm,q.Xs,r.err,r.EstimOpt,r.bhat-e))/2e-5; end
        assert(max(abs(g),[],'includenan') < 1e-2,'MXL with weights, Dist %s: the gradient of the weighted likelihood at the estimates is %s.',mat2str(E.Dist),mat2str(g,3));
    end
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
    assert(contains(text,'user-supplied gradient off') && r.EstimOpt.NumGrad == 1 && any(r.EstimOpt.HessEstFix == [3 5]) && contains(text,'central differences of the log-likelihood') == ~any(E.Dist == 2) && isfinite(r.LL),'MXL, Dist %s must use the numerical gradient and say so.',mat2str(E.Dist));
    fprintf('MXL_MIXED_PASS Dist %s: LL %.4f\n',mat2str(E.Dist),r.LL);
end
E.Dist = [4 0 1]; [r,text] = estimate([],I,R,E,O,5);
assert(~contains(text,'user-supplied gradient off') && r.EstimOpt.NumGrad == 0 && r.EstimOpt.HessEstFix == 5,'MXL, Dist [4 0 1] must keep the analytical gradient.');
end

%% Individual scores
function part_scores()
for d = [0:4 9:17]
    worst = 0; count = 0; other = 9+mod(d+(d > 8),9);
    for full = 0:1
        for wtp = 0:2
            for missing = 0:2
                for Dist = {[d 0 1],[0 d 1],[d d 1],[d 1 other]}
                    D = Dist{1}; if wtp == 2, D = [D(1) D]; end %#ok<AGROW>
                    if d == 3 && other ~= 3, D(D == other) = 2; end % no gradient is needed
                    C = likelihoodCase(D,full,wtp,missing,mod(count,2)); C.E.Triang = -.4*(1:sum(D == 3)); count = count+1;
                    worst = max(worst,checkScores(C,sprintf('Dist %s, FullCov %d, WTP_space %d, missing %d',mat2str(D),full,wtp,missing)));
                end
            end
        end
    end
    fprintf('MXL_SCORES_PASS Dist %d: %d cases, largest difference %.1e\n',d,count,worst);
end
worst = 0; count = 0; same = 0; % covariates of the means that vary between choice tasks and alternatives
for full = 0:1
    for wtp = 0:2
        for missing = 0:2
            for scale = 0:1
                for Dist = {[0 0 1],[1 0 1],[-1 1 0]}
                    for type = 0:2 % without and with transformed variables
                        D = Dist{1}; if wtp == 2, D = [D(1) D]; end %#ok<AGROW>
                        if type == 0, C = likelihoodCase(D,full,wtp,missing,scale); else, C = transformedCase(D,full,wtp,missing,scale,type,[1 2],[.7;1.6]); end
                        C.err(D == -1,:) = 0; name = sprintf('Dist %s, FullCov %d, WTP_space %d, missing %d, Xs %d, NLTType %d',mat2str(D),full,wtp,missing,scale,type);
                        V = taskCovariates(C); worst = max(worst,checkScores(V,[name ', Xm by task'])); count = count+1;
                        % covariates that are the same in all rows of a respondent: the same scores as with one value for each of them
                        V.XXm = randn(RandStream('mt19937ar','Seed',3),2,C.E.NP); P = V; P.E.mCT = 0; V.XXm = repelem(V.XXm,1,C.E.NAlt*C.E.NCT);
                        a = BayesScoresMXL(V.YY,V.XXa,V.XXm,V.Xs,V.err,V.E,V.b); p = BayesScoresMXL(P.YY,P.XXa,P.XXm,P.Xs,P.err,P.E,P.b); gap = max(abs(a-p),[],'all','includenan'); same = max(same,gap);
                        assert(gap < 1e-9,'%s: scores with constant Xm given by row differ by %.2g.',name,gap);
                    end
                end
            end
        end
    end
end
fprintf('MXL_SCORES_TASK_COVARIATES_PASS %d cases, largest difference %.1e, with constant covariates %.1e\n',count,worst,same);
for alternative = 0:1 % through MXL, with incomplete data
    [I,R,E,O] = choices([0 0 1],1); R = rmfield(R,'MNL'); s = RandStream('mt19937ar','Seed',9); E.Dist = [0 0 1]; E.Scores = 1; E.NVarM = 1; E.NamesM = {'m1'};
    if alternative, I.Xm = randn(s,numel(I.Y),1); else, I.Xm = repelem(randn(s,E.NP*E.NCT,1),E.NAlt,1); end
    r = estimate([],I,R,E,O,5); assert(isequal(size(r.Scores),[E.NP 3]) && all(isfinite(r.Scores),'all') && all(r.Scores(:,3) > 0),'MXL, Xm by task or alternative: Results.Scores.');
    M = reshape(I.Xm,E.NAlt*E.NCT,E.NP); M(isnan(reshape(I.Y,size(M)))) = NaN; m = mean(mean(reshape(M,E.NAlt,E.NCT,E.NP),1,'omitnan'),2,'omitnan'); m = m(:);
    fit = r.bhat(1:2)'+m*r.bhat(7:8)'; gap = abs(mean(r.Scores(:,1:2)-fit,1)); % close to the average of the fitted means
    assert(all(gap < .15),'MXL, Xm by task or alternative: the average scores differ from the average coefficients by %s.',mat2str(gap,2));
end
[I,R,E,O] = choices(); E.Scores = 1; E.Triang = -1;
for D = {[3 0 1],[3 3 1],[4 0 1]}
    E.Dist = D{1}; r = estimate([],I,R,E,O,5); n = exp(r.bhat(6)^2/2+r.bhat(3)); % mean of the lognormal coefficient
    assert(isequal(size(r.Scores),[E.NP 3]) && all(isfinite(r.Scores),'all') && all(r.Scores(:,3) > 0) && abs(mean(r.Scores(:,3))/n-1) < .3,'MXL, Dist %s: Results.Scores.',mat2str(E.Dist));
end
end

function gap = checkScores(C,name)
[~,expected] = directLL(C); gap = max(abs(BayesScoresMXL(C.YY,C.XXa,C.XXm,C.Xs,C.err,C.E,C.b)-expected)./max(1,abs(expected)),[],'all','includenan');
assert(gap < 1e-9,'%s: individual scores differ from the direct computation by %.2g.',name,gap);
end

%% Transformed variables
function part_nlt()
worst = [0 0]; count = 0;
for type = 1:2
    for full = 0:1
        for wtp = 0:2
            for missing = 0:2
                for scale = 0:1
                    for Dist = {[0 0 1],[0 1 0],[4 0 1]}
                        for last = 1:2 % one transformed variable, or two (Yeo-Johnson: with the last one, a cost in WTP space)
                            D = Dist{1}; if wtp == 2, D = [D(1) D]; end %#ok<AGROW>
                            vars = 1; if last == 2, vars = [1 2]; if type == 2, vars = [1 numel(D)]; end, end
                            C = transformedCase(D,full,wtp,missing,scale,type,vars,[.7;1.6]);
                            name = sprintf('NLTType %d, variables %s, Dist %s, FullCov %d, WTP_space %d, missing %d, Xs %d',type,mat2str(vars),mat2str(D),full,wtp,missing,scale);
                            worst = max(worst,checkCase(C,name)); count = count+1;
                            if D(1) < 4, worst = max(worst,checkCase(taskCovariates(C),[name ', Xm by task'])); count = count+1; end
                        end
                    end
                end
            end
        end
    end
    for lambda = [0 2 0;1.3 0 2] % parameters with a separate formula
        for missing = 0:2:2
            C = transformedCase([0 0 1],0,0,missing,1,type,[1 2],lambda); C.step = 1e-4;
            worst = max(worst,checkCase(C,sprintf('NLTType %d, parameters %s, missing %d',type,mat2str(lambda),missing))); count = count+1;
        end
    end
end
fprintf('MXL_NLT_PASS %d cases, largest difference of the likelihood %.1e and of the gradient %.1e\n',count,worst);
for missing = 0:1
    [I,R,E,O] = choices([0 0 1],missing,.8); R = rmfield(R,'MNL'); E.Dist = [0 0 1]; E.NLTVariables = [1;2]; E.NLTType = 2;
    E.HessEstFix = 3; E.NumGrad = 1; a = estimate([],I,R,E,O); E.HessEstFix = 5; E.NumGrad = 0; r = estimate([],I,R,E,O); gap = max(abs(r.std./a.std-1));
    assert(r.exitf > 0 && abs(r.LL-a.LL) < 1e-4 && gap < 1e-2,'MXL, transformed variables with Xs, missing %d: LL %.6f (exit %d), with the numerical gradient %.6f; SE differ by %.2g.',missing,r.LL,r.exitf,a.LL,gap);
    fprintf('MXL_NLT_ESTIMATION_PASS missing %d: LL %.4f, difference from the numerical gradient %.1e, SE %.1e\n',missing,r.LL,r.LL-a.LL,gap);
end
[I,R,E,O] = choices([0 0 1]); R = rmfield(R,'MNL'); s = RandStream('mt19937ar','Seed',9); E.Dist = [0 0 1]; E.NLTVariables = [1;2]; E.NLTType = 2;
J = I; J.Xm = repelem(randn(s,E.NP,2),E.NCT*E.NAlt,1); E.NVarM = 2; E.NamesM = {'m1';'m2'}; E.FullCov = 1; r = estimate([],J,R,E,O,3);
assert(isequal(r.DetailsNLT(:,[1 3]),[r.bhat(end-1:end),r.std(end-1:end)]),'MXL, FullCov 1 with Xm: reported transformation parameters %s instead of %s.',mat2str(r.DetailsNLT(:,1)',4),mat2str(r.bhat(end-1:end)',4));
J.Xm = repelem(randn(s,E.NP*E.NCT,1),E.NAlt,1); E.NVarM = 1; E.NamesM = {'m1'}; E.NLTVariables = 1; E.FullCov = 0;
E.HessEstFix = 3; E.NumGrad = 1; a = estimate([],J,R,E,O); E.HessEstFix = 5; E.NumGrad = 0; r = estimate([],J,R,E,O); gap = max(abs(r.std./a.std-1));
assert(r.exitf > 0 && abs(r.LL-a.LL) < 1e-4 && gap < 1e-2,'MXL, transformed variable with Xm by task: LL %.6f (exit %d), with the numerical gradient %.6f; SE differ by %.2g.',r.LL,r.exitf,a.LL,gap);
fprintf('MXL_NLT_TASK_COVARIATES_PASS LL %.4f, difference from the numerical gradient %.1e, SE %.1e\n',r.LL,r.LL-a.LL,gap);
end

function C = taskCovariates(C)
% Two covariates of the means, the first one different in every choice task and the second in every alternative.
E = C.E; K = E.NVarA; rows = E.NAlt*E.NCT*E.NP; s = RandStream('mt19937ar','Seed',2);
C.XXm = [repelem(randn(s,1,rows/E.NAlt),E.NAlt);randn(s,1,rows)]; C.E.NVarM = 2; C.E.mCT = 1;
n = 2*K+E.FullCov*K*(K-1)/2; C.b = [C.b(1:n);.15*cos(1:2*K)';C.b(n+1:end)];
end

function C = transformedCase(Dist,full,wtp,missing,scale,type,vars,lambda)
C = likelihoodCase(Dist,full,wtp,missing,scale); if type == 1, C.XXa(:,vars,:) = abs(C.XXa(:,vars,:))+.1; end
C.E.NVarNLT = numel(vars); C.E.NLTVariables = vars(:); C.E.NLTType = type; C.b = [C.b;lambda(1:numel(vars))];
end

%% Sinh-arcsinh and Johnson
function part_johnson()
for d = 5:7
    worst = [0 0]; count = 0;
    for full = 0:1
        for wtp = 0:2
            for missing = 0:2
                for Dist = {[d 0 1],[0 d 1],[d d 1],[1 0 d],[d 5+mod(d-4,3) 1],[5+mod(d-4,3) d 5+mod(d-3,3)]} % the last two with different ones
                    D = Dist{1}; if wtp == 2, D = [D(1) D]; end %#ok<AGROW>
                    C = likelihoodCase(D,full,wtp,missing,mod(count,2)); m = sum(D >= 5); C.E.Johnson = m; C.b = [C.b;.2+.1*(1:m)';-.5-.1*(1:m)'];
                    name = sprintf('Dist %s, FullCov %d, WTP_space %d, missing %d',mat2str(D),full,wtp,missing); worst = max(worst,checkCase(C,name,false));
                    worst(2) = max(worst(2),checkScores(C,name)); count = count+1;
                end
            end
        end
    end
    fprintf('MXL_JOHNSON_PASS Dist %d: %d cases, largest difference of the likelihood %.1e and of the scores %.1e\n',d,count,worst);
end
[I,R,E,O] = choices([5 0 1],0,0,400); E.HessEstFix = 3; K = 3; m = R.MNL.bhat;
E.Dist = [5 5 1]; r = estimate([],I,R,E,O,0); assert(isequal(r.bhat([1 2 K+(1:2)]),[0;0;1;1]) && isequal(r.bhat(2*K+(1:4)),[m(1:2);log(max(1,abs(m(1:2))))]),'Sinh-arcsinh: starting values of two coefficients.');
for D = {[6 6 1],[7 7 1],[7 1 6]}
    E.Dist = D{1}; r = estimate([],I,R,E,O,0); k = find(E.Dist >= 5); b = max(1,abs(m)); b(E.Dist == 1) = [];
    assert(isequal(r.bhat([k K+k]),[0;0;1;1]) && isequal(r.bhat(2*K+(1:4)),[m(k);log(b)]),'Dist %s: starting values %s.',mat2str(E.Dist),mat2str(r.bhat',3));
end
E.Dist = [5 0 1]; E.FullCov = 1; r = estimate([],I,R,E,O,0); assert(isequal(r.bhat([1 K+1 end-1 end]),[0;1;m(1);0]) && abs(r.DetailsV(1,1)-1) < 1e-12,'Sinh-arcsinh: starting values with FullCov = 1.');
E.FullCov = 0; r = estimate([],I,R,E,O); index = [1 K+1 2*K+1 2*K+2]; truth = [.6;1.2;.5;log(.6)];
assert(r.exitf > 0 && all(r.std(index) < .5) && all(abs(r.bhat(index).*[1;sign(r.bhat(K+1));1;1]-truth)./r.std(index) < 3),'Sinh-arcsinh: estimates %s instead of %s (exit %d).',mat2str(r.bhat(index)',3),mat2str(truth',3),r.exitf);
assert(max(abs(r.DetailsV(1,[1 3])-[r.bhat(K+1)^2,2*abs(r.bhat(K+1))*r.std(K+1)])) < 1e-12 && max(abs(r.ResultsJ(1,[1 5])-[r.bhat(2*K+1),exp(r.bhat(2*K+2))])) < 1e-12,'Sinh-arcsinh: reported parameters.');
fprintf('MXL_SINH_ESTIMATION_PASS LL %.4f: asymmetry %.3f (%.3f), b %.3f (%.3f), location %.3f (%.3f), log scale %.3f (%.3f), true %s\n',r.LL,[r.bhat(index),r.std(index)]',mat2str(truth',3));
end

%% Common
function [I,R,E,O] = choices(Dist,missing,scale,N)
% Simulated choices: Weibull (or, with Dist, normal or sinh-arcsinh), normal and lognormal coefficients. Optional:
% missing tasks and alternatives, scale exp(scale*Xs) that differs between respondents.
if nargin < 1, Dist = [4 0 1]; end
if nargin < 2, missing = 0; end
if nargin < 3, scale = 0; end
if nargin < 4, N = 100; end
s = RandStream('mt19937ar','Seed',3); T = 8; A = 3; X = randn(s,A,T,N,3); X(:,:,:,3) = -abs(X(:,:,:,3)); Y = zeros(A,T,N); Xs = randn(RandStream('mt19937ar','Seed',5),N,1);
for n = 1:N
    switch Dist(1)
        case 4, first = wblinv(rand(s),1.2,1.5);
        case 5, first = .5+.6*sinh(.6+1.2^2*asinh(randn(s)));
        case 0, first = 1+.5*randn(s);
    end
    a = [first;.6+.6*randn(s);exp(.3*randn(s))]*exp(scale*Xs(n));
    [~,c] = max(reshape(reshape(X(:,:,n,:),A*T,3)*a,A,T)-log(-log(rand(s,A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],3)); if scale ~= 0, I.Xs = repelem(Xs,A*T,1); end
if missing % every fifth choice task and one alternative, not the chosen one, of every seventh
    drop = false(A,T,N); drop(:,1:5:end) = true; for t = 3:7:T*N, drop(find(Y(:,t) == 0,1),t) = true; end
    I.MissingInd = double(drop(:));
end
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

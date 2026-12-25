function test_gwmnl(parts)
% GWMNL, the geographically weighted MNL: one MNL for each location, in which the
% respondents are weighted by a kernel of their distance to that location.
% Data: 40 locations on the unit square with 5 respondents each; the first coefficient
% rises from west to east, the second falls from south to north, the third is constant.
% 'local'   The local estimates and their standard errors equal an independent weighted
%           MNL (wmnl, Newton-Raphson): the clustered sandwich with Clustered = 1, the
%           inverse Hessian with Clustered = 0, for the three normalisations of the
%           weights (WeightSum), which do not change the estimates.
% 'pattern' The local estimates follow the true surface.
% 'search'  BandSearch = 1 returns a bandwidth inside its bounds whose criterion is the
%           AIC of the model estimated with it; bootstrap standard errors (BStrap = 1)
%           repeat with the same state of rng and are close to the sandwich.
% 'options' Cases that stopped the model: one attribute, WTP-space with one non-monetary
%           attribute, the options of fmincon (EstimOpt.ConstVarActive = 1). With
%           additional weights (INPUT.Crds2) the bootstrap estimated the local model of
%           another respondent of the same place. Missing choice tasks and BandType 2 or 3
%           with Crds2 are errors with an identifier; INPUT.W is reported as not used. INPUT.Crds2
%           with a wrong number of rows was left out, now it is an error as for INPUT.Crds.
% 'wtp'     WTP-space is the same model with other parameters: the standard errors are those
%           of the delta method and AIC, effective number of parameters and bandwidth are
%           those of preference space. With HessEstFix = 1 the information matrix of
%           preference space stood for that of WTP-space (standard errors off by a factor
%           of up to two), with HessEstFix = 0 the AIC was wrong.
% 'start'   WTP-space with four respondents who live apart from the others and do not care about the
%           cost: the cost coefficient of their local models is close to zero, their WTP without
%           meaning. Every local model started from the estimates of the previous place, so all
%           models, 57 points of the weighted log-likelihood at most, stopped below their maximum
%           with a positive exit flag; so did those of the bandwidth search and of the bootstrap.
%           Weighted log-likelihood, estimates, AIC, criterion of the search and bootstrap
%           replicates are those of preference space.
% 'alone'   Clustered = 1 and respondents who live apart from everybody else: their standard errors
%           were practically zero (the score of a respondent who carries the whole local model is
%           zero at its maximum). With fewer effective respondents than parameters + 1 there are
%           none and a warning; the other local models and Clustered = 0 do not change.
% 'missing' Alternatives that are missing in some choice tasks: estimates, standard errors
%           and AIC against the weighted MNL (only the estimates were right, with
%           NumGrad = 1; with the analytical gradient the model stopped).
% 'hessian' HessEstFix = 0 with a numerical gradient (standard errors were wrong) or with
%           L-BFGS (the model stopped): replaced by HessEstFix = 1. The trust-region algorithm:
%           with the user-supplied Hessian the standard errors were up to 3.7 times too large
%           (outer product of the weighted scores on both sides of the sandwich), without it the
%           model stopped with Clustered = 0 (sparse Hessian).
if nargin < 1, parts = {'local','pattern','search','options','wtp','start','alone','missing','hessian'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Local estimates and standard errors
function part_local()
[I,R,E,O] = choices(struct); E.BandVal = .25; N = E.NP;
W = exp(-.5*(squareform(pdist(I.Crds))/E.BandVal).^2); % Gaussian kernel, BandType = 1
for clustered = [1 0]
    for ws = 1:3
        E.Clustered = clustered; E.WeightSum = ws; r = estimate(I,R,E,O); gapB = 0; gapSE = 0;
        assert(isequal(r.Weights,W) && all(r.exitf > 0),'GWMNL: kernel weights or exit flags.');
        for n = [1 36 111 196] % a respondent of four locations
            w = W(:,n); if ws == 2, w = w/sum(w); elseif ws == 3, w = w/sum(w)*N; end
            [b,H,S] = wmnl(I,E,w,R.MNL.bhat(:)); V = inv(H);
            if clustered, G = S.*w; V = V*(G'*G)*V; end %#ok<MINV>
            gapB = max(gapB,max(abs(r.bhat(:,n)-b))); gapSE = max(gapSE,max(abs(r.std(:,n)./sqrt(diag(V))-1)));
        end
        assert(gapB < 1e-4 && gapSE < 1e-3,'GWMNL, Clustered %d, WeightSum %d: estimates differ by %.2g, standard errors by %.2g from the weighted MNL.',clustered,ws,gapB,gapSE);
        fprintf('GWMNL_LOCAL_PASS Clustered %d, WeightSum %d: estimates within %.1e, standard errors within %.1e\n',clustered,ws,gapB,gapSE);
    end
end
end

%% Recovery of the surface
function part_pattern()
[I,R,E,O,truth] = choices(struct); E.BandVal = .25;
r = estimate(I,R,E,O); c = zeros(1,2);
for k = 1:2, x = corrcoef(r.bhat(k,:)',truth(:,k)); c(k) = x(1,2); end
flat = max(abs(r.bhat(3,:)-.6));
assert(all(c > .85) && flat < .15,'GWMNL: correlation of the local estimates with the truth %s, largest error of the constant coefficient %.3f.',mat2str(c,3),flat);
fprintf('GWMNL_PATTERN_PASS correlation with the true surface %s; constant coefficient within %.3f; MNL %s\n',mat2str(c,3),flat,mat2str(R.MNL.bhat(:)',3));
end

%% Bandwidth search and bootstrap
function part_search()
[I,R,E,O] = choices(struct); E.BandSearch = 1; E.BandLower = .05; E.BandUpper = 1.5;
r = estimate(I,R,E,O);
assert(r.BandVal > E.BandLower && r.BandVal < E.BandUpper && r.exitfCV == 1 && abs(r.CV-r.AIC) < 1e-8,'GWMNL: bandwidth %.4f, criterion %.8f, AIC %.8f.',r.BandVal,r.CV,r.AIC);
E.BandSearch = 0; a = zeros(1,3); k = 0;
for band = r.BandVal*[.6 1 1.6], k = k+1; E.BandVal = band; x = estimate(I,R,E,O); a(k) = x.AIC; end
assert(abs(a(2)-r.AIC) < 1e-8 && a(2) < min(a([1 3])),'GWMNL: AIC %s at 0.6, 1 and 1.6 times the bandwidth found.',mat2str(a,7));
fprintf('GWMNL_SEARCH_PASS bandwidth %.4f, AIC %.6f (%.6f and %.6f at 0.6 and 1.6 times that bandwidth)\n',r.BandVal,a(2),a(1),a(3));
E.BandVal = .25; s = estimate(I,R,E,O); E.BStrap = 1; E.NBStrap = 25;
rng(1); a = estimate(I,R,E,O); rng(1); b = estimate(I,R,E,O); ratio = median(a.std(:)./s.std(:));
assert(isequal(a.std,b.std) && isequal(a.bhat,b.bhat) && max(abs(a.bhat-s.bhat),[],'all') < 1e-4 && ratio > .7 && ratio < 1.4,'GWMNL: bootstrap standard errors (median ratio to the sandwich %.3f).',ratio);
fprintf('GWMNL_BOOTSTRAP_PASS 25 replications: median ratio to the clustered sandwich %.3f\n',ratio);
end

%% Options that stopped the model
function part_options()
[I,R,E,O] = choices(struct('K',1)); E.BandVal = .25; n = 36;
r = estimate(I,R,E,O); w = r.Weights(:,n); [b,H,S] = wmnl(I,E,w,R.MNL.bhat(:)); G = S.*w; se = sqrt(G'*G)/H;
assert(isequal(size(r.bhat),[1 E.NP]) && abs(r.bhat(n)-b) < 1e-4 && abs(r.std(n)/se-1) < 1e-3,'GWMNL with one attribute.');
E.BStrap = 1; E.NBStrap = 5; rng(2); r = estimate(I,R,E,O);
assert(all(r.std(:) > 0) && all(isfinite(r.std(:))),'GWMNL with one attribute: bootstrap standard errors.');
fprintf('GWMNL_OPTIONS_PASS one attribute: %.4f (%.4f) at respondent %d\n',b,se,n);
[I,R,E,O] = choices(struct('K',2)); E.BandVal = .25;
p = estimate(I,R,E,O); E.WTP_space = 1; r = estimate(I,R,E,O);
gap = max(abs(r.bhat(1,:)-p.bhat(1,:)./p.bhat(2,:)));
assert(gap < 1e-3 && max(abs(r.bhat(2,:)-p.bhat(2,:))) < 1e-3,'GWMNL in WTP-space with one non-monetary attribute: WTP differs by %.2g from the ratio of the coefficients.',gap);
fprintf('GWMNL_OPTIONS_PASS WTP-space with two attributes: within %.1e of the ratio of the coefficients\n',gap);
[I,R,E,O] = choices(struct); E.BandVal = .25; s = estimate(I,R,E,O);
[J,Rc,Ec,Oc] = choices(struct('constrained',1)); Ec.BandVal = .25; r = estimate(J,Rc,Ec,Oc);
assert(isa(Oc,'optim.options.Fmincon') && max(abs(r.bhat-s.bhat),[],'all') < 1e-4,'GWMNL with the options of fmincon (ConstVarActive = 1).');
fprintf('GWMNL_OPTIONS_PASS options of fmincon: the same local estimates\n');
rng(3); I.Crds2 = rand(E.NP,1); E.BandVal2 = .5; % differs between the respondents of a location
r = estimate(I,R,E,O); E.BStrap = 1; E.NBStrap = 2; b = estimate(I,R,E,O); gap = max(abs(r.bhat-b.bhat),[],'all');
assert(r.NoReg == E.NP && gap < 1e-4,'GWMNL with Crds2: the estimates of the bootstrap branch differ by %.2g from those without bootstrap.',gap);
E.BStrap = 0; E.BandType = 2;
assert(strcmp(failure(I,R,E,O),'GWMNL:BandType'),'GWMNL: BandType 2 with Crds2 must be the error GWMNL:BandType.');
E.BandType = 1; J = I; J.Crds2 = kron(I.Crds2,ones(E.NCT*E.NAlt,1)); [id,text] = failure(J,R,E,O);
assert(strcmp(id,'GWMNL:Crds2') && contains(text,'200 rows') && contains(text,'3600 x 1'),'GWMNL: Crds2 with a row for each alternative must be the error GWMNL:Crds2, it was "%s".',text);
J = I; J.Crds = I.Crds'; [id,text] = failure(J,R,E,O);
assert(strcmp(id,'GWMNL:Crds') && contains(text,'200 x 2') && contains(text,'2 x 200'),'GWMNL: transposed Crds must be the error GWMNL:Crds, it was "%s".',text);
fprintf('GWMNL_OPTIONS_PASS additional weights (Crds2): bootstrap branch within %.1e; BandType 2 refused\n',gap);
[I,R,E,O] = choices(struct('missing',1)); E.BandVal = .25;
assert(strcmp(failure(I,R,E,O),'GWMNL:MissingData'),'GWMNL: missing choice tasks must be the error GWMNL:MissingData.');
[I,R,E,O] = choices(struct('weights',1)); E.BandVal = .25; [r,text] = estimate(I,R,E,O);
assert(contains(text,'INPUT.W') && max(abs(r.bhat-s.bhat),[],'all') < 1e-4,'GWMNL: INPUT.W is not used and the output must say so.'); % only the MNL starting values differ
fprintf('GWMNL_OPTIONS_PASS missing data refused; INPUT.W reported as not used\n');
end

%% WTP-space
function part_wtp()
[I,R,E,O] = choices(struct); E.BandVal = .25; O.OptimalityTolerance = 1e-9; O.StepTolerance = 1e-9; O.FunctionTolerance = 1e-11;
for v = {{1,1},{1,0},{0,1}} % HessEstFix, Clustered
    [E.HessEstFix,E.Clustered] = v{1}{:}; E.WTP_space = 0; p = estimate(I,R,E,O); E.WTP_space = 1; r = estimate(I,R,E,O); gap = 0;
    for n = 1:5:E.NP
        b = p.bhat(:,n); J = [1/b(3) 0 -b(1)/b(3)^2;0 1/b(3) -b(2)/b(3)^2;0 0 1]; % derivatives of [b1/b3;b2/b3;b3]
        gap = max(gap,max(abs(r.std(:,n)./sqrt(diag(J*p.ihess(:,:,n)*J'))-1)));
    end
    assert(max(abs(r.bhat-[p.bhat(1:2,:)./p.bhat(3,:);p.bhat(3,:)]),[],'all') < 1e-5 && gap < 1e-3,'GWMNL in WTP-space, HessEstFix %d, Clustered %d: standard errors differ by %.2g from the delta method.',E.HessEstFix,E.Clustered,gap);
    assert(abs(r.AIC-p.AIC) < 1e-6 && max(abs(r.Htrace-p.Htrace)) < 1e-4,'GWMNL in WTP-space, HessEstFix %d, Clustered %d: AIC %.6f, in preference space %.6f.',E.HessEstFix,E.Clustered,r.AIC,p.AIC);
    F = r.EstimOpt; F.b0 = r.bhat(:,1); criterion = BandSearch(I.Y,I.Xa,I.Crds,r.Crds,r.CrdsMat,r.NoReg,F,r.OptimOpt,E.BandVal); % what BandSearch = 1 minimises
    assert(abs(criterion-p.AIC) < 1e-5,'GWMNL in WTP-space, HessEstFix %d, Clustered %d: criterion of the bandwidth search %.6f, AIC %.6f.',E.HessEstFix,E.Clustered,criterion,p.AIC);
    fprintf('GWMNL_WTP_PASS HessEstFix %d, Clustered %d: standard errors within %.1e of the delta method, AIC %.6f in both spaces\n',E.HessEstFix,E.Clustered,gap,r.AIC);
end
end

%% Starting values of the local models in WTP-space
function part_start()
[I,R,E,O] = choices(struct('apart',1)); E.BandVal = .25; E.HessEstFix = 1; near = abs(I.Crds(:,1)) < 2; ratio = @(b) [b(1:2,near)./b(3,near);b(3,near)];
p = estimate(I,R,E,O); E.WTP_space = 1; r = estimate(I,R,E,O); b = ratio(p.bhat);
gap = max(p.LL3-r.LL3); far = max(abs(r.bhat(:,near)-b)./max(1,abs(b)),[],'all');
assert(sum(~near) == 4 && any(p.bhat(3,~near) < 0) && all(b(3,:) > .1),'GWMNL: the cost coefficients of the respondents who live apart are %s.',mat2str(p.bhat(3,~near),2));
assert(gap < 1e-3 && far < 1e-2 && all(r.exitf > 0),'GWMNL in WTP-space with places where the cost has no effect: weighted log-likelihood of a local model %.4f below that in preference space, relative difference of the estimates %.2g.',gap,far);
F = r.EstimOpt; F.b0 = R.MNL.bhat(:); criterion = BandSearch(I.Y,I.Xa,I.Crds,r.Crds,r.CrdsMat,r.NoReg,F,r.OptimOpt,E.BandVal);
assert(abs(r.AIC-p.AIC) < 1e-5 && abs(criterion-p.AIC) < 1e-5,'GWMNL in WTP-space: AIC %.6f, criterion of the bandwidth search %.6f, AIC in preference space %.6f.',r.AIC,criterion,p.AIC);
E.BStrap = 1; E.NBStrap = 2; rng(4); r = estimate(I,R,E,O); E.WTP_space = 0; rng(4); p = estimate(I,R,E,O); farBS = 0;
for j = 1:E.NBStrap, b = ratio(p.bhatBS(:,:,j)); farBS = max(farBS,max(abs(r.bhatBS(:,near,j)-b)./max(1,abs(b)),[],'all')); end
assert(isequal(r.Samples,p.Samples) && farBS < 1e-2,'GWMNL in WTP-space: relative difference of the bootstrap replicates from those in preference space %.2g.',farBS);
fprintf('GWMNL_START_PASS log-likelihood within %.1e, estimates within %.1e, bootstrap replicates within %.1e of preference space\n',gap,far,farBS);
end

%% Clustered standard errors with too few respondents
function part_alone()
[I,R,E,O] = choices(struct); E.BandVal = .25; E.HessEstFix = 1; a = estimate(I,R,E,O);
I.Crds(1:4,:) = repmat([-5 0],4,1); I.Crds(5,:) = [-9 0]; I.Crds(6,:) = [9 0]; I.Crds(7,:) = [9.2 0]; % four respondents at one place, one alone, two close to each other
[r,text] = estimate(I,R,E,O); W = r.Weights; n = sum(W).^2./sum(W.^2); few = n < 4; E.Clustered = 0; [q,other] = estimate(I,R,E,O);
assert(isequal(find(few),5:7) && all(abs(n(1:4)-4) < 1e-6),'GWMNL: effective numbers of respondents %s.',mat2str(n(1:7),4));
assert(all(isnan(r.std(:,few)),'all') && all(isnan(r.ihess(:,:,few)),'all') && contains(text,'No standard errors for 3 of'),'GWMNL: respondents without neighbours must have no clustered standard errors, they have %s.',mat2str(r.std(:,few),2));
gap = 0;
for m = [1 8 36 196]
    [~,H,S] = wmnl(I,E,W(:,m),R.MNL.bhat(:)); G = S.*W(:,m); gap = max(gap,max(abs(r.std(:,m)./sqrt(diag(H\(G'*G)/H))-1)));
end
assert(all(r.std(:,~few) > 1e-3,'all') && gap < 1e-3 && isequal(r.bhat,q.bhat) && isfinite(r.AIC),'GWMNL: the standard errors of the other local models differ from the clustered sandwich by %.2g.',gap);
assert(~contains(other,'No standard errors') && all(isfinite(a.std),'all'),'GWMNL: no warning with Clustered = 0.');
fprintf('GWMNL_ALONE_PASS effective respondents %s: no standard errors; the others within %.1e of the sandwich\n',mat2str(n(5:7),3),gap);
end

%% Missing alternatives
function part_missing()
[I,R,E,O] = choices(struct('absent',1)); E.BandVal = .25;
for v = {{0,1,1},{0,0,0},{1,1,1}} % NumGrad, HessEstFix, Clustered
    [E.NumGrad,E.HessEstFix,E.Clustered] = v{1}{:}; r = estimate(I,R,E,O); gapB = 0; gapSE = 0; K = 0; LL = 0;
    for n = 1:5:E.NP % one respondent of each location
        w = r.Weights(:,n); [b,H,S] = wmnl(I,E,w,R.MNL.bhat(:)); V = inv(H); if E.Clustered, G = S.*w; V = V*(G'*G)*V; end %#ok<MINV>
        gapB = max(gapB,max(abs(r.bhat(:,n)-b))); gapSE = max(gapSE,max(abs(r.std(:,n)./sqrt(diag(V))-1)));
        [~,h,~,l] = wmnl(I,E,double((1:E.NP)' >= n & (1:E.NP)' < n+5),b,0); K = K+trace(V*h); LL = LL+l; % information and log-likelihood of the respondents of the location, their kernel weight is 1
    end
    N = E.NCT*E.NP; AIC = -2*LL/N+(2*K+1)/(N-K-2);
    assert(any(isnan(I.Y)) && gapB < 1e-4 && gapSE < 1e-3 && abs(r.AIC-AIC) < 1e-5,'GWMNL with missing alternatives, NumGrad %d, HessEstFix %d, Clustered %d: estimates differ by %.2g, standard errors by %.2g from the weighted MNL, AIC %.6f and %.6f.',E.NumGrad,E.HessEstFix,E.Clustered,gapB,gapSE,r.AIC,AIC);
    fprintf('GWMNL_MISSING_PASS NumGrad %d, HessEstFix %d, Clustered %d: estimates within %.1e, standard errors within %.1e, AIC %.6f\n',E.NumGrad,E.HessEstFix,E.Clustered,gapB,gapSE,AIC);
end
end

%% Hessian retained from the optimization
function part_hessian()
[I,R,E,O] = choices(struct); E.BandVal = .25; E.HessEstFix = 1; a = estimate(I,R,E,O); E.HessEstFix = 0;
for name = {'a numerical gradient','L-BFGS'}
    F = E; P = O; if strcmp(name{1},'L-BFGS'), P.HessianApproximation = 'lbfgs'; else, F.NumGrad = 1; end
    [r,text] = estimate(I,R,F,P); gap = max(abs(r.std(:)./a.std(:)-1));
    assert(contains(text,'HessEstFix from 0 to 1') && gap < 1e-4 && abs(r.AIC-a.AIC) < 1e-6,'GWMNL with %s and HessEstFix = 0: standard errors differ by %.2g from those of HessEstFix = 1, AIC %.6f and %.6f.',name{1},gap,r.AIC,a.AIC);
    fprintf('GWMNL_HESSIAN_PASS %s: HessEstFix = 0 becomes 1, standard errors within %.1e\n',name{1},gap);
end
O.OptimalityTolerance = 1e-9; O.StepTolerance = 1e-9; O.FunctionTolerance = 1e-12;
for v = {[1 1],[1 2],[0 1]} % Clustered, WeightSum
    clustered = v{1}(1); ws = v{1}(2); E.Clustered = clustered; E.WeightSum = ws; E.HessEstFix = 1; a = estimate(I,R,E,O); E.HessEstFix = 0; gap = 0;
    for supplied = {'off','user-supplied'}
        P = O; P.Algorithm = 'trust-region'; P.Hessian = supplied{1}; [r,text] = estimate(I,R,E,P); d = max(abs(r.std(:)./a.std(:)-1)); gap = max(gap,d);
        assert(max(abs(r.bhat(:)-a.bhat(:))) < 1e-4 && d < 1e-3 && abs(r.AIC-a.AIC) < 1e-5 && contains(text,'HessEstFix from 0 to 1') == strcmp(supplied{1},'user-supplied'), ...
            'GWMNL, trust-region, Hessian %s, Clustered %d, WeightSum %d: standard errors differ by %.2g from those of quasi-newton, AIC %.6f and %.6f.',supplied{1},clustered,ws,d,r.AIC,a.AIC);
    end
    fprintf('GWMNL_HESSIAN_PASS trust-region, Clustered %d, WeightSum %d: standard errors within %.1e of quasi-newton\n',clustered,ws,gap);
end
end

%% Common
function [b,H,S,LL] = wmnl(I,E,w,b,maxIter)
% Weighted MNL by Newton-Raphson: maximises sum_n w(n)*logL_n(b). H is the Hessian of minus
% that sum at the maximum, S the N x K scores of the respondents (not weighted), LL the sum.
% Alternatives with NaN in Y are not available. maxIter = 0: H, S and LL at the given b.
if nargin < 5, maxIter = 50; end
A = E.NAlt; T = E.NCT; N = E.NP; K = size(I.Xa,2); X = permute(reshape(I.Xa,A,T*N,K),[1 3 2]); y = reshape(I.Y,A,T*N); wt = kron(w(:),ones(T,1));
for it = 0:maxIter
    g = zeros(K,1); H = zeros(K); s = zeros(T*N,K); LL = 0;
    for t = 1:T*N
        ok = ~isnan(y(:,t)); x = X(ok,:,t); p = exp(x*b); p = p/sum(p); s(t,:) = (x'*(y(ok,t)-p))';
        g = g+wt(t)*s(t,:)'; H = H+wt(t)*(x'*(diag(p)-p*p')*x); LL = LL+wt(t)*log(p(y(ok,t) == 1));
    end
    if maxIter == 0 || max(abs(H\g)) < 1e-11, break, end
    b = b+H\g;
end
S = reshape(sum(reshape(s,T,N,K),1),N,K);
end

function [id,text] = failure(I,R,E,O) %#ok<INUSD>
try, evalc('GWMNL(I,R,E,O)'); id = ''; text = 'no error'; catch problem, id = problem.identifier; text = problem.message; end
end

function [I,R,E,O,B] = choices(opt)
% Simulated choices at 40 locations. Options: K attributes (3; the last is -cost),
% constrained = 1 (EstimOpt.ConstVarActive = 1 before DataCleanDCE), missing = 1 (choice
% tasks), absent = 1 (the last alternative in some choice tasks), weights = 1, apart = 1 (four
% respondents live far from the others, their cost coefficient is zero).
d = struct('K',3,'constrained',0,'missing',0,'weights',0,'absent',0,'apart',0);
for k = fieldnames(d)', if ~isfield(opt,k{1}), opt.(k{1}) = d.(k{1}); end, end
rng(11,'twister'); L = 40; per = 5; N = L*per; T = 6; A = 3; K = 3;
Crds = kron(rand(L,2),ones(per,1)); B = [.4+1.6*Crds(:,1),1-1.2*(Crds(:,2)-.5),.6*ones(N,1)];
if opt.apart, Crds([1 17 33 49],1) = [-8;12;-12;20]; B([1 17 33 49],3) = 0; end
X = zeros(A,T,N,K); X(1:2,:,:,1:2) = randi([0 1],2,T,N,2); price = [1 2 4 6 8]/2; X(1:2,:,:,3) = -price(randi(5,2,T,N)); Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*B(n,:)';
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
keep = {1,[1 3],1:3}; keep = keep{opt.K}; names = {'x1';'x2';'-cost'};
if opt.missing, Y(:,2,1:4:N) = NaN; end
if opt.absent, for n = 1:3:N, t = Y(A,:,n) == 0 & [1 1 0 1 0 0]; Y(A,t,n) = NaN; end, end
I = struct('Y',Y(:),'Xa',reshape(X(:,:,:,keep),[],opt.K),'Crds',Crds); E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{names(keep)});
if opt.missing || opt.absent, I.MissingInd = double(isnan(Y(:))); end
if opt.weights, I.W = kron(.5+mod((1:N)',3)/2,ones(A*T,1)); end
if opt.constrained, E.ConstVarActive = 1; end
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'gwmnl'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0; F = E; F.ConstVarActive = 0; P = optimoptions('fminunc','Algorithm','quasi-newton','GradObj','on','Display','off'); %#ok<NASGU>
[~,R.MNL] = evalc('MNL(I,R,F,P)');
B = B(:,keep);
end

function [r,text] = estimate(I,R,E,O) %#ok<INUSD>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = [];
[text,r] = evalc('GWMNL(I,R,E,O)');
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function test_hmxl_fullcov2_report(outDir)
% HMXL with tastes and latent variables correlated (FullCov=2), two LVs with ordered indicators.
% The native tables DetailsCOV, DetailsCORR and DetailsV must have one row per element of the
% (random tastes + LVs) covariance structure and match an independent delta-method computation
% from bhat and the inverse observed Hessian; Results.chol must list the whole FullCov=2 Cholesky
% block and DetailsVcov/DetailsVcor the taste covariance it implies. Checked with all tastes random
% and with one fixed taste (Dist=-1). Before the fix the reporting step stopped with a horzcat error
% and DetailsVcov was built from the FullCov=1 index range.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
settings = parallel.Settings; previous = settings.Pool.AutoCreate;
cleanup = onCleanup(@() restore(settings,previous)); %#ok<NASGU>
settings.Pool.AutoCreate = false;

% synthetic data: 3 attributes, 2 alternatives, 6 tasks, 300 respondents, one structural covariate,
% LV1 measured by items 1-2, LV2 by items 3-4 (four ordered categories), corr(LV1,LV2) about 0.5
rng(20261128,'twister');
NP = 300; T = 6; A = 2; K = 3; NL = 2;
z = randn(NP,1);
e = randn(NP,2);
LV = [0.5*z + e(:,1), 0.3*z + 0.5*e(:,1) + sqrt(0.75)*e(:,2)];
lam = [1 0.8 0 0; 0 0 1 0.7];
ystar = LV*lam + randn(NP,4);
Mea = 1 + (ystar > -0.8) + (ystar > 0) + (ystar > 0.8);
beta = [1 0.5 -0.8] + LV*[0.4 0 0; 0 0.3 0] + 0.3*randn(NP,K);
rows = T*A;
Xa = randn(NP*rows,K);
Y = zeros(NP*rows,1);
for n = 1:NP
    for t = 1:T
        r = (n-1)*rows + (t-1)*A + (1:A);
        v = Xa(r,:)*beta(n,:)';
        p = exp(v - max(v)); p = p/sum(p);
        Y(r(find(rand <= cumsum(p),1))) = 1;
    end
end
INPUT = struct('Y',Y,'Xa',Xa,'Xstr',repelem(z,rows,1),'Xmea',repelem(Mea,rows,1));
base = struct('NAlt',A,'NCT',T,'NP',NP,'NLatent',NL,'MeaMatrix',lam ~= 0,'MeaSpecMatrix',2*ones(1,4), ...
    'FullCov',2,'NRep',128,'Draws',6,'Seed1',1234,'WTP_space',0,'StrNorm',0,'Display',0, ...
    'SaveTxtOutput',0,'Scores',0,'HessEstFix',5,'RobustStd',0,'NumGrad',0,'CheckSeparation',0, ...
    'GPU','cpu','OutputDir',outDir);

for dist = {[0 0 0],[0 -1 0]}
    E = base; E.Dist = dist{1}; E.ProjectName = sprintf('hmxl_fullcov2_%s',strrep(mat2str(E.Dist),' ','_'));
    fixed = E.Dist == -1; Kr = sum(~fixed); D = K + NL;
    % start: means, Cholesky (column-major lower triangle without the fixed LV diagonal),
    % LV shifts of the means, structural coefficients, loadings and cutoffs
    L = zeros(D); L(1:K,1:K) = diag(0.3*~fixed); L(K+2,K+1) = 0.3;
    keep = tril(true(D)); keep(sub2ind([D D],K+(1:NL),K+(1:NL))) = false;
    mea = repmat([1; -0.8; log(0.8); log(0.8)],4,1);
    b0 = [1; 0.5; -0.8; L(keep); 0.3; 0; 0; 0; 0.2; 0; 0.4; 0.2; mea];
    [I,old,E,O] = DataCleanDCE(INPUT,E);
    O.Display = 'off'; O.MaxIterations = 500;
    old.HMXL_e = struct('b0',b0);
    r = HMXL(I,old,E,O);

    % rows: covariance elements of the random tastes and LVs (LV variances normalized to 1),
    % correlations without the taste diagonal, one SD row per taste (zero row for a fixed taste)
    nVC = sum(keep(:));
    vcAll = r.bhat(K+1:K+nVC);
    use = true(D); use(fixed,:) = false; use(:,fixed) = false;
    sel = use(keep);
    v = vcAll(sel);
    V = r.ihess(K+(1:nVC),K+(1:nVC)); V = V(sel,sel);
    [cv,cr,sd,Cr] = cov_parts(v,Kr,NL);
    assert(isequal(size(r.chol),[nVC 3]) && max(abs(r.chol(:,1) - vcAll)) == 0,'Results.chol: FullCov=2 block');
    Ct = zeros(K); Ct(~fixed,~fixed) = Cr(1:Kr,1:Kr);
    assert(max(abs(r.DetailsVcov - Ct),[],'all') < 1e-12,'DetailsVcov: taste covariance');
    Rt = Ct(~fixed,~fixed)./sqrt(diag(Ct(~fixed,~fixed))*diag(Ct(~fixed,~fixed))');
    assert(max(abs(r.DetailsVcor(~fixed,~fixed) - Rt),[],'all') < 1e-10,'DetailsVcor: taste correlation');
    assert(isequal(size(r.DetailsCOV),[numel(cv) 4]),'DetailsCOV size');
    assert(isequal(size(r.DetailsCORR),[numel(cr) 4]),'DetailsCORR size');
    assert(isequal(size(r.DetailsV),[K 4]) && all(r.DetailsV(fixed,:) == 0,'all'),'DetailsV size');
    assert(max(abs(r.DetailsCOV(:,1) - cv)) < 1e-10 && max(abs(r.DetailsCORR(:,1) - cr)) < 1e-10 && ...
        max(abs(r.DetailsV(~fixed,1) - sd)) < 1e-10,'covariance tables: values');
    % delta-method SEs with an independent central-difference Jacobian
    h = 1e-6; Jcv = zeros(numel(cv),numel(v)); Jcr = zeros(numel(cr),numel(v)); Jsd = zeros(Kr,numel(v));
    for j = 1:numel(v)
        vp = v; vm = v; vp(j) = vp(j) + h; vm(j) = vm(j) - h;
        [a1,a2,a3] = cov_parts(vp,Kr,NL); [m1,m2,m3] = cov_parts(vm,Kr,NL);
        Jcv(:,j) = (a1-m1)/(2*h); Jcr(:,j) = (a2-m2)/(2*h); Jsd(:,j) = (a3-m3)/(2*h);
    end
    Vz = V; Vz(~isfinite(Vz)) = 0;   % parameters without curvature (fixed) carry no variance
    se = {sqrt(diag(Jcv*Vz*Jcv')), sqrt(diag(Jcr*Vz*Jcr')), sqrt(diag(Jsd*Vz*Jsd'))};
    got = {r.DetailsCOV(:,3), r.DetailsCORR(:,3), r.DetailsV(~fixed,3)};
    assert(all(isfinite(got{2}(end))),'LV correlation SE not finite');
    for k = 1:3
        assert(all(isfinite(got{k})),'covariance tables: SE not finite');
        ok = got{k} > 1e-8;
        assert(all(abs(got{k}(ok) - se{k}(ok)) <= 1e-5*max(1,se{k}(ok))),'covariance tables: SE');
    end
    rho = r.DetailsCORR(end,1);
    fprintf('HMXL_FULLCOV2_REPORT_PASS Dist=%s LL=%.4f corr(LV1,LV2)=%.4f (SE %.4f)\n', ...
        mat2str(E.Dist),r.LL,rho,r.DetailsCORR(end,3));
end
end

function [cv,cr,sd,C] = cov_parts(v,Kr,NL)
% covariance (vech without the LV diagonal), correlations (also without the taste diagonal) and taste
% SDs implied by the Cholesky elements v, each LV row scaled to unit length
D = Kr + NL;
keep = tril(true(D)); keep(sub2ind([D D],Kr+(1:NL),Kr+(1:NL))) = false;
L = zeros(D); L(keep) = v; L(sub2ind([D D],Kr+(1:NL),Kr+(1:NL))) = 1;
L(Kr+1:end,:) = L(Kr+1:end,:)./sqrt(sum(L(Kr+1:end,:).^2,2));
C = L*L';
cv = C(keep);
offd = keep; offd(sub2ind([D D],1:Kr,1:Kr)) = false;
R = C./sqrt(diag(C)*diag(C)');
cr = R(offd);
sd = sqrt(diag(C(1:Kr,1:Kr)));
end

function restore(settings,value)
settings.Pool.AutoCreate = value;
end

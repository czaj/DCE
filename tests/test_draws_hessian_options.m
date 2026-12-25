function test_draws_hessian_options(parts)
% Options that stopped a model, or gave it wrong standard errors, although DataCleanDCE accepts them.
% 'lcmxl'  Dist = 2 (max(b,0)) with quasi-random draws and Draws = 2 (LHS), which
%          stopped before the estimation. The log-likelihood and the gradient at
%          the starting values equal a direct computation from the same draws,
%          with loops over respondents, classes and draws.
% 'gmxl'   HessEstFix = 4 and 5, which stopped after the estimation and lost it.
%          The Hessian equals finite differences of the gradient of the model,
%          also with weights and with a constrained parameter.
% 'hlc'    the same for HLC, which has no analytical gradient: 4 gives the numerical
%          Hessian (3), 5 differences of the log-likelihood, equal to second differences.
% 'hybrid' HMNL, HMXL and MIMIC: 4 stopped them after the estimation, and so did 5
%          in HMXL with Dist = 2 (in HMNL it used a wrong gradient). Both give 3.
% 'vce'    MDCEV and MMDCEV: the same for 4.
% 'lml'    LML: 4 (gives 3) and 5, equal to finite differences of its gradient.
% 'mxl'    MXL: 5 uses differences of the log-likelihood where there is no analytical gradient (Dist = 5-7, ExpB), and gives 3 with
%          Dist = 2, whose likelihood has kinks.
% 'mdcev'  MDCEV and MMDCEV with the default Display and NumGrad, with which MDCEV returned
%          empty results: the same estimates as with Display = 0 and as with NumGrad = 1.
if nargin < 1, parts = {'lcmxl','gmxl','hlc','hybrid','vce','lml','mxl','mdcev'}; end
settings = parallel.Settings; previous = settings.Pool.AutoCreate;
restorePool = onCleanup(@() restore(settings,previous)); %#ok<NASGU>
settings.Pool.AutoCreate = false;
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% LCMXL
function part_lcmxl()
[I,R,E,O,b] = choices('LCMXL');
% Dist by class: 2 in different places, so a mix-up of columns or classes shows
for k = {{6,[2 0 1 0 2 1]},{3,[2 0 1 0 2 1]},{1,[2 0 1 0 2 1]},{2,[2 0 1 0 2 1]},{2,[0 0 1 0 0 1]},{6,[0 0 1 0 0 1]}}
    [draws,Dist] = k{1}{:};
    E.Draws = draws; E.Dist = Dist; r = estimate('LCMXL',b,I,R,E,O,0);
    err = standardNormals(E,6);
    [LL,g] = directLCMXL(I,E,reshape(Dist,3,2),b,err);
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'LCMXL, Draws %d, Dist %s: LL %.10f, direct %.10f.',draws,mat2str(Dist),r.LL,LL);
    gap = max(abs(-r.g(:)-g))/max(abs(g));
    assert(gap < 1e-6,'LCMXL, Draws %d, Dist %s: gradient differs by %.2g.',draws,mat2str(Dist),gap);
    fprintf('LCMXL_DRAWS_PASS Draws %d, Dist %s: LL %.6f, gradient difference %.1e\n',draws,mat2str(Dist),LL,gap);
end
E.Draws = 6; E.Dist = [2 0 1 0 2 1]; r = estimate('LCMXL',b,I,R,E,O,15);
start = estimate('LCMXL',b,I,R,E,O,0);
assert(r.LL > start.LL+1 && all(isfinite(r.bhat)),'LCMXL with Dist = 2 does not improve on its starting values.');
numericalInstead('LCMXL',b,I,R,E,O,5,3); % the likelihood has kinks
fprintf('LCMXL_DIST2_ESTIMATION_PASS LL %.4f from %.4f\n',r.LL,start.LL);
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

function [LL,g] = directLCMXL(I,E,Dist,b,err)
% Simulated log-likelihood of LCMXL in preference space (FullCov = 0) and its
% gradient: one respondent, class and draw at a time.
N = E.NP; T = E.NCT; A = E.NAlt; R = E.NRep; [K,C] = size(Dist); m = reshape(b(1:K*C),K,C); s = reshape(b(K*C+(1:K*C)),K,C);
share = 1/(1+exp(-b(end))); share = [share,1-share]; LL = 0; g = zeros(numel(b),1);
for n = 1:N
    X = I.Xa((n-1)*A*T+(1:A*T),:); y = reshape(I.Y((n-1)*A*T+(1:A*T)),A,T); P = zeros(1,C); dP = zeros(K*C,2);
    for c = 1:C
        for r = 1:R
            e = err((n-1)*R+r,(c-1)*K+(1:K))'; a = m(:,c)+s(:,c).*e; d = ones(K,1);
            ln = Dist(:,c) == 1; a(ln) = exp(a(ln)); d(ln) = a(ln);
            sp = Dist(:,c) == 2; d(sp) = a(sp) > 0; a(sp) = max(a(sp),0);
            u = exp(reshape(X*a,A,T)); q = u./sum(u,1); p = prod(sum(q.*y,1));
            score = p*d.*(X'*(y(:)-q(:)));
            P(c) = P(c)+p/R; rows = (c-1)*K+(1:K); dP(rows,:) = dP(rows,:)+[score,score.*e]/R;
        end
    end
    L = P*share'; LL = LL+log(L); w = repelem(share',K);
    g = g+[dP(:,1).*w;dP(:,2).*w;prod(share)*(P(1)-P(2))]/L;
end
end

%% GMXL
function part_gmxl()
[I,R,E,O,b] = choices('GMXL');
weights = .5+mod((1:E.NP)',3)/2; weights = weights/mean(weights);
for variant = 1:3
    J = I; F = E; active = true(size(b));
    if variant == 2, J.W = weights; end
    if variant == 3, active(4) = false; F.BActive = double(active)'; end
    r = cell(1,5); text = r;
    for h = [3 4 5]
        F.HessEstFix = h; [r{h},text{h}] = estimate('GMXL',b,J,R,F,O);
        r{h}.bhat = r{h}.bhat(1:numel(b)); r{h}.std = r{h}.std(1:numel(b)); % GMXL adds the fixed gamma at the end
    end
    assert(isequal(r{3}.bhat,r{4}.bhat,r{5}.bhat) && r{5}.exitf > 0,'HessEstFix must not change the estimates.');
    F.HessEstFix = 1; H = zeros(numel(b)); x = r{5}.bhat; % finite differences of the gradient, with another step than in the package
    for k = find(active)'
        e = zeros(size(x)); e(k) = 2e-5*max(1,abs(x(k)));
        up = estimate('GMXL',x+e,J,R,F,O,0); down = estimate('GMXL',x-e,J,R,F,O,0); H(:,k) = (up.g(:)-down.g(:))/(2*e(k));
    end
    H = (H(active,active)+H(active,active)')/2; se = sqrt(diag(inv(H)));
    gap = max(abs(r{5}.hess-H),[],'all')/max(abs(H),[],'all'); gapSE = max(abs(r{5}.std(active)./se-1));
    assert(gap < 1e-6 && gapSE < 1e-5,'GMXL, HessEstFix 5, variant %d: Hessian differs by %.2g, SE by %.2g.',variant,gap,gapSE);
    assert(isequal(r{4}.hess,r{3}.hess) && isequaln(r{4}.std,r{3}.std) && contains(text{4},'HessEstFix from 4 to 3'),'GMXL: HessEstFix 4 must give the numerical Hessian and say so.');
    assert(max(abs(r{5}.std(active)./r{3}.std(active)-1)) < 1e-4,'GMXL: standard errors with HessEstFix 3 and 5 differ.');
    assert(all(isnan(r{5}.std(~active))) && contains(text{5},'central differences of the analytical gradient'),'GMXL: constrained parameter or the printed label.');
    fprintf('GMXL_HESSIAN_PASS variant %d: LL %.4f, Hessian difference %.1e, SE difference %.1e\n',variant,r{5}.LL,gap,gapSE);
end
F = E; F.NumGrad = 1; likelihoodInstead('GMXL',b,I,R,F,O,3);
F = E; F.Dist = [2 0 1]; numericalInstead('GMXL',b,I,R,F,O,5,3); % kinks
fprintf('GMXL_NUMERICAL_GRADIENT_PASS\n');
end

%% HLC
function part_hlc()
rng(1,'twister'); N = 80; T = 6; A = 3; X = randn(A,T,N,2); x = randn(N,1); LV = .6*x+randn(N,1); mea = .5+.9*LV+.6*randn(N,1);
class = 1+(rand(N,1) > 1./(1+exp(-(.2+LV)))); a = [1.4 -.6;-.3 1.1]; Y = zeros(A,T,N);
for n = 1:N, Y(:,:,n) = choose(reshape(X(:,:,n,:),A*T,2)*a(:,class(n)),A,T); end
I = struct('Y',Y(:),'Xa',reshape(X,[],2),'Xstr',repelem(x,A*T,1),'Xmea',repelem(mea,A*T,1));
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'NLatent',1,'MeaSpecMatrix',0,'MeaMatrix',1,'NamesA',{{'x1';'x2'}});
[I,R,E,O] = prepare('HLC',I,E); E.NRep = 64;
b = [a(:);.2;1;.6;.5;1;log(.6)]; r = cell(1,5); text = r;
for h = [3 4 5], E.HessEstFix = h; [r{h},text{h}] = estimate('HLC',b,I,R,E,O); end
assert(isequal(r{3}.bhat,r{4}.bhat,r{5}.bhat) && r{5}.exitf > 0,'HessEstFix must not change the estimates.');
E.HessEstFix = 1; x = r{5}.bhat; K = numel(x); H = zeros(K); s = 1e-3*max(1,abs(x)); f = @(z) -getfield(estimate('HLC',z,I,R,E,O,0),'LL');
f0 = f(x); near = zeros(K,2); D = diag(s);
for i = 1:K, near(i,:) = [f(x+D(:,i)),f(x-D(:,i))]; H(i,i) = (sum(near(i,:))-2*f0)/s(i)^2; end
for i = 1:K, for j = 1:i-1, H(i,j) = (f(x+D(:,i)+D(:,j))+f(x-D(:,i)-D(:,j))-sum(near(i,:))-sum(near(j,:))+2*f0)/(2*s(i)*s(j)); H(j,i) = H(i,j); end, end
gapSE = max(abs(r{5}.std./sqrt(diag(inv(H)))-1));
assert(gapSE < 1e-3,'HLC, HessEstFix 5: SE differ from second differences by %.2g.',gapSE);
assert(isequal(r{4}.hess,r{3}.hess) && isequaln(r{4}.std,r{3}.std) && contains(text{4},'HessEstFix from 4 to 3'),'HLC: HessEstFix 4 must give the numerical Hessian and say so.');
gap = max(abs(r{5}.std./r{3}.std-1));
assert(r{5}.EstimOpt.HessEstFix == 5 && gap < 1e-3 && contains(text{5},'central differences of the log-likelihood (hessianFromValues)') && ~contains(text{5},'HessEstFix from'),'HLC: HessEstFix 5 used %d, SE differ by %.2g from those of the numerical Hessian.',r{5}.EstimOpt.HessEstFix,gap);
fprintf('HLC_HESSIAN_PASS LL %.4f, SE difference from second differences %.1e\n',r{5}.LL,gapSE);
end

%% HMNL, HMXL, MIMIC
function part_hybrid()
rng(1,'twister'); N = 60; T = 6; A = 3; K = 3; X = randn(A,T,N,K); X(:,:,:,K) = -abs(X(:,:,:,K)); Y = zeros(A,T,N);
x = randn(N,1); LV = .7*x+randn(N,1); LV = (LV-mean(LV))/std(LV); mea = .5+.8*LV+.6*randn(N,1);
m = [.8;.6;-.3]; s = [.7;.6;.3]; load = [.5;.3;.2]; %#ok<NASGU>
for n = 1:N, a = m+s.*randn(K,1)+load*LV(n); a(K) = exp(a(K)); Y(:,:,n) = choose(reshape(X(:,:,n,:),A*T,K)*a,A,T); end
I0 = struct('Y',Y(:),'Xa',reshape(X,[],K),'Xstr',repelem(x,A*T,1),'Xmea',repelem(mea,A*T,1));
second = .4+.7*LV+.5*randn(N,1); % MIMIC needs two indicators
start = {[m;load;.6;.5;.8;log(.6)],[m;s;load;.6;.5;.8;log(.6)],[.6;.5;.8;log(.6);.4;.7;log(.5)]}; models = {'HMNL','HMXL','MIMIC'};
for k = 1:3
    E = struct('NP',N,'NCT',T,'NAlt',A,'NLatent',1,'MeaSpecMatrix',0,'MeaMatrix',1,'NamesA',{{'x1';'x2';'-cost'}});
    if k == 3, E.MeaSpecMatrix = [0 0]; E.MeaMatrix = [1 1]; I0.Xmea = [I0.Xmea,repelem(second,A*T,1)]; end
    [I,R,E,O] = prepare(models{k},I0,E); E.NRep = 40; E.WTP_space = 0; E.FullCov = 0; E.Dist = [0 0 1];
    r = numericalInstead(models{k},start{k},I,R,E,O,4);
    E.HessEstFix = 5; [c,text] = estimate(models{k},start{k},I,R,E,O);
    assert(all(isfinite(c.std)) && c.EstimOpt.HessEstFix == 5 && ~contains(text,'HessEstFix from'),'%s: HessEstFix 5 must stay with an analytical gradient.',models{k});
    gap = max(abs(c.std./r.std-1)); assert(gap < 1e-4,'%s: standard errors with HessEstFix 4 and 5 differ by %.2g.',models{k},gap);
    fprintf('%s_HESSIAN_PASS LL %.4f, SE difference between 4 and 5 %.1e\n',models{k},r.LL,gap);
    if k < 3
        E.Dist = [0 2 1]; r = numericalInstead(models{k},start{k},I,R,E,O,5,8);
        E.HessEstFix = 1; c = estimate(models{k},start{k},I,R,E,O,8); assert(isequal(c.bhat,r.bhat) && isequal(size(c.hess),size(r.hess)),'%s: HessEstFix 1 with Dist = 2.',models{k});
        fprintf('%s_DIST2_PASS LL %.4f\n',models{k},r.LL);
    end
end
end

%% MDCEV, MMDCEV
function part_vce()
for m = {'MDCEV','MMDCEV'}
    c = vce_fixture(m{1},3,0,0,1,30,16,3,3); E = c.opt; I = c.data; I.Y = I.Y(:); I.priceMat = I.priceMat(:);
    if strcmp(m{1},'MMDCEV')
        I.Xa = reshape(permute(I.Xa,[1 3 2]),E.NAlt*E.NCT*E.NP,E.NVarA); I.Xm = repelem(I.Xm',E.NAlt*E.NCT,1); I = rmfield(I,'err');
    else
        I.Xm = repelem(I.Xm,E.NAlt,1);
    end
    I.Xu = repelem(I.Xu(:,2:end),E.NAlt,1); E.Display = 0; E.ConstVarActive = 0; E.ApproxHess = 1; E.NSdSim = 100; E.NObs = E.NCT*E.NP;
    E.Seed1 = 123; E.Seed2 = 456; E.Draws = 1; E.ProjectName = ['options_' m{1}]; E.SaveTxtOutput = 0; E.OutputDir = tempdir;
    R = struct(m{1},struct('b0',c.b)); R.([m{1} '_d']) = struct('b0',c.b);
    O = optimset('Algorithm','quasi-newton','GradObj','on','Hessian','off','MaxIter',5,'Display','off','FinDiffType','central');
    r = numericalInstead(m{1},c.b,I,R,E,O,4);
    E.HessEstFix = 5; c = estimate(m{1},c.b,I,R,E,O); gap = max(abs(c.hess-r.hess),[],'all')/max(abs(r.hess),[],'all');
    assert(gap < 1e-5,'%s: Hessians with HessEstFix 4 and 5 differ by %.2g.',m{1},gap);
    fprintf('%s_HESSIAN_PASS LL %.4f, Hessian difference between 4 and 5 %.1e\n',m{1},r.LL,gap);
end
end

%% MDCEV, MMDCEV with the default options
function part_mdcev()
for m = {'MDCEV','MMDCEV'}
    c = vce_fixture(m{1},3,0,0,1,30,16,3,3); e = c.opt; I = c.data; I.Y = I.Y(:); I.priceMat = I.priceMat(:); I.I = 2000*ones(numel(I.Y),1); I = rmfield(I,'W');
    if strcmp(m{1},'MMDCEV')
        I.Xa = reshape(permute(I.Xa,[1 3 2]),e.NAlt*e.NCT*e.NP,e.NVarA); I.Xm = repelem(I.Xm',e.NAlt*e.NCT,1); I = rmfield(I,'err');
    else
        I.Xm = repelem(I.Xm,e.NAlt,1);
    end
    I.Xu = repelem(I.Xu(:,2:end),e.NAlt,1); r = cell(1,3);
    for k = 1:3 % defaults, Display = 0, NumGrad = 1
        E = struct('NP',e.NP,'NCT',e.NCT,'NAlt',e.NAlt,'Profile',e.Profile,'SpecProfile',e.SpecProfile,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName',['defaults_' m{1}]);
        if k == 2, E.Display = 0; end
        [~,J,R,E,O] = evalc('DataCleanDCE_MDCEV(I,E)'); O.MaxIter = 200; R.(m{1}) = struct('b0',c.b); R.([m{1} '_d']) = R.(m{1}); E.NRep = 16; if k == 3, E.NumGrad = 1; end
        [r{k},text] = estimate(m{1},c.b,J,R,E,O);
        assert(numel(r{k}.bhat) == numel(c.b),'%s, Display %d, NumGrad %d: no estimates.',m{1},E.Display,E.NumGrad);
        assert(k > 1 || (E.Display ~= 0 && E.NumGrad == 0 && contains(text,'user-supplied, analytical')),'%s: the default options or the printed gradient.',m{1});
    end
    assert(isequal(r{1}.bhat,r{2}.bhat) && isequal(r{1}.LL,r{2}.LL),'%s: the default options give other results than Display = 0.',m{1});
    assert(abs(r{1}.LL-r{3}.LL) < 1e-5,'%s: LL %.8f, with NumGrad = 1 %.8f.',m{1},r{1}.LL,r{3}.LL);
    fprintf('%s_DEFAULTS_PASS LL %.6f, difference from NumGrad = 1 %.1e\n',m{1},r{1}.LL,r{1}.LL-r{3}.LL);
end
end

%% LML
function part_lml()
[I,R,E,O] = choices('GMXL'); E.Dist = [0 0 0]; E.NOrder = 2; E.NRep = 100; E.NGrid = 100; E.Bounds = [-2 5;-2 4;-.5 3]; b = zeros(6,1);
weights = .5+mod((1:E.NP)',3)/2; weights = weights/mean(weights);
for variant = 1:3
    J = I; F = E; active = true(size(b));
    if variant == 2, J.W = weights; end
    if variant == 3, active(4) = false; F.BActive = double(active)'; end
    a = numericalInstead('LML',b,J,R,F,O,4); F.HessEstFix = 5; [r,text] = estimate('LML',b,J,R,F,O);
    assert(isequal(a.bhat,r.bhat) && isequal(a.LLdetailed,r.LLdetailed) && r.exitf > 0,'HessEstFix must not change the estimates.');
    F.HessEstFix = 1; H = zeros(numel(b)); x = r.bhat; % finite differences of the gradient, with another step than in the package
    for k = find(active)'
        e = zeros(size(x)); e(k) = 2e-5*max(1,abs(x(k)));
        up = estimate('LML',x+e,J,R,F,O,0); down = estimate('LML',x-e,J,R,F,O,0); H(:,k) = (up.g(:)-down.g(:))/(2*e(k));
    end
    H = (H(active,active)+H(active,active)')/2; gap = max(abs(r.hess-H),[],'all')/max(abs(H),[],'all'); se = sqrt(diag(inv(H)));
    gapSE = max(abs(r.std(active)./se-1)); gap3 = max(abs(r.std(active)./a.std(active)-1));
    assert(gap < 1e-6 && gapSE < 1e-4 && gap3 < 1e-3,'LML, HessEstFix 5, variant %d: Hessian differs by %.2g, SE by %.2g, from 3 by %.2g.',variant,gap,gapSE,gap3);
    assert(~any(r.std(~active) > 0) && contains(text,'central differences of the analytical gradient'),'LML: constrained parameter or the printed label.');
    fprintf('LML_HESSIAN_PASS variant %d: LL %.4f, Hessian difference %.1e, SE difference %.1e\n',variant,r.LL,gap,gapSE);
end
F = E; F.NumGrad = 1; likelihoodInstead('LML',b,I,R,F,O,3);
fprintf('LML_NUMERICAL_GRADIENT_PASS\n');
end

%% MXL
function part_mxl()
[I,R,E,O,b] = choices('GMXL'); b = b(1:6);
for v = {{'Dist',[2 0 1],b},{'Dist',[5 0 1],[]},{'Dist',[6 0 1],[]},{'Dist',[7 0 1],[]},{'ExpB',[0 0 1 0 0 0]',b}}
    F = E; if strcmp(v{1}{1},'ExpB'), F.Dist = [0 0 0]; end
    F.(v{1}{1}) = v{1}{2}; if F.Dist(1) == 2, r = numericalInstead('MXL',v{1}{3},I,R,F,O,5,5); else, r = likelihoodInstead('MXL',v{1}{3},I,R,F,O,5); end
    fprintf('MXL_NO_GRADIENT_PASS %s %s: LL %.4f\n',v{1}{1},mat2str(v{1}{2}),r.LL);
end
E.HessEstFix = 5; [r,text] = estimate('MXL',b,I,R,E,O,5);
assert(r.EstimOpt.HessEstFix == 5 && ~contains(text,'HessEstFix from'),'MXL: HessEstFix 5 must stay with an analytical gradient.');
end

%% Common
function r = likelihoodInstead(model,b,I,R,E,O,varargin)
% HessEstFix = 5 without an analytical gradient: differences of the log-likelihood, equal to the numerical Hessian (3) or, if
% they have a negative curvature, replaced by it, with a message. The Hessians are compared, scaled to a unit diagonal: some of
% these points are no maximum, and some models are not identified.
E.HessEstFix = 3; a = estimate(model,b,I,R,E,O,varargin{:}); E.HessEstFix = 5; [r,text] = estimate(model,b,I,R,E,O,varargin{:}); used = r.EstimOpt.HessEstFix; s = sqrt(abs(diag(a.hess)));
gap = Inf; if isequal(size(r.hess),size(a.hess)), gap = max(abs((r.hess-a.hess)./(s*s')),[],'all'); end
assert(isequal(a.bhat,r.bhat) && any(r.hess(:) ~= 0) && contains(text,'central differences of the log-likelihood (hessianFromValues)') && contains(text,'HessEstFix from 5 to 3') == (used == 3) && gap < 1e-3*(used == 5)+eps,...
    '%s without the analytical gradient: HessEstFix 5 used %d, the scaled Hessian differs by %.2g from the numerical one; SE %s and %s.',model,used,gap,mat2str(r.std',3),mat2str(a.std',3));
fprintf('%s_LIKELIHOOD_DIFFERENCES_PASS HessEstFix used %d, the scaled Hessian differs by %.1e from the numerical one\n',model,used,gap);
end

function r = numericalInstead(model,b,I,R,E,O,option,varargin)
% HessEstFix = option gives exactly the numerical Hessian (3) and says so.
E.HessEstFix = 3; a = estimate(model,b,I,R,E,O,varargin{:}); E.HessEstFix = option; [r,text] = estimate(model,b,I,R,E,O,varargin{:});
assert(isequal(a.bhat,r.bhat) && isequal(a.hess,r.hess) && any(r.hess(:) ~= 0) && isequaln(a.std,r.std) && r.EstimOpt.HessEstFix == 3 && ...
    contains(text,sprintf('HessEstFix from %d to 3',option)),'%s: HessEstFix %d must give the numerical Hessian and say so.',model,option);
end

function [I,R,E,O,b] = choices(model)
% Simulated choices with two normal and one lognormal coefficient; two classes in LCMXL.
rng(2,'twister'); N = 50; T = 8; A = 3; K = 3; two = strcmp(model,'LCMXL');
X = zeros(A,T,N,K); X(1:2,:,:,1:2) = randi([0 1],2,T,N,2); price = [1 2 4 6 8]/2; X(1:2,:,:,3) = -price(randi(5,2,T,N));
m = [1.2;1;-.5]; s = [.8;.6;.4]; Y = zeros(A,T,N);
for n = 1:N
    a = m.*(1-1.5*(two && rand > .6)*[1;1;0])+s.*randn(K,1); a(3) = exp(a(3));
    if ~two, a = a*exp(.5*randn-.125); end
    Y(:,:,n) = choose(reshape(X(:,:,n,:),A*T,K)*a,A,T);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}}); b = [m;s;log(.5)];
if two, E.NClass = 2; b = [m;-.4;-.3;-.6;s;s;.4]; end
[I,R,E,O] = prepare(model,I,E); E.WTP_space = 0; E.FullCov = 0; E.NRep = 40; E.Dist = [0 0 1];
end

function y = choose(v,A,T)
[~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); y = double((1:A)' == c);
end

function [I,R,E,O] = prepare(model,I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = ['options_' model]; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.GPU = 'cpu'; E.HessEstFix = 1; E.RobustStd = 0; E.Scores = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function [r,text] = estimate(model,b,I,R,E,O,maxIter) %#ok<INUSL>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = b(:);
if nargin > 6, O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('feval(model,I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function restore(settings,value)
settings.Pool.AutoCreate = value;
end

function test_mnl_transformations(parts)
% MNL with transformed attributes (NLTVariables) and with covariates of scale (Xs): the likelihood
% against a direct computation and the analytical gradient against its finite differences.
% 'parameters' also at the parameters 0 and 2, which have their own formulas. Before, the gradient
%              of a Yeo-Johnson parameter equal to 2 had the opposite sign for negative values.
% 'models'     preference and WTP space (1 and 2 cost coefficients), Xm by respondent, choice task
%              and alternative, Xs with SCEXP 1 and 0, missing tasks and alternatives (also the first
%              one), transformed cost. Before, the gradient of the transformation parameter used the
%              estimate of the coefficient without Xm and, in WTP space, without the cost; with Xm
%              that vary between tasks in preference space the gradient of their effects was wrong too.
% 'scale'      the same models without transformed attributes, Xs also by alternative. Before, the
%              gradient of the parameters of Xs was wrong with SCEXP = 0, with Xs by alternative and
%              with Xm by alternative in WTP space, and NaN if the first alternative was missing.
% 'estimate'   the default gives the same optimum and standard errors as NumGrad = 1, and its log-likelihood
%              is that of the direct computation (from e867667 to 7dd3ecd it was not with Xm by respondent).
if nargin < 1, parts = {'parameters','models','scale','estimate'}; end
for p = cellstr(parts), feval(['part_' p{1}]); end
end

function part_parameters()
s = RandStream('mt19937ar','Seed',4); A = 3; T = 6; N = 40; K = 3; X = randn(s,A*T*N,K);
[~,c] = max(rand(s,A,T*N),[],1); Y = zeros(A*T*N,1); Y(sub2ind([A,T*N],c,1:T*N)) = 1; b = [.8;-.5;.4];
E = struct('RealMin',0,'NVarA',K,'NVarM',0,'NVarS',0,'WTP_space',0,'WTP_matrix',[],'NP',N,'NAlt',A,'NCTMiss',T*ones(N,1), ...
    'NVarNLT',2,'NLTVariables',[1;2],'NLTType',2,'NumGrad',0,'ExpB',[],'mCT',0);
for type = 1:2
    E.NLTType = type; Z = X; if type == 1, Z(:,1:2) = abs(Z(:,1:2))+.1; end
    for lambda = [.7 0 2 1.3;1.6 2 0 2]
        B = [b;lambda]; [f,g] = LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B); f = f(:);
        W = Z; for k = 1:2, W(:,k) = arrayfun(@(x) transformed(x,lambda(k),type),Z(:,k)); end
        v = reshape(W*b,A,[]); direct = sum(reshape(Y,A,[]).*(v-log(sum(exp(v),1))),1)';
        assert(max(abs(f-direct)) < 1e-10,'NLTType %d, parameters %s: likelihood differs by %.2g.',type,mat2str(lambda'),max(abs(f-direct)));
        J = zeros(size(g)); h = 1e-4;
        for k = 1:numel(B)
            e = zeros(size(B)); e(k) = h;
            J(:,k) = reshape(LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B+e)-LL_mnl(Y,Z,zeros(A*T*N,0),zeros(A*T*N,0),E,B-e),[],1)/(2*h);
        end
        gap = max(abs(g-J),[],1);
        assert(max(gap) < 1e-6,'NLTType %d, parameters %s: gradient differs from finite differences by %s.',type,mat2str(lambda'),mat2str(gap,2));
        fprintf('MNL_TRANSFORMATION_PASS NLTType %d, parameters %s: likelihood %.1e, gradient %.1e\n',type,mat2str(lambda'),max(abs(f-direct)),max(gap));
    end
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

function part_models()
worst = [0 0]; count = 0;
for type = 1:2, for wtp = 0:2, for xm = 0:3, for xs = 0:4, for missing = 0:2, for variables = 1:3
    worst = max(worst,checkModel(model(type,wtp,xm,xs,missing,variables))); count = count+1;
end, end, end, end, end, end
fprintf('MNL_TRANSFORMATION_MODELS_PASS %d cases: likelihood %.1e, gradient %.1e\n',count,worst);
end

function part_scale()
worst = [0 0]; count = 0;
for wtp = 0:2, for xm = 0:3, for xs = 1:4, for missing = 0:2
    if wtp == 0 && xm > 0, continue, end % MNL replaces such Xm by interactions in Xa
    worst = max(worst,checkModel(model(0,wtp,xm,xs,missing,1))); count = count+1;
end, end, end, end
fprintf('MNL_SCALE_PASS %d cases: likelihood %.1e, gradient %.1e\n',count,worst);
end

function gap = checkModel(C)
[f,g] = LL_mnl(C.Y,C.X,C.Xm,C.Xs,C.E,C.b); J = zeros(size(g)); h = 1e-4;
for k = 1:numel(C.b), e = zeros(size(C.b)); e(k) = h; J(:,k) = (direct(C,C.b+e)-direct(C,C.b-e))/(2*h); end
gap = [max(abs(f(:)-direct(C,C.b)),[],'includenan'),max(abs(g-J),[],'all','includenan')]; [~,k] = max(max(abs(g-J),[],1,'includenan'));
assert(gap(1) < 1e-10 && gap(2) < 1e-5,'%s: likelihood differs by %.2g, gradient by %.2g (parameter %d of %d).',C.name,gap(1),gap(2),k,numel(C.b));
end

function C = model(type,wtp,xm,xs,missing,variables)
% Input of LL_mnl. C.full: covariates of the means for every row, C.Xm: as MNL passes them.
% type 0: no transformed attributes; xs 1 and 2: Xs by task with SCEXP 1 and 0, 3 and 4: by alternative.
s = RandStream('mt19937ar','Seed',11); A = 3; T = 5; N = 30; K = 3+(wtp == 2); n = A*T*N; person = repelem((1:N)',A*T); task = repelem((1:T*N)',A);
X = randn(s,n,K); cost = K-max(wtp,1)+1:K; X(:,cost) = -abs(X(:,cost)); if type == 1, X(:,[1 K]) = abs(X(:,[1 K]))+.1; end
[~,choice] = max(rand(s,A,T*N),[],1); keep = true(T*N,1); if missing > 0, keep(3:7:end) = false; end
gone = false(A,T*N); if missing == 2, for t = 2:4:T*N, k = mod(t,A)+1; gone(k,t) = true; if choice(t) == k, choice(t) = mod(k,A)+1; end, end, end
gone = gone(:); Y = zeros(n,1); Y(sub2ind([A,T*N],choice,1:T*N)) = 1; Y(gone) = NaN; X(gone,:) = NaN;
Xs = zeros(n,0); if xs > 0, z = randn(s,T*N,2)/4; Xs = z(task,:); if xs > 2, Xs = Xs+randn(s,n,2)/4; end, Xs(gone,:) = NaN; end
switch xm, case 0, full = zeros(n,0); case 1, z = randn(s,N,2); full = z(person,:); case 2, z = randn(s,T*N,2); full = z(task,:); case 3, full = randn(s,n,2); end
rows = keep(task); C.Y = Y(rows); C.X = X(rows,:); C.Xs = Xs(rows,:); C.full = full(rows,:); C.Xm = C.full; if xm == 1, [~,i] = unique(person(rows)); C.Xm = C.full(i,:); end
tasks = accumarray(repelem((1:N)',T),keep); index = repelem((1:N)',tasks); v = {1,K,[K;1]}; v = v{variables}; if type == 0, v = []; end, names = {'none','by respondent','by task','by alternative'}; lambda = [.7;1.6]; matrix = {[],[3 3],[3 4]};
C.E = struct('RealMin',0,'NVarA',K,'NVarM',size(full,2),'NVarS',size(Xs,2),'WTP_space',wtp,'WTP_matrix',matrix{wtp+1},'NP',N,'NAlt',A,'NCTMiss',tasks,'NVarNLT',numel(v), ...
    'NLTVariables',v,'NLTType',type,'NumGrad',0,'ExpB',[],'mCT',double(xm > 1),'XmIndx',index,'XmIndx2',repelem(index,A),'SCEXP',double(mod(xs,2) == 1));
C.name = sprintf('NLTType %d, variables %s, WTP_space %d, Xm %s, Xs %d, missing %d',type,mat2str(v'),wtp,names{xm+1},xs,missing);
b = [.8;-.5;1.2;.9]; C.b = [b(1:K);.2*cos(1:K*size(full,2))';.3*ones(size(Xs,2),1);lambda(1:numel(v))];
end

function f = direct(C,b)
% Log-probabilities of the choices, row by row from the definition of the model.
E = C.E; K = E.NVarA; M = reshape(b(K+1:K*(1+E.NVarM)),K,E.NVarM); m = K*(1+E.NVarM); u = nan(numel(C.Y),1);
for r = find(~isnan(C.Y))'
    x = C.X(r,:); for j = 1:E.NVarNLT, k = E.NLTVariables(j); x(k) = transformed(x(k),b(m+E.NVarS+j),E.NLTType); end
    a = b(1:K)+M*C.full(r,:)'; if E.WTP_space > 0, a(1:K-E.WTP_space) = a(1:K-E.WTP_space).*a(E.WTP_matrix); end
    scale = 1; if E.NVarS > 0, scale = C.Xs(r,:)*b(m+(1:E.NVarS)); if E.SCEXP == 1, scale = exp(scale); else, scale = 1+scale; end, end
    u(r) = scale*(x*a);
end
u = reshape(u,E.NAlt,[]); y = reshape(C.Y,E.NAlt,[]) == 1; f = zeros(size(u,2),1);
for t = 1:numel(f), v = u(~isnan(u(:,t)),t); f(t) = u(y(:,t),t)-log(sum(exp(v))); end
end

function part_estimate()
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
s = RandStream('mt19937ar','Seed',21); A = 3; T = 8; N = 200; n = A*T*N; X = [randn(s,n,2),-2*rand(s,n,1)]; person = repelem((1:N)',A*T); task = repelem((1:T*N)',A);
z = randn(s,T*N,1); byTask = z(task); z = randn(s,N,1); byPerson = z(person); z = randn(s,N,1); Xs = z(person); byAlternative = randn(RandStream('mt19937ar','Seed',22),n,1);
% WTP_space, Xm by respondent, task or alternative, Xs with SCEXP 1 or 0, transformed attribute, missing first alternatives
for c = [0 1 0 1 0;0 2 0 1 0;1 0 0 1 0;1 1 0 1 0;1 2 0 1 0;0 2 1 1 0;1 2 2 1 0;0 0 2 0 0;1 0 2 0 0;1 3 1 0 0;0 0 1 0 1]'
    Xm = zeros(n,0); if c(2) == 1, Xm = byPerson; elseif c(2) == 2, Xm = byTask; elseif c(2) == 3, Xm = byAlternative; end
    W = X; if c(4), W(:,1) = arrayfun(@(x) transformed(x,1.6,2),X(:,1)); end, a = repmat([.8 -.5 1.2],n,1); if c(2) > 0, a = a+Xm*[.4 .2 .1]; end
    if c(1), a(:,1:2) = a(:,1:2).*a(:,3); end, scale = 1; if c(3) == 1, scale = exp(.3*Xs); elseif c(3) == 2, scale = 1+.2*Xs; end
    v = scale.*sum(W.*a,2); if c(5), v(1:4*A:end) = -Inf; end
    [~,k] = max(reshape(v,A,[])-log(-log(rand(s,A,T*N))),[],1); Y = zeros(n,1); Y(sub2ind([A,T*N],k,1:T*N)) = 1;
    I = struct('Y',Y,'Xa',X); if c(2) > 0, I.Xm = Xm; end, if c(3) > 0, I.Xs = Xs; end, if c(5), I.MissingInd = zeros(n,1); I.MissingInd(1:4*A:end) = 1; end
    E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}},'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName','transformations'); %#ok<NASGU>
    [~,I,E,O] = evalc('cleaned(I,E)'); O.Display = 'off'; E.RobustStd = 0; E.WTP_space = c(1); if c(4), E.NLTVariables = 1; E.NLTType = 2; end, E.SCEXP = double(c(3) < 2);
    B_backup = []; E.HessEstFix = 3; E.NumGrad = 1; [~,a] = evalc('MNL(I,[],E,O)'); B_backup = []; E.HessEstFix = 5; E.NumGrad = 0; [~,r] = evalc('MNL(I,[],E,O)');
    name = sprintf('WTP_space %d, Xm %d, Xs %d, transformed %d, missing %d',c); gap = max(abs(r.std./a.std-1));
    assert(r.exitf > 0 && abs(r.LL-a.LL) < 1e-4 && gap < 1e-2,'MNL, %s: LL %.4f (exit %d), with the numerical gradient %.4f; SE differ by %.2g.',name,r.LL,r.exitf,a.LL,gap);
    C = struct('Y',I.Y,'X',I.Xa,'Xs',zeros(n,0),'full',zeros(n,0),'E',struct('NVarA',3,'NVarM',size(Xm,2),'NVarS',double(c(3) > 0),'WTP_space',c(1),'WTP_matrix',[3 3],'NVarNLT',c(4),'NLTVariables',1,'NLTType',2,'SCEXP',E.SCEXP,'NAlt',A));
    if c(2) > 0, C.full = I.Xm; end, if c(3) > 0, C.Xs = I.Xs; end % after DataCleanDCE: unavailable alternatives last, as in I.Y and I.Xa
    f = direct(C,r.bhat); assert(abs(r.LL-sum(f)) < 1e-6 && max(abs(r.LLdetailed(:)-f),[],'includenan') < 1e-7,'MNL, %s: LL %.4f, computed directly at the same parameters %.4f.',name,r.LL,sum(f));
    fprintf('MNL_TRANSFORMATION_ESTIMATION_PASS %s: LL %.4f, difference from the numerical gradient %.1e, SE %.1e\n',name,r.LL,r.LL-a.LL,gap);
end
end

function [I,E,O] = cleaned(I,E)
[I,~,E,O] = DataCleanDCE(I,E);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function test_standard_errors(models)
% The ordinary standard errors of LC, LCMXL, GMXL, LML and HLC. The default ones (HessEstFix = 0, the
% Hessian kept by the optimizer) equal those of the numerical Hessian (HessEstFix = 3; in LCMXL those
% of the differences of the gradient, HessEstFix = 5), with weights. The robust ones (RobustStd = 1;
% LML has none) equal a sandwich made here from a newly computed Hessian and the scores of the
% respondents (HessEstFix = 1), without weights.
%   test_standard_errors({'LC','GMXL'})   selected models
if nargin < 1, models = {'LC','LCMXL','GMXL','LML','HLC'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for m = cellstr(models)
    timer = tic; hlc = strcmp(m{1},'HLC');
    [I,R,E,O,b] = choices(m{1},1); n = numel(b);
    E.HessEstFix = 3; if strcmp(m{1},'LCMXL'), E.HessEstFix = 5; end % the numerical Hessian of its 13 parameters takes minutes
    ref = estimate(m{1},b,I,R,E,O); D = ref.diagnostics;
    assert(ref.exitf > 0 && all(ref.std(1:n) > 0) && D.MinEigHessian > 0 && isfinite(D.MaxAbsGradient) && isfinite(D.MedianSERatioBHHH) ~= hlc, ...
        '%s: exit flag %d, standard errors %s, smallest eigenvalue of the Hessian %.3g, SE(BHHH)/SE(H) %.3g.',m{1},ref.exitf,mat2str(ref.std(1:n)',3),D.MinEigHessian,D.MedianSERatioBHHH);
    E.HessEstFix = 0; r = estimate(m{1},ref.bhat(1:n),I,R,E,O);
    assert(r.EstimOpt.HessEstFix == 0,'%s: HessEstFix = 0 was changed to %d.',m{1},r.EstimOpt.HessEstFix);
    check(m{1},'default',r.std(1:n)./ref.std(1:n),timer);
    if strcmp(m{1},'LML'), continue, end
    timer = tic; [I,R,E,O] = choices(m{1},0);
    E.HessEstFix = 5; if hlc, E.HessEstFix = 3; end % HLC has no analytical gradient
    ref = estimate(m{1},ref.bhat(1:n),I,R,E,O); b = ref.bhat(1:n); H = ref.hess(1:n,1:n);
    E.HessEstFix = 1; s = estimate(m{1},b,I,R,E,O); J = s.jacobian(:,1:n);
    E.HessEstFix = 0; E.RobustStd = 1; r = estimate(m{1},b,I,R,E,O);
    check(m{1},'robust',r.std(1:n)./sqrt(diag(H\(J'*J)/H)),timer);
end
end

function check(model,name,ratio,timer)
assert(max(abs(ratio-1),[],'includenan') < .01,'%s: %s standard errors, ratio to the expected ones %s.',model,name,mat2str(ratio',4));
fprintf('STANDARD_ERRORS_PASS %s, %s: ratio to the expected ones %.4f to %.4f (%.0f s)\n',model,name,min(ratio),max(ratio),toc(timer));
end

function [I,R,E,O,b] = choices(model,weighted)
% Simulated choices: two classes of respondents with normal coefficients of two dummies and -cost, class
% membership and one linear indicator explained by a latent variable. b: starting values of the model.
rs = RandStream('mt19937ar','Seed',41); N = 100; T = 5; A = 3; K = 3; means = [1.2 -.5;.9 .1;.7 1.1];
X = zeros(A,T,N,K); X(1:A-1,:,:,1:2) = randi(rs,[0 1],A-1,T,N,2); X(1:A-1,:,:,3) = -randi(rs,[1 4],A-1,T,N)/2;
x = randn(rs,N,1); LV = (.6*x+randn(rs,N,1))/sqrt(1.36); class = 1+(rand(rs,N,1) > 1./(1+exp(-.2-.6*LV))); Y = zeros(A,T,N);
for n = 1:N
    a = means(:,class(n))+[.5;.4;.1].*randn(rs,K,1);
    [~,c] = max(reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(rs,A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K),'Xstr',repelem(x,A*T),'Xmea',repelem(.3+.7*LV+.6*randn(rs,N,1),A*T));
if weighted, w = .4+1.2*rand(rs,N,1); I.W = repelem(w,A*T); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'NLatent',1,'MeaSpecMatrix',0,'MeaMatrix',1,'NamesA',{{'x1';'x2';'-cost'}},'Display',0,'SaveTxtOutput',0,'GPU','cpu','OutputDir',tempdir,'ProjectName','standard_errors'); %#ok<NASGU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); O.Display = 'off'; O.OutputFcn = [];
R.MNL = estimate('MNL',[],I,R,E,O);
E.NRep = 16; E.FullCov = 0; E.Gamma0 = 0; E.NOrder = 2; E.NGrid = 100; E.Bounds = [-2 4;-2 4;-.5 2];
if any(strcmp(model,{'LCMXL','GMXL','LML'})), E.Dist = [0 0 0]; end
switch model
    case 'LC', b = [means(:);.2];
    case 'LCMXL', b = [means(:);.4;.3;.2;.4;.3;.2;.2];
    case 'GMXL', b = [R.MNL.bhat;.5;.4;.3;log(.5)];
    case 'LML', b = zeros(6,1);
    case 'HLC', b = [means(:);.2;.4;.5;.3;.7;log(.6)];
end
end

function r = estimate(model,b,I,R,E,O) %#ok<INUSD>
global B_backup %#ok<GVMIS>
B_backup = b; [~,r] = evalc('feval(model,I,R,E,O)'); B_backup = [];
r.bhat = r.bhat(:); r.std = r.std(:);
end

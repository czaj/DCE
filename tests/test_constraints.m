function test_constraints(models)
% EstimOpt.ConstVarActive = 1: equality constraints in fmincon instead of a zeroed gradient.
% The option is set before DataCleanDCE, which then prepares the options of fmincon.
% A parameter with EstimOpt.BActive = 0 is held at its starting value, as the headers
% and the printed line say, and the estimates are those of the unconstrained optimizer
% with the same BActive.
% Before, MNL, GMXL and LML stopped after the optimization (the label of the Hessian
% read OptimOpt.HessUpdate, which the options of fmincon do not have) and all four
% constrained the parameters to zero instead of their starting values.
if nargin < 1, models = {'MNL','MXL','GMXL','LML'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
[I,R,E,O,I1,R1,E1,O1] = choices();
assert(isa(O,'optim.options.Fminunc') && isa(O1,'optim.options.Fmincon'),'DataCleanDCE must prepare fmincon options for ConstVarActive = 1.');
mnl = R.MNL.bhat(:);
for m = cellstr(models)
    switch m{1}
        case 'MNL',  F = struct; b = mnl+[0;.3;0]; k = 2;
        case 'MXL',  F = struct('FullCov',0,'Dist',[0 0 0]); b = [mnl;.5;.7;.3]; k = 5;
        case 'GMXL', F = struct('FullCov',0,'Dist',[0 0 0],'Gamma0',0); b = [mnl;.5;.5;.3;log(.8)]; k = 7;
        case 'LML',  F = struct('Dist',[0 0 0],'NOrder',2,'NGrid',100,'Bounds',[-2 5;-2 4;-1 3]); b = [0;.5;0;0;0;0]; k = 2;
    end
    F.BActive = ones(1,numel(b)); F.BActive(k) = 0; n = numel(b);
    free = estimate(m{1},b,I,R,merge(E,F),O);
    held = estimate(m{1},b,I1,R1,merge(E1,F),O1);
    assert(held.exitf > 0 && abs(held.bhat(k)-b(k)) < 1e-6,'%s with ConstVarActive = 1: the constrained parameter is %.6f, its starting value %.6f (exit flag %d).',m{1},held.bhat(k),b(k),held.exitf);
    gap = max(abs(held.bhat(1:n)-free.bhat(1:n)));
    assert(abs(held.LL-free.LL) < 1e-6*abs(free.LL) && gap < 1e-3,'%s: LL %.6f with constraints, %.6f with the zeroed gradient; estimates differ by %.2g.',m{1},held.LL,free.LL,gap);
    assert(~(held.std(k) > 0) && all(held.std(setdiff(1:n,k)) > 0),'%s with ConstVarActive = 1: standard errors.',m{1});
    fprintf('%s_CONSTRAINTS_PASS parameter %d held at %.4f: LL %.5f, estimates differ from the zeroed gradient by %.1e\n',m{1},k,b(k),held.LL,gap);
end
end

function E = merge(E,F)
for f = fieldnames(F)', E.(f{1}) = F.(f{1}); end
end

function [I,R,E,O,I1,R1,E1,O1] = choices()
% Simulated choices with three normal coefficients; options for fminunc and for fmincon.
rng(5,'twister'); N = 150; T = 6; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1:2) = randi([0 1],2,T,N,2); price = [1 2 4 6 8]/2; X(1:2,:,:,3) = -price(randi(5,2,T,N));
m = [1.2;1;.6]; s = [.8;.6;.2]; Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*(m+s.*randn(K,1));
    [~,c] = max(reshape(v,A,T)-log(-log(rand(A,T))),[],1); Y(:,:,n) = double((1:A)' == c);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'NamesA',{{'x1';'x2';'-cost'}});
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'constraints'; E.NRep = 50; E1 = E; E1.ConstVarActive = 1; I1 = I; %#ok<NASGU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
[~,I1,R1,E1,O1] = evalc('DataCleanDCE(I1,E1)');
O.Display = 'off'; O1.Display = 'off';
E.HessEstFix = 1; E.RobustStd = 0; E1.HessEstFix = 1; E1.RobustStd = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)'); R1.MNL = R.MNL;
end

function [r,text] = estimate(model,b,I,R,E,O) %#ok<INUSL>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = b(:);
[text,r] = evalc('feval(model,I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

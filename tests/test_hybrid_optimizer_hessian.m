function test_hybrid_optimizer_hessian
% Standard errors of MIMIC, HMNL and HMXL when the Hessian returned by the optimizer
% (HessEstFix = 0, the default) is not the observed Hessian (data of
% hybrid_public_fixture, estimation to convergence from the data-generating values).
%
% Reference: the same model with a parameter held by BActive, fminunc and
% HessEstFix = 5 (central differences of the analytical scores).
% 1. ConstVarActive = 1 (fmincon holds the parameter by an equality constraint):
%    fmincon returns its quasi-Newton approximation of the Hessian. Before the fix the
%    standard errors were taken from it and were off by factors of 2 to 7 in the audit
%    runs (MIMIC stopped at a non-finite trial point). HessEstFix is now changed to 5.
% 2. NumGrad = 1: fminunc differences the numerical gradient again and the result is
%    noise; before the fix no standard error was reported at all (the matrix was not
%    positive definite). HessEstFix is now changed to 3.
% 3. L-BFGS (OptimOpt.HessianApproximation = 'lbfgs'): fminunc returns no Hessian. Before
%    the fix the models stopped with "Arrays have incompatible sizes" after the
%    estimation. HessEstFix is now changed to 5. HMNL also with the auxiliary MNL that
%    makes its starting values from MIMIC results.
% In all cases the standard errors agree with the reference within 5%.
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for m = {'MIMIC','HMNL','HMXL'}
    F = hybrid_public_fixture(m{1});
    active = ones(1,numel(F.b0)); active(F.index.bstr(2)) = 0;
    reference = run(F,'BActive',active,'HessEstFix',5);
    free = active == 1;
    assert(all(isfinite(reference.std(free))),'%s: the reference has no standard errors.',m{1});

    r = run(F,'BActive',active,'ConstVarActive',1);
    ratio = r.std(free)./reference.std(free);
    assert(r.EstimOpt.HessEstFix == 5 && all(isfinite(ratio)) && all(abs(ratio-1) < 0.05),...
        '%s, ConstVarActive = 1: HessEstFix used %g, SE relative to the observed Hessian between %.3f and %.3f.',m{1},r.EstimOpt.HessEstFix,min(ratio),max(ratio));
    assert(abs(r.LL-reference.LL) < 1e-3 && r.bhat(F.index.bstr(2)) == F.b0(F.index.bstr(2)),'%s, ConstVarActive = 1: another solution (LL %.6f, reference %.6f).',m{1},r.LL,reference.LL);
    fprintf('HYBRID_CONSTRAINED_SE_PASS %s (SE ratio %.4f to %.4f)\n',m{1},min(ratio),max(ratio));

    r = run(F,'BActive',active,'NumGrad',1);
    ratio = r.std(free)./reference.std(free);
    assert(r.EstimOpt.HessEstFix == 3 && all(isfinite(ratio)) && all(abs(ratio-1) < 0.05),...
        '%s, NumGrad = 1: HessEstFix used %g, %d of %d standard errors finite, ratio between %.3f and %.3f.',m{1},r.EstimOpt.HessEstFix,sum(isfinite(ratio)),numel(ratio),min(ratio),max(ratio));
    fprintf('HYBRID_NUMERICAL_GRADIENT_SE_PASS %s (SE ratio %.4f to %.4f)\n',m{1},min(ratio),max(ratio));

    r = run(F,'BActive',active,'lbfgs',true);
    ratio = r.std(free)./reference.std(free);
    assert(r.EstimOpt.HessEstFix == 5 && all(isfinite(ratio)) && all(abs(ratio-1) < 0.05) && abs(r.LL-reference.LL) < 1e-3,...
        '%s, L-BFGS: HessEstFix used %g, LL %.6f (reference %.6f), SE ratio between %.3f and %.3f.',m{1},r.EstimOpt.HessEstFix,r.LL,reference.LL,min(ratio),max(ratio));
    fprintf('HYBRID_LBFGS_SE_PASS %s (SE ratio %.4f to %.4f)\n',m{1},min(ratio),max(ratio));
end
G = hybrid_public_fixture('MIMIC');
r = run(hybrid_public_fixture('HMNL'),'lbfgs',true,'start',struct('MIMIC',struct('bhat',G.b0)));
assert(all(isfinite(r.std)) && r.exitf > 0,'HMNL from MIMIC results with L-BFGS: exit flag %g.',r.exitf);
fprintf('HMNL_LBFGS_AUXILIARY_MNL_PASS LL %.4f\n',r.LL);
end

function r = run(F,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
% 'lbfgs',true: L-BFGS. 'start',R: the fields of the struct R in Results_old and no b0.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; lbfgs = false; start = struct(F.field,struct('b0',F.b0));
for k = 1:2:numel(varargin)
    switch varargin{k}
        case 'lbfgs', lbfgs = varargin{k+1};
        case 'start', start = varargin{k+1};
        otherwise, E.(varargin{k}) = varargin{k+1};
    end
end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.Display = 'off'; O.OutputFcn = [];
if lbfgs, O.HessianApproximation = 'lbfgs'; end
for f = fieldnames(start)', R.(f{1}) = start.(f{1}); end
B_backup = [];
[~,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

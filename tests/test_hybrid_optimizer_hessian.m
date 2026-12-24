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
% In both cases the standard errors agree with the reference within 5%.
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
end
end

function r = run(F,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir;
for k = 1:2:numel(varargin), E.(varargin{k}) = varargin{k+1}; end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.Display = 'off'; O.OutputFcn = [];
R.(F.field).b0 = F.b0;
B_backup = [];
[~,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

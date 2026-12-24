function test_mimic_nonfinite_points
% Trial points without a finite likelihood in MIMIC (GMXL, HMNL, HMXL and LCMXL are in
% test_nonfinite_points, MXL in test_mxl_nonfinite_points).
%
% MIMIC starts from zero loadings and zero structural coefficients, where the
% gradient is almost zero, so the first steps of the optimizer are long and can reach
% points where the likelihood of some respondents underflows. Before the fix MIMIC ran
% with FunValCheck = 'on' and stopped there ("Supplied function ... returned NaN when
% evaluated; FMINUNC cannot continue"): in 7 of 40 data sets of the audit with the
% default starting values, in one of them also from the data-generating values.
% 1. Five such data sets (hybrid_public_fixture, 100 respondents, 20 draws): MIMIC
%    ends with a positive exit flag, reports the rejected points and reaches a
%    log-likelihood above the constants-only model and within 1 of the one obtained
%    from the data-generating values.
% 2. With equality constraints (ConstVarActive = 1, fmincon) it ends too and holds
%    the constrained parameter.
% 3. Starting values without a finite likelihood are the error MIMIC:NonFiniteStart.
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
cases = {{[0 2],2},{[0 2],3},{[0 2 2],3},{[2 2 2],3},{[0 1 2],7}};
rejected = zeros(1,numel(cases));
for k = 1:numel(cases)
    F = hybrid_public_fixture('MIMIC','mea',cases{k}{1},'seed',cases{k}{2},'NP',100);
    label = sprintf('indicators %s, seed %d',mat2str(cases{k}{1}),cases{k}{2});
    r = run(F,[]);
    t = run(F,F.b0);
    assert(r.exitf > 0 && isfinite(r.LL) && all(isfinite(r.bhat)),'%s: exit flag %g, LL %g.',label,r.exitf,r.LL);
    assert(r.LL > r.MIMIC0.LL && abs(r.LL-t.LL) < 1,'%s: LL %.4f from the default start, %.4f from the data-generating values, %.4f at constants only.',...
        label,r.LL,t.LL,r.MIMIC0.LL);
    rejected(k) = r.RejectedEvaluations+t.RejectedEvaluations;
    fprintf('MIMIC_REJECTED_POINTS_PASS %s: LL %.4f (%.4f from the data-generating values), %d point(s) rejected\n',label,r.LL,t.LL,rejected(k));
end
assert(all(rejected > 0),'Some of the data sets met no point without a finite likelihood: %s.',mat2str(rejected));

F = hybrid_public_fixture('MIMIC','mea',[0 2],'seed',2,'NP',100);
active = ones(1,numel(F.b0)); active(F.index.bstr(2)) = 0;
r = run(F,F.b0,'ConstVarActive',1,'BActive',active);
assert(r.exitf > 0 && r.bhat(F.index.bstr(2)) == F.b0(F.index.bstr(2)),'ConstVarActive = 1: exit flag %g, held parameter %.6f (start %.6f).',...
    r.exitf,r.bhat(F.index.bstr(2)),F.b0(F.index.bstr(2)));
fprintf('MIMIC_CONSTRAINED_PASS LL %.4f, %d point(s) rejected\n',r.LL,r.RejectedEvaluations);

bad = F.b0; bad(F.index.bmea(3)) = -40; % log of sigma of the OLS indicator
id = '';
try
    run(F,bad);
catch ex
    id = ex.identifier;
end
assert(strcmp(id,'MIMIC:NonFiniteStart'),'Non-finite start: expected the error MIMIC:NonFiniteStart, got "%s".',id);
fprintf('MIMIC_NONFINITE_START_PASS\n');
end

function r = run(F,b0,varargin)
% DataCleanDCE and MIMIC, quietly; b0 empty: the default starting values.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir;
for q = 1:2:numel(varargin), E.(varargin{q}) = varargin{q+1}; end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.Display = 'off'; O.OutputFcn = [];
if ~isempty(b0), R.MIMIC.b0 = b0; end
B_backup = [];
[~,r] = evalc('MIMIC(I,R,E,O)');
B_backup = [];
end

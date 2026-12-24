function test_hmnl_auxiliary_mnl(outDir)
% HMNL estimates an auxiliary MNL (the structural part of each latent variable as a
% covariate of the means) for its starting values when it is given MIMIC results
% and no HMNL.b0 (data of hybrid_public_fixture, two iterations).
% 1. That model is not the user's MNL: it prints no table and writes no results
%    file. Before the fix its Display option was misspelt (EstimOpt0.DISPLAY), so
%    with Display = 1 it replaced the file MNL_results_<project>.xlsx of the user's
%    own MNL.
% 2. Without structural covariates (INPUT.Xstr empty, as in DCE_DEMO) the latent
%    variables have no structural part: the auxiliary MNL is estimated without
%    them and their interactions start at zero. Before the fix the covariate was
%    0/0 and HMNL stopped with "Supplied function '@(B)LL_mnl_MATlike(...)' returned
%    NaN".
% 3. With BActive and covariates of the means the auxiliary MNL gets the elements
%    of BActive that belong to its own parameters. Before the fix it got the first
%    NVarA*(1+NLatent) elements and stopped with "Check no. of constraints".
% 4. With ConstVarActive = 1 the auxiliary MNL is estimated without fmincon: BActive alone
%    holds its parameters, if any. Before the fix it inherited ConstVarActive and stopped
%    ("Are there any constraints on model parameters") when the parameter held by BActive
%    was one of the structural or measurement equations.
%
%   test_hmnl_auxiliary_mnl          files in a new folder below tempdir
%   test_hmnl_auxiliary_mnl(outDir)
global B_backup %#ok<GVMIS>
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>

F = hybrid_public_fixture('HMNL');
G = hybrid_public_fixture('MIMIC');
E = F.EstimOpt; E.OutputDir = outDir; E.Display = 1; E.ProjectName = 'auxiliary';
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.MaxIterations = 2;
B_backup = [];
[~,R.MNL] = evalc('MNL(I,R,E,O)');
file = dir(fullfile(outDir,'MNL*auxiliary*.xlsx'));
assert(isscalar(file),'The MNL of the test wrote %d results files, expected one.',numel(file));
before = bytes(fullfile(outDir,file.name));
R.MIMIC = struct('bhat',G.b0);
B_backup = [];
[text,R.HMNL] = evalc('HMNL(I,R,E,O)');
B_backup = [];
assert(isfield(R.HMNL,'MNL_LV'),'HMNL did not take the route with the auxiliary MNL.');
assert(isequal(before,bytes(fullfile(outDir,file.name))),'The auxiliary MNL of HMNL replaced the results file of the user''s MNL (%s).',file.name);
assert(isscalar(dir(fullfile(outDir,'MNL*.xlsx'))) && isscalar(dir(fullfile(outDir,'HMNL*.xlsx'))),'Unexpected results files in %s.',outDir);
assert(numel(strfind(text,'LL at constant(s) only')) <= 1,'The table of the auxiliary MNL was printed.');
fprintf('HMNL_AUXILIARY_MNL_PASS (%s untouched)\n',file.name);

F = hybrid_public_fixture('HMNL','D',0);
G = hybrid_public_fixture('MIMIC','D',0);
r = run(F,G,[]);
assert(all(isfinite(r.b0_old)) && all(r.b0_old(F.index.bl) == 0),'No structural covariates: starting values %s.',mat2str(r.b0_old',3));
assert(r.exitf ~= -999 && isfinite(r.LL) && any(r.bhat(F.index.bl) ~= 0),'No structural covariates: exit flag %g, LL %g.',r.exitf,r.LL);
fprintf('HMNL_AUXILIARY_MNL_NO_STRUCTURAL_PASS LL %.4f\n',r.LL);

F = hybrid_public_fixture('HMNL','M',1);
G = hybrid_public_fixture('MIMIC','M',1);
active = ones(1,numel(F.b0)); active(1) = 0;
r = run(F,G,active);
assert(r.exitf ~= -999 && isfinite(r.LL) && r.bhat(1) == r.b0_old(1) && isequal(find(r.EstimOpt.BActive == 0),1),...
    'BActive with covariates of the means: exit flag %g, first parameter %.4f (start %.4f).',r.exitf,r.bhat(1),r.b0_old(1));
fprintf('HMNL_AUXILIARY_MNL_BACTIVE_PASS LL %.4f\n',r.LL);

F = hybrid_public_fixture('HMNL'); G = hybrid_public_fixture('MIMIC');
for held = [numel(F.b0) 1] % a measurement parameter, a coefficient of an attribute
    active = ones(1,numel(F.b0)); active(held) = 0;
    r = run(F,G,active,1);
    assert(r.exitf ~= -999 && isfinite(r.LL) && r.bhat(held) == r.b0_old(held) && isequal(find(r.EstimOpt.BActive == 0),held),...
        'ConstVarActive = 1, parameter %d held: exit flag %g, it moved from %.4f to %.4f.',held,r.exitf,r.b0_old(held),r.bhat(held));
end
fprintf('HMNL_AUXILIARY_MNL_CONSTRAINED_PASS LL %.4f\n',r.LL);
end

function r = run(F,G,active,constrained)
% HMNL without b0, with the data-generating MIMIC parameters as Results.MIMIC.bhat.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir;
if nargin > 3 && constrained, E.ConstVarActive = 1; end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.MaxIterations = 2; O.Display = 'off'; O.OutputFcn = [];
if ~isempty(active), E.BActive = active; end
R.MIMIC = struct('bhat',G.b0);
B_backup = [];
[~,r] = evalc('HMNL(I,R,E,O)');
B_backup = [];
end

function b = bytes(name)
fid = fopen(name,'r'); b = fread(fid,Inf,'*uint8'); fclose(fid);
end

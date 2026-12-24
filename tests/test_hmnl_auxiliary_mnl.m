function test_hmnl_auxiliary_mnl(outDir)
% HMNL estimates an auxiliary MNL (the latent variable as a covariate of the means)
% for its starting values when it is given MIMIC results and no HMNL.b0. That model
% is not the user's MNL: it prints no table and writes no results file. Before the
% fix its Display option was misspelt (EstimOpt0.DISPLAY), so with Display = 1 it
% replaced the file MNL_results_<project>.xlsx of the user's own MNL.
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
assert(~contains(text,'LL at constant(s) only') || numel(strfind(text,'LL at constant(s) only')) == 1,'The table of the auxiliary MNL was printed.');
fprintf('HMNL_AUXILIARY_MNL_PASS (%s untouched)\n',file.name);
end

function b = bytes(name)
fid = fopen(name,'r'); b = fread(fid,Inf,'*uint8'); fclose(fid);
end

function results = run_DCE_tests(selection,outDir)
%RUN_DCE_TESTS  Run the self-contained tests of the DCE package, report pass/fail.
%
%   run_DCE_tests              the fast tests (CPU only, no extra data)
%   run_DCE_tests('all')       the fast and the slow tests
%   run_DCE_tests('slow')      the slow tests only
%   run_DCE_tests('list')      list every test with its group; run nothing
%   run_DCE_tests('mxl')       fast and slow tests whose name contains 'mxl'
%   run_DCE_tests({'test_mnl_weights','test_vce_routing'})   exactly these tests
%   run_DCE_tests(selection,outDir)   folder for the files the tests write
%                              (default: a new folder below tempdir)
%   results = run_DCE_tests(...)      struct array with the fields name, group,
%                              passed, seconds and message
%
%   From the command line (exit code 0: all passed, 1: at least one failed):
%       matlab -batch "addpath('C:\path\to\DCE\tests'); run_DCE_tests"
%
%   Each test prints a line "PASS <name>" or "FAIL <name>" with its run time; a
%   summary follows. Called without an output argument, the function ends with
%   an error (identifier DCE:tests:Failed) when a test failed, so that a batch
%   run exits with a non-zero code. With an output argument it returns the
%   results instead and the caller decides.
%
%   This copy of DCE is put first on the MATLAB path for the run and the path
%   is restored afterwards. The Tools library (https://github.com/czaj/Tools)
%   must be on the path or be a folder named Tools next to the DCE folder.
%   The tests need the Optimization, Statistics and Machine Learning and
%   Parallel Computing toolboxes. Run them in a session without a parallel
%   pool (several tests insist on that). None of the tests listed as fast or
%   slow needs a GPU or a pool: for the time of the run the parallel preference
%   "automatically create a parallel pool" is switched off, as the tests do
%   themselves, and put back at the end. It is a saved preference, so check it
%   (parallel.Settings, Pool.AutoCreate) if MATLAB was killed during a run.
%
%   Groups (see the list in the code below):
%     fast      self-contained, from a second to eight minutes each on a desktop CPU
%               (35 minutes or more together on three threads; give names to run a part)
%     slow      self-contained, from two minutes to more than a quarter of an
%               hour each (5 tests)
%     external  need something that is not in the repository (a GPU, the code
%               of an earlier version, saved fits, data of a paper) and take
%               arguments; they are listed with the reason and never run here.
%               Their headers and MXL/*.md, Hybrid/VALIDATION.md and
%               VCE/VALIDATION.md say how to run them.

if nargin < 1 || isempty(selection), selection = 'fast'; end
if nargin < 2, outDir = ''; end

% name, group, call (d = folder for the files of this test) or the reason
tests = { ...
    'test_mnl_transformations',     'fast', @(d) test_mnl_transformations(); ...
    'test_mnl_weights',             'fast', @(d) test_mnl_weights(d); ...
    'test_mnl_options',             'fast', @(d) test_mnl_options(); ...
    'test_mxl_options',             'fast', @(d) test_mxl_options(); ...
    'test_mxl_distributions',       'slow', @(d) test_mxl_distributions(); ...
    'test_mxl_frozen_draws',        'fast', @(d) test_mxl_frozen_draws(d); ...
    'test_mxl_importance_sampling', 'fast', @(d) test_mxl_importance_sampling(d); ...
    'test_mxl_is_respondent',       'fast', @(d) test_mxl_is_respondent(d); ...
    'test_mxl_align_draws',         'fast', @(d) test_mxl_align_draws; ...
    'test_mxl_correlation_check',   'fast', @(d) test_mxl_correlation_check(d); ...
    'test_mxl_nonfinite_points',    'fast', @(d) test_mxl_nonfinite_points(d); ...
    'test_mxl_spike',               'slow', @(d) test_mxl_spike(d); ...
    'test_nonfinite_points',        'fast', @(d) test_nonfinite_points(); ...
    'test_output_fields',           'fast', @(d) test_output_fields(d); ...
    'test_random_stream',           'fast', @(d) test_random_stream(); ...
    'test_constraints',             'fast', @(d) test_constraints(); ...
    'test_all_models_common',       'fast', @(d) test_all_models_common(); ...
    'test_identification',          'fast', @(d) test_identification(); ...
    'test_standard_errors',         'fast', @(d) test_standard_errors(); ...
    'test_gmxl_options',            'fast', @(d) test_gmxl_options(); ...
    'test_lc_likelihood',           'fast', @(d) test_lc_likelihood(); ...
    'test_lc_options',              'fast', @(d) test_lc_options(); ...
    'test_lc_reporting',            'fast', @(d) test_lc_reporting(); ...
    'test_lc_bhhh_scores',          'fast', @(d) test_lc_bhhh_scores(); ...
    'test_lcmxl_options',           'fast', @(d) test_lcmxl_options(); ...
    'test_lml_options',             'fast', @(d) test_lml_options(); ...
    'test_gwmnl',                   'fast', @(d) test_gwmnl(); ...
    'test_draws_hessian_options',   'slow', @(d) test_draws_hessian_options(); ...
    'test_hessian_diagnostics',     'slow', @(d) test_hessian_diagnostics(d); ...
    'test_sim_diagnostics',         'slow', @(d) test_sim_diagnostics(d); ...
    'test_sobol_draws',             'fast', @(d) test_sobol_draws(d); ...
    'test_hlc_cutoff_output',       'fast', @(d) test_hlc_cutoff_output(d); ...
    'test_hlc_memory',              'fast', @(d) test_hlc_memory(false); ...
    'test_hlc_options',             'fast', @(d) test_hlc_options(); ...
    'test_hlc_reporting',           'fast', @(d) test_hlc_reporting(); ...
    'test_hmxl_fullcov2_report',    'fast', @(d) test_hmxl_fullcov2_report(d); ...
    'test_hmxl_importance_sampling','fast', @(d) test_hmxl_importance_sampling(d); ...
    'test_hybrid_auto',             'fast', @(d) test_hybrid_auto(); ...
    'test_hybrid_estimators',       'fast', @(d) test_hybrid_estimators(d); ...
    'test_hybrid_memory',           'fast', @(d) test_hybrid_memory(d,0); ...
    'test_hybrid_optimization',     'fast', @(d) test_hybrid_optimization(); ...
    'test_hybrid_public_options',   'fast', @(d) test_hybrid_public_options(d); ...
    'test_hybrid_rebase',           'fast', @(d) test_hybrid_rebase(); ...
    'test_hybrid_constraints',      'fast', @(d) test_hybrid_constraints(); ...
    'test_hybrid_data_handling',    'fast', @(d) test_hybrid_data_handling(); ...
    'test_hybrid_optimizer_hessian','fast', @(d) test_hybrid_optimizer_hessian(); ...
    'test_hybrid_options_checked',  'fast', @(d) test_hybrid_options_checked(); ...
    'test_hybrid_random_stream',    'fast', @(d) test_hybrid_random_stream(); ...
    'test_hybrid_starting_values',  'fast', @(d) test_hybrid_starting_values(); ...
    'test_hmnl_auxiliary_mnl',      'fast', @(d) test_hmnl_auxiliary_mnl(d); ...
    'test_hmxl_scores',             'fast', @(d) test_hmxl_scores(); ...
    'test_hybrid_identification',   'fast', @(d) test_hybrid_identification(d); ...
    'test_mimic_nonfinite_points',  'fast', @(d) test_mimic_nonfinite_points(); ...
    'test_mdcev_mmdcev',            'fast', @(d) test_mdcev_mmdcev(); ...
    'test_mdcev_options',           'fast', @(d) test_mdcev_options([],d); ...
    'test_mdcev_reference',         'fast', @(d) test_mdcev_reference(); ...
    'test_mdcev_random_stream',     'fast', @(d) test_mdcev_random_stream(); ...
    'test_vce_estimators',          'fast', @(d) test_vce_estimators(d); ...
    'test_vce_routing',             'fast', @(d) test_vce_routing(); ...
    'test_mxl_extended',            'external', 'compares with an earlier version taken from the git history (needs git and a full clone); opens a pool by default'; ...
    'test_mxl_covariates',          'external', 'needs a folder with the likelihood of an earlier version (LL_mxl_baseline.m)'; ...
    'test_mxl_memory',              'external', 'needs an earlier version and, for most cases, the replication data of a paper'; ...
    'test_mxl_gpu',                 'external', 'needs a GPU and the cases saved by test_mxl_extended'; ...
    'test_mxl_gpu_auto',            'external', 'needs the cases saved by test_mxl_extended; opens a pool'; ...
    'test_mxl_gpu_estimate',        'external', 'needs a GPU and a saved case of a paper'; ...
    'test_hybrid_gpu',              'external', 'needs a GPU and saved cases'; ...
    'test_hybrid_mining',           'external', 'needs a saved fit'; ...
    'test_vce_demand',              'external', 'needs a folder with the demand functions of an earlier version (VCE/VALIDATION.md)'; ...
    'test_vce_memory',              'external', 'needs a folder with the likelihoods of an earlier version (VCE/VALIDATION.md)'; ...
    'test_vce_saved',               'external', 'needs saved results and the likelihoods of an earlier version'; ...
    'test_vce_gpu',                 'external', 'needs a GPU and saved cases'};
names = tests(:,1)'; groups = tests(:,2)';
listing = dir(fullfile(fileparts(mfilename('fullpath')),'test_*.m')); unlisted = setdiff(erase({listing.name},'.m'),names);
if ~isempty(unlisted)
    warning('DCE:tests:NotListed','Test files that are not in the list of run_DCE_tests and are never run: %s.',strjoin(unlisted,', '))
end
runnable = ~strcmp(groups,'external');

if ischar(selection) || isstring(selection)
    selection = char(selection);
    switch lower(selection)
        case 'list'
            fprintf('%-30s %-9s %s\n','test','group','note');
            for i = 1:numel(names)
                note = ''; if ~runnable(i), note = tests{i,3}; end
                fprintf('%-30s %-9s %s\n',names{i},groups{i},note);
            end
            if nargout > 0, results = struct('name',names,'group',groups,'passed',[],'seconds',[],'message',''); end
            return
        case 'fast', chosen = strcmp(groups,'fast');
        case 'slow', chosen = strcmp(groups,'slow');
        case 'all',  chosen = runnable;
        otherwise
            chosen = runnable & contains(lower(names),lower(selection));
            if ~any(chosen)
                error('DCE:tests:UnknownTest','No test that can be run here has a name containing ''%s''. See run_DCE_tests(''list'').',selection);
            end
    end
else
    selection = cellstr(selection);
    [known,where] = ismember(selection,names);
    if ~all(known)
        error('DCE:tests:UnknownTest','Unknown test(s): %s. See run_DCE_tests(''list'').',strjoin(selection(~known),', '));
    end
    if ~all(runnable(where))
        error('DCE:tests:ExternalTest','These tests need arguments and cannot be run from here: %s. See run_DCE_tests(''list'').',strjoin(selection(~runnable(where)),', '));
    end
    chosen = false(size(names)); chosen(where) = true;
end

% this copy of DCE first on the path; Tools from the path or from next to DCE
testDir = fileparts(mfilename('fullpath'));
repo = fileparts(testDir);
oldPath = path;
restorePath = onCleanup(@() path(oldPath));
folders = dir(repo);
folders = folders([folders.isdir] & ~startsWith({folders.name},'.'));
for i = 1:numel(folders)
    addpath(genpath(fullfile(repo,folders(i).name)));
end
if exist('DataCleanDCE','file') ~= 2
    toolsDir = fullfile(fileparts(repo),'Tools');
    if exist(fullfile(toolsDir,'DataCleanDCE.m'),'file') == 2
        addpath(genpath(toolsDir));
    else
        error('DCE:tests:ToolsMissing','The Tools library (https://github.com/czaj/Tools) is not on the MATLAB path and there is no folder %s.',toolsDir);
    end
end
% no test may open a parallel pool by itself: several of them need a session
% without one, and a parfor in a likelihood would otherwise start it
if ~isempty(gcp('nocreate'))
    error('DCE:tests:PoolOpen','A parallel pool is open. Close it (delete(gcp(''nocreate''))) or use a new MATLAB session.');
end
poolSettings = parallel.Settings;
autoCreate = poolSettings.Pool.AutoCreate;
poolSettings.Pool.AutoCreate = false; % a saved preference: restored below
restoreAutoCreate = onCleanup(@() setAutoCreate(poolSettings,autoCreate));
if isempty(outDir)
    outDir = fullfile(tempdir,['DCE_tests_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);
end
if ~isfolder(outDir), mkdir(outDir); end
listing = dir(outDir); outDir = listing(1).folder; % absolute path

fprintf('DCE tests: %d selected\n',nnz(chosen));
fprintf('DCE:    %s\n',fileparts(fileparts(which('MNL'))));
fprintf('Tools:  %s\n',fileparts(which('DataCleanDCE')));
fprintf('Output: %s\n',outDir);
fprintf('MATLAB: %s\n\n',version);

chosen = find(chosen);
results = struct('name',names(chosen),'group',groups(chosen),'passed',false,'seconds',NaN,'message','');
startDir = pwd;
for k = 1:numel(chosen)
    name = names{chosen(k)}; call = tests{chosen(k),3};
    fprintf('===== RUN  %s (%d of %d) =====\n',name,k,numel(chosen));
    figuresBefore = findall(groot,'Type','figure');
    diaryBefore = get(0,'Diary');
    warningsBefore = warning;
    randomBefore = rng;
    timer = tic;
    try
        call(fullfile(outDir,name));
        results(k).passed = true;
    catch err
        results(k).message = regexprep(err.message,'\s+',' ');
        report = getReport(err,'extended','hyperlinks','off');
    end
    results(k).seconds = toc(timer);
    % leave the session as it was
    cd(startDir);
    delete(setdiff(findall(groot,'Type','figure'),figuresBefore));
    if strcmp(diaryBefore,'off'), diary off; end
    warning(warningsBefore);
    rng(randomBefore);
    if results(k).passed
        fprintf('===== PASS %s (%.1f s) =====\n\n',name,results(k).seconds);
    else
        fprintf('%s\n',report);
        fprintf('===== FAIL %s (%.1f s) =====\n\n',name,results(k).seconds);
    end
end

failed = ~[results.passed];
fprintf('----- DCE tests: %d passed, %d failed, %.0f s -----\n',nnz(~failed),nnz(failed),sum([results.seconds]));
for k = 1:numel(results)
    if results(k).passed, state = 'PASS'; else, state = 'FAIL'; end
    fprintf('%s  %-30s %7.1f s  %s\n',state,results(k).name,results(k).seconds,results(k).message);
end
if ~isempty(unlisted), fprintf('Not run, because not in the list of run_DCE_tests: %s\n',strjoin(unlisted,', ')); end
if any(failed)
    summary = sprintf('%d of %d DCE tests failed: %s',nnz(failed),numel(results),strjoin({results(failed).name},', '));
    if nargout == 0
        error('DCE:tests:Failed','%s',summary);
    end
    fprintf('%s\n',summary);
else
    fprintf('All selected DCE tests passed.\n');
end
if nargout == 0, clear results, end
end

function setAutoCreate(poolSettings,value)
poolSettings.Pool.AutoCreate = value;
end

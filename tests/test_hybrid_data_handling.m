function test_hybrid_data_handling(parts)
% How MIMIC, HMNL and HMXL prepare the indicators and the covariates
% (through DataCleanDCE and the entry functions, data of hybrid_public_fixture).
%
% 'categories'  An MNL-type indicator (MeaSpecMatrix = 1) whose codes are not 1..C,
%               with respondents whose first choice task is missing: the likelihood
%               gets the categories 1..C for everybody. Before the fix the codes of
%               those respondents were left as they were (0 1 2 3 5 for the codes
%               0, 2, 5): MIMIC stopped in LL_hmnl0, HMNL and HMXL returned
%               exitf = -999.
% 'null'        The log-likelihood of the measurement model at constants only
%               (Results.MIMIC0.LL, part of "LL at constant(s) only" and of
%               McFadden's pseudo-R2) covers all respondents. Before the fix HMNL and
%               HMXL left out those whose first row is missing.
% 'weights'     With weights (INPUT.W) that log-likelihood is weighted like the
%               log-likelihood of the model and of the constants-only MNL it is added
%               to. Before the fix it ignored the weights.
% 'norm'        EstimOpt.StrNorm and EstimOpt.MeaExpNorm with ones and zeros
%               standardise the marked covariates and leave the others as they are.
%               Before the fix HMXL stopped with a size mismatch (HMNL and MIMIC
%               were right).
% 'mnl0'        HMNL and HMXL called with a Results_old that holds starting values
%               but not MNL0 (the constants-only MNL that DataCleanDCE returns) finish
%               and return the estimates; LL0 is NaN and the fit statistics are left
%               out of the table. Before the fix they stopped after the estimation
%               ("Unrecognized field name "MNL0""), although the code that fills the
%               table already allowed for a missing MNL0.
%
%   test_hybrid_data_handling          all parts
%   test_hybrid_data_handling('null')  one part (or a cell array of parts)
if nargin < 1 || isempty(parts), parts = {'categories','null','weights','norm','mnl0'}; end
if ischar(parts), parts = {parts}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
models = {'MIMIC','HMNL','HMXL'};

if ismember('categories',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'mea',[1 0],'codes',[0 2 5],'missFirst',12);
        r = run(F,1);
        levels = unique(r.INPUT.Xmea(:,1))';
        assert(isequal(levels,1:3),'%s: categories of the MNL indicator are %s, expected 1 2 3.',m{1},mat2str(levels));
        assert(r.exitf ~= -999 && isfinite(r.LL),'%s: no finite likelihood with an MNL indicator coded 0, 2, 5.',m{1});
        G = hybrid_public_fixture(m{1},'mea',[1 0],'codes',[1 2 3],'missFirst',12);
        s = run(G,1);
        assert(abs(r.LL-s.LL) < 1e-8*abs(s.LL),'%s: LL %.8f with codes 0, 2, 5 and %.8f with codes 1, 2, 3.',m{1},r.LL,s.LL);
        fprintf('HYBRID_CATEGORIES_PASS %s LL %.6f\n',m{1},r.LL);
    end
end

if ismember('null',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'mea',[0 2],'missFirst',15);
        r = run(F,1);
        y = F.raw.Ymea;
        expected = sum(log(normpdf(y(:,1),mean(y(:,1)),std(y(:,1),1))));
        for level = unique(y(:,2))'
            n = sum(y(:,2) == level); expected = expected+n*log(n/numel(y(:,2)));
        end
        assert(abs(r.MIMIC0.LL-expected) < 1e-4,'%s: MIMIC0.LL is %.6f, the constants-only measurement model of all %d respondents gives %.6f.',...
            m{1},r.MIMIC0.LL,F.EstimOpt.NP,expected);
        fprintf('HYBRID_NULL_MEASUREMENT_PASS %s LL0 %.6f\n',m{1},r.MIMIC0.LL);
    end
end

if ismember('weights',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'mea',[0 2],'weights',1);
        r = run(F,1);
        y = F.raw.Ymea; w = F.raw.W;
        mu = sum(w.*y(:,1))/sum(w); sigma = sqrt(sum(w.*(y(:,1)-mu).^2)/sum(w));
        expected = sum(w.*log(normpdf(y(:,1),mu,sigma)));
        for level = unique(y(:,2))'
            n = sum(w(y(:,2) == level)); expected = expected+n*log(n/sum(w));
        end
        assert(abs(r.MIMIC0.LL-expected) < 1e-4,'%s: MIMIC0.LL is %.6f, the weighted constants-only measurement model gives %.6f.',...
            m{1},r.MIMIC0.LL,expected);
        fprintf('HYBRID_NULL_WEIGHTS_PASS %s LL0 %.6f\n',m{1},r.MIMIC0.LL);
    end
end

if ismember('norm',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'Q',2);
        r = run(F,1,'StrNorm',[1 0],'MeaExpNorm',[0 1]);
        x = F.raw.Xstr; z = F.raw.Xexp;
        expectedX = [(x(:,1)-mean(x(:,1)))/std(x(:,1)),x(:,2)];
        expectedZ = [z(:,1),(z(:,2)-mean(z(:,2)))/std(z(:,2))];
        assert(max(abs(r.INPUT.Xstr-expectedX),[],'all') < 1e-12,'%s: StrNorm = [1 0] did not standardise the first structural covariate only.',m{1});
        assert(max(abs(r.INPUT.Xmea_exp-expectedZ),[],'all') < 1e-12,'%s: MeaExpNorm = [0 1] did not standardise the second measurement covariate only.',m{1});
        assert(r.exitf ~= -999 && isfinite(r.LL),'%s: no finite likelihood.',m{1});
        fprintf('HYBRID_PARTIAL_NORMALISATION_PASS %s LL %.6f\n',m{1},r.LL);
    end
end

if ismember('mnl0',parts)
    for m = {'HMNL','HMXL'}
        F = hybrid_public_fixture(m{1});
        r = run(F,1,'noMNL0',true);
        assert(isnan(r.LL0) && isfinite(r.LL) && numel(r.bhat) == numel(F.b0) && isfield(r,'std'),'%s without MNL0: incomplete results.',m{1});
        fprintf('HYBRID_WITHOUT_MNL0_PASS %s LL %.6f\n',m{1},r.LL);
    end
end
end

function r = run(F,iterations,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
% 'noMNL0',true: Results_old without the constants-only MNL.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; noMNL0 = false;
for k = 1:2:numel(varargin)
    if strcmp(varargin{k},'noMNL0'), noMNL0 = varargin{k+1}; else, E.(varargin{k}) = varargin{k+1}; end
end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
if noMNL0, R = rmfield(R,'MNL0'); end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
R.(F.field).b0 = F.b0;
B_backup = [];
[~,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

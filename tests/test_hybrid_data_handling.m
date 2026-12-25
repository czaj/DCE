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
%               table already allowed for a missing MNL0. The table of MIMIC, which
%               does not use MNL0, has the fit statistics without it, too.
% 'unused'      The rows of a choice task without an answer (MissingInd = 1) do not
%               count, whatever they hold: NaN in all their columns, for the first or the
%               last task of 15 respondents, gives the results of the same data with the
%               values in place. Before the fix an indicator that was NaN only there was
%               missing for the whole respondent (OLS and ordered probit, without a
%               message) or stopped the model (the other types), and NaN in the
%               structural covariates of the first task stopped it.
% 'normsize'    EstimOpt.StrNorm or MeaExpNorm of a wrong length: the covariates are left
%               as they are, as the printed message says. Before the fix the vector was
%               used after the message: an indexing error, or some of the covariates
%               standardised.
% 'count'       A parameter without curvature (here the coefficients of a covariate that is
%               zero for everybody) is estimated, without a standard error, and counts
%               in k, AIC/n and BIC/n, as in MXL. Before the fix it did not.
% 'nolatent'    With one latent variable an indicator that it does not enter (a zero in
%               EstimOpt.MeaMatrix) adds its own log-likelihood to that of the model
%               without it, for every measurement type, with and without covariates.
%               Before the fix some types stopped with "Arrays have incompatible sizes" (OLS
%               and counts without covariates, ordered probit with one covariate), since
%               the block likelihoods of October 2026.
% 'ownnull'     HMXL computes the constants-only measurement model from its own indicators
%               and weights. Before the fix it took the log-likelihood of the HMNL (or
%               HMXL_d) found in Results, whatever its indicators were.
% 'messages'    The output says for how many respondents an indicator is missing, and which
%               structural covariate or covariate of the measurement equations has NaN
%               or Inf (then the model stops). Before the fix nothing was said about the
%               indicators and the covariates of the measurement equations, and HMXL
%               said nothing about the structural ones.
% 'novariation' A structural covariate and a covariate of the measurement equations that are
%               the same for all respondents: the model says so, runs and reports their
%               coefficients without standard errors. Before the fix HMNL and HMXL divided
%               by a standard deviation of zero and stopped with a message about finite
%               values; MIMIC ran, without a word. The other parameters have the standard
%               errors of the model without these covariates, also when the value is not
%               exact in binary (0.1): its computed standard deviation is about 1e-17, not
%               zero, and no parameter had a standard error. The same with a structural
%               covariate that is not standardised (StrNorm = 0), and with
%               HessEstFix = 0 when the coefficients start at zero, as they do by default:
%               fminunc cannot difference a parameter that is exactly zero (NaN).
% 'manyindicators' 21 indicators, the first one zero-inflated Poisson: the results of its count
%               part are in Results.Xmea2_1 and in the table. Before the fix they were
%               stored as Results.Xmea21 and overwritten by those of indicator 21, and the
%               table showed indicator 21 in their place. With fewer indicators the field
%               is Xmea21 as before.
% 'labels'      the table shows the names of the latent variables (EstimOpt.NamesLV) in every
%               equation and says which draws were used, also with Draws = 7 (MLHS). Before
%               the fixes the measurement equations of MIMIC and the scale covariates of HMNL
%               and HMXL said "LV 1", and the row "Simulation with" was empty for MLHS.
%
%   test_hybrid_data_handling          all parts
%   test_hybrid_data_handling('null')  one part (or a cell array of parts)
if nargin < 1 || isempty(parts), parts = {'categories','null','weights','norm','mnl0','unused','normsize','count','nolatent','ownnull','messages','novariation','manyindicators','labels'}; end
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
    folder = tempname; mkdir(folder); removeFolder = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
    r = run(hybrid_public_fixture('MIMIC'),1,'noMNL0',true,'Display',1,'OutputDir',folder);
    row = find(strcmp(r.R_out(:,1),'LL at convergence'));
    assert(isscalar(row) && isequal(r.R_out{row,2},r.LL) && isequal(r.R_out{row+1,2},r.MIMIC0.LL),'MIMIC without MNL0: no fit statistics in the table.');
    fprintf('MIMIC_TABLE_WITHOUT_MNL0_PASS\n');
end

if ismember('unused',parts)
    for m = models
        for mea = {[0 2],[1 3]}
            for task = [1 4]
                F = hybrid_public_fixture(m{1},'mea',mea{1},'Q',1);
                rows = F.EstimOpt.NAlt*F.EstimOpt.NCT; out = false(rows,F.EstimOpt.NP);
                out((task-1)*F.EstimOpt.NAlt+(1:F.EstimOpt.NAlt),1:15) = true;
                F.INPUT.Y(out) = NaN; F.INPUT.MissingInd = double(out(:));
                G = F;
                for f = {'Xa','Xstr','Xmea','Xmea_exp'}, G.INPUT.(f{1})(out(:),:) = NaN; end
                a = run(F,1); b = run(G,1);
                label = sprintf('%s, indicators %s, task %d not answered',m{1},mat2str(mea{1}),task);
                assert(isequal(b.INPUT.Xmea,a.INPUT.Xmea) && ~any(b.EstimOpt.MissingIndMea,'all'),'%s: NaN in rows that are not used changed the indicators (%d missing).',label,nnz(b.EstimOpt.MissingIndMea));
                assert(isequal(a.LL,b.LL) && isequal(a.bhat,b.bhat),'%s: LL %.8f with the values in place, %.8f with NaN there.',label,a.LL,b.LL);
            end
        end
        fprintf('HYBRID_UNUSED_ROWS_PASS %s\n',m{1});
    end
end

if ismember('normsize',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'Q',2);
        for wrong = {[1 0 1],[1 1 1]}
            r = run(F,1,'StrNorm',wrong{1},'MeaExpNorm',wrong{1});
            assert(isequal(r.INPUT.Xstr,F.raw.Xstr) && isequal(r.INPUT.Xmea_exp,F.raw.Xexp),'%s: covariates changed although the length of StrNorm and MeaExpNorm is wrong.',m{1});
        end
        fprintf('HYBRID_NORMALISATION_LENGTH_PASS %s\n',m{1});
    end
end

if ismember('count',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'Q',1);
        F.INPUT.Xmea_exp(:) = 0;
        r = run(F,2,'MeaExpNorm',0,'HessEstFix',5);
        flat = F.index.bmea([3 6]); % the covariate in the OLS and in the ordered probit equation
        assert(all(isnan(r.std(flat))) && isequal(r.bhat(flat),F.b0(flat)) && r.stats(9) == numel(F.b0),...
            '%s: k = %g for %d estimated parameters, two of them without curvature.',m{1},r.stats(9),numel(F.b0));
        fprintf('HYBRID_PARAMETER_COUNT_PASS %s (k = %g)\n',m{1},r.stats(9));
    end
end

if ismember('nolatent',parts)
    for m = models
        for q = 0:1
            G = hybrid_public_fixture(m{1},'mea',[0 2],'Q',q); s = run(G,0);
            for type = 0:4
                if ~strcmp(m{1},'MIMIC') && type ~= 2*q, continue, end % the same likelihood code: all types once, in MIMIC
                F = hybrid_public_fixture(m{1},'mea',[0 2 type],'Q',q);
                block = F.b0(numel(G.b0)+1:end); y = F.raw.Ymea(:,3);
                z = zeros(numel(y),1); if q, x = F.raw.Xexp; z = (x-mean(x))/std(x); end
                switch type % loadings of the third indicator, its log-likelihood without a latent variable
                    case 0, loading = 2; b = block([1 3:end]); f = normpdf(y,b(1)+z*sum(b(1+(1:q))),exp(b(end)));
                    case 1
                        loading = [2 4+q]; b = block; b(loading) = []; u = [zeros(size(z)),b(1)+z*sum(b(1+(1:q))),b(2+q)+z*sum(b(2+q+(1:q)))];
                        p = exp(u)./sum(exp(u),2); f = p(sub2ind(size(p),(1:numel(y))',y));
                    case 2
                        loading = 1; b = block(2:end); alpha = [-Inf;cumsum([b(1+q);exp(b(2+q:end))]);Inf]; fit = z*sum(b(1:q));
                        f = normcdf(alpha(y+1)-fit)-normcdf(alpha(y)-fit);
                    case {3,4}
                        loading = 2; b = block([1 3:end]); mu = exp(b(1)+z*sum(b(1+(1:q)))); f = poisspdf(y,mu);
                        if type == 4, theta = exp(b(end)); f = nbinpdf(y,theta,theta./(theta+mu)); end
                end
                F.b0(numel(G.b0)+loading) = [];
                r = run(F,0,'MeaMatrix',[1 1 0]);
                assert(abs(r.LL-s.LL-sum(log(f))) < 1e-8*abs(r.LL) && all(isfinite(r.g)),...
                    '%s, third indicator of type %d without a latent variable, %d covariate(s): it adds %.8f to the log-likelihood, expected %.8f.',m{1},type,q,r.LL-s.LL,sum(log(f)));
            end
        end
        fprintf('HYBRID_INDICATOR_WITHOUT_LATENT_PASS %s\n',m{1});
    end
end

if ismember('ownnull',parts)
    F = hybrid_public_fixture('HMXL');
    a = run(F,0); b = run(F,0,'old',struct('HMNL',struct('MIMIC0',struct('LL',-1))));
    assert(isequal(a.MIMIC0.LL,b.MIMIC0.LL),'HMXL took the log-likelihood of the measurement model from Results.HMNL (%g instead of %.4f).',b.MIMIC0.LL,a.MIMIC0.LL);
    fprintf('HMXL_OWN_NULL_MEASUREMENT_PASS LL0 %.4f\n',a.MIMIC0.LL);
end

if ismember('messages',parts)
    for m = models
        rows = 12; % of one respondent, 3 alternatives x 4 tasks
        F = hybrid_public_fixture(m{1},'Q',1); F.INPUT.Xmea(1:5*rows,2) = NaN;
        [r,text] = run(F,1);
        assert(contains(text,'Measurement variable 2 is missing for 5 of 60 respondents') && sum(r.EstimOpt.MissingIndMea(:,2)) == 5,'%s: no message about the missing indicator.',m{1});
        for f = {'Xstr','Xmea_exp'}
            F = hybrid_public_fixture(m{1},'Q',1); F.INPUT.(f{1})(1:rows,1) = NaN;
            [r,text] = run(F,1); expected = {'Structural variable 1 contains NaN','Covariate 1 of the measurement equations contains NaN'};
            assert(contains(text,expected{1+strcmp(f{1},'Xmea_exp')}) && isa(r,'MException'),'%s: NaN in %s: no message, or the model did not stop.',m{1},f{1});
        end
        fprintf('HYBRID_MESSAGES_PASS %s\n',m{1});
    end
end

if ismember('novariation',parts)
    for m = models
        F = hybrid_public_fixture(m{1},'Q',1); F.INPUT.Xstr(:,2) = 3; F.INPUT.Xmea_exp(:) = 3;
        [r,text] = run(F,2,'HessEstFix',5);
        if isa(r,'MException'), rethrow(r); end
        flat = [F.index.bstr(2),F.index.bmea([3 6])];
        assert(r.exitf ~= -999 && isfinite(r.LL) && all(isnan(r.std(flat))),'%s: exit flag %g, standard errors %s for coefficients that cannot be estimated.',m{1},r.exitf,mat2str(r.std(flat)',3));
        assert(contains(text,'Structural variable 2 is the same') && contains(text,'Covariate 1 of the measurement equations is the same'),'%s: no message about covariates without variation.',m{1});
        F = hybrid_public_fixture(m{1},'Q',1,'NP',200); others = setdiff(1:numel(F.b0),flat); % enough respondents for standard errors at the data-generating values
        F.INPUT.Xstr(:,2) = 3; F.INPUT.Xmea_exp(:) = 3; r = run(F,0,'HessEstFix',5);
        F.INPUT.Xstr(:,2) = 0.1; F.INPUT.Xmea_exp(:) = 0.1; s = run(F,0,'HessEstFix',5);
        assert(all(isfinite(r.std(others))) && isequal(s.LL,r.LL) && isequaln(s.std,r.std),...
            '%s: %d of the %d other parameters have no standard error with 3 for everybody, %d with 0.1.',m{1},sum(isnan(r.std(others))),numel(others),sum(isnan(s.std(others))));
        s = run(F,0,'HessEstFix',5,'StrNorm',[1 0]);
        assert(isequal(s.LL,r.LL) && isequaln(s.std,r.std),'%s: %d of the %d other parameters have no standard error with a structural covariate that is not standardised.',...
            m{1},sum(isnan(s.std(others))),numel(others));
        F.b0(flat) = 0; r = run(F,0,'HessEstFix',5); s = run(F,0,'HessEstFix',0);
        assert(all(isfinite(r.std(others))) && isequaln(s.std,r.std) && s.EstimOpt.HessEstFix == 5,...
            '%s: %d of the %d other parameters have no standard error with HessEstFix = 0 and the coefficients without effect at zero.',m{1},sum(isnan(s.std(others))),numel(others));
        fprintf('HYBRID_NO_VARIATION_PASS %s\n',m{1});
    end
end

if ismember('manyindicators',parts)
    folder = tempname; mkdir(folder); removeFolder = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
    for m = models
        for I = [2 21]
            F = hybrid_public_fixture(m{1},'mea',[3 zeros(1,I-1)]); first = F.index.bmea(1);
            F.EstimOpt.MeaSpecMatrix(1) = 5; F.b0 = [F.b0(1:first-1);-1;0.2;F.b0(first:end)];
            r = run(F,0,'HessEstFix',5,'Display',1,'OutputDir',folder);
            if I == 2, field = 'Xmea21'; else, field = 'Xmea2_1'; end
            assert(isfield(r,field) && isequal(r.(field)(:,1),r.bhat(first+(2:3))) && isequal(r.(sprintf('Xmea%d',I))(:,1),r.bhat(end-2:end)),...
                '%s with %d indicators: Results has no field %s with the count part of the first one.',m{1},I,field);
            assert(sum(strcmp(r.R_out(:),'Poisson model')) == 1,'%s with %d indicators: the count part of the first one is not in the table.',m{1},I);
        end
        fprintf('HYBRID_MANY_INDICATORS_PASS %s\n',m{1});
    end
end

if ismember('labels',parts)
    folder = tempname; mkdir(folder); removeFolder = onCleanup(@() rmdir(folder,'s')); %#ok<NASGU>
    for m = models
        F = hybrid_public_fixture(m{1},'mea',[0 1 2 3 4],'ScaleLV',double(~strcmp(m{1},'MIMIC')));
        r = run(F,0,'HessEstFix',5,'Display',1,'OutputDir',folder,'NamesLV',{'Attitude'},'Draws',7);
        text = r.R_out(cellfun(@ischar,r.R_out));
        expected = 1+6+2*~strcmp(m{1},'MIMIC'); % structural equation; five indicators, the MNL one with two equations; interactions and scale
        assert(~any(contains(text,'LV 1')) && sum(strcmp(text,'Attitude')) == expected,'%s: the latent variable has its name %d times in the table, expected %d.',...
            m{1},sum(strcmp(text,'Attitude')),expected);
        assert(any(contains(text,'20 modified Latin hypercube (MLHS) draws')),'%s: the table does not name the MLHS draws.',m{1});
        fprintf('HYBRID_LABELS_PASS %s\n',m{1});
    end
end
end

function [r,text] = run(F,iterations,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
% 'noMNL0',true: Results_old without the constants-only MNL. 'old',R: the fields of the
% struct R added to Results_old. With two outputs an error of the model is returned as r
% (text is the output up to it).
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; noMNL0 = false; old = struct();
for k = 1:2:numel(varargin)
    switch varargin{k}
        case 'noMNL0', noMNL0 = varargin{k+1};
        case 'old', old = varargin{k+1};
        otherwise, E.(varargin{k}) = varargin{k+1};
    end
end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
if noMNL0, R = rmfield(R,'MNL0'); end
for f = fieldnames(old)', R.(f{1}) = old.(f{1}); end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
R.(F.field).b0 = F.b0;
B_backup = [];
if nargout > 1
    text = evalc('try, r = feval(F.model,I,R,E,O); catch r, end');
else
    [~,r] = evalc('feval(F.model,I,R,E,O)');
end
B_backup = [];
end

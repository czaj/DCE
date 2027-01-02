function [EstimOpt,b0,check] = mxl_correlated(INPUT,Results_old,EstimOpt,b0,model)
% Which random coefficients of MXL and HMXL with FullCov = 1 are correlated, before the estimation.
%
%   EstimOpt.Correlated         numbers of the random coefficients that are correlated with each other; the others are independent ([]: all are correlated, 0: none)
%   EstimOpt.CorrelationCheck   1 (default): a warning when the data are not enough for these correlations (mxl_correlation_check.m); the model is estimated all the same
%                               2: the model is then estimated with the correlations for which the data are enough
%                               0: no check
%
%   b0      starting values, one set in every column: the correlations that are left out become zero, and BActive holds them there
%   check   the result of mxl_correlation_check.m, and its Summary for the results file; [] without a check
K = EstimOpt.NVarA; check = []; random = find(EstimOpt.Dist(:) ~= -1); chosen = random;
if ~isfield(EstimOpt,'CorrelationCheck') || isempty(EstimOpt.CorrelationCheck), EstimOpt.CorrelationCheck = 1; end
if ~(isscalar(EstimOpt.CorrelationCheck) && ismember(EstimOpt.CorrelationCheck,[0 1 2])), error([model ':CorrelationCheck'],'EstimOpt.CorrelationCheck must be 0, 1 or 2; it is %s.',mat2str(EstimOpt.CorrelationCheck)), end
if isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    chosen = EstimOpt.Correlated; if islogical(chosen) && numel(chosen) == K, chosen = find(chosen); end, chosen = unique(double(chosen(:))); if isequal(chosen,0), chosen = zeros(0,1); end
    if isscalar(chosen) || any(~ismember(chosen,random)), error([model ':Correlated'],['EstimOpt.Correlated must have the numbers of two or more random coefficients (1 to %d, not those with Dist = -1), ', ...
            'or be 0 for none; it is %s.'],K,mat2str(EstimOpt.Correlated)), end
end
[row,column] = find(tril(true(K))); element = K+(1:numel(row))'; inside = row ~= column & ismember(row,chosen) & ismember(column,chosen); P = size(b0,1);
if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive), EstimOpt.BActive = ones(1,P); end

why = '';
if EstimOpt.CorrelationCheck > 0 && numel(chosen) > 1
    if ~all(ismember(EstimOpt.Dist,[-1 0 1])), why = 'is for normal and lognormal coefficients only';
    elseif (isfield(EstimOpt,'NVarNLT') && EstimOpt.NVarNLT > 0) || (isfield(EstimOpt,'Spike') && any(EstimOpt.Spike)) || (isfield(EstimOpt,'ExpB') && ~isempty(EstimOpt.ExpB)), why = 'does not know transformed variables, probability masses and ExpB';
    elseif any(EstimOpt.BActive(element(inside)) == 0), why = 'does not know correlations held by BActive (use EstimOpt.Correlated)';
    else
        data = INPUT; if isfield(data,'XXm'), data = rmfield(data,'XXm'); end % it could be left from an earlier estimation
        E = EstimOpt; d = element(row == column); E.Dist(EstimOpt.BActive(d) == 0 & b0(d,1)' == 0) = -1; % standard deviations held at zero
        if EstimOpt.Display ~= 0, fprintf('Checking whether the data are enough for the correlations of the coefficients (a few seconds, with many coefficients a minute) ...\n'), end
        try, check = mxl_correlation_check(data,E,first(INPUT,Results_old,EstimOpt,b0,model),chosen); catch problem, why = ['stopped with an error: ' problem.message]; end % the estimation does not depend on it
    end
end
if ~isempty(why) && EstimOpt.Display ~= 0, fprintf('The check whether the data are enough for the correlations (EstimOpt.CorrelationCheck) %s.\n',why), end
if ~isempty(check)
    few = check.Correlated; counts = sprintf('about %g of %d directions in the covariance matrix',check.Undetermined,check.Elements);
    if check.Supported
        check.Summary = sprintf('the data are probably enough for those of %d coefficients; they would leave %s undetermined',numel(chosen),counts);
        if EstimOpt.Display ~= 0, fprintf('Correlations: %s.\n',check.Summary), end
    else
        what = sprintf('for those of %d coefficients: %s',numel(few),strjoin(strtrim(cellstr(EstimOpt.NamesA(few))),', ')); if numel(few) < 2, what = 'for none of them'; end
        check.Summary = sprintf('the data are probably not enough for those of %d coefficients: they would leave %s undetermined. They are probably enough %s',numel(chosen),counts,what);
        text = sprintf('%s: correlations of the coefficients: %s. Standard errors that depend on undetermined directions are missing or wrong. ',model,check.Summary);
        if EstimOpt.CorrelationCheck == 2
            chosen = few'; if numel(few) < 2, chosen = zeros(0,1); end, warning([model ':Correlations'],'%sThe other correlations are left out (EstimOpt.CorrelationCheck = 2).',text)
        else
            if numel(few) > 1, text = sprintf('%sTo estimate that model: EstimOpt.Correlated = %s. ',text,mat2str(few)); end
            warning([model ':Correlations'],'%sThe estimation goes on with all of them. See "Before correlated coefficients" in DRAWS.md.',text)
        end
    end
end
if numel(chosen) == numel(random), EstimOpt.Correlated = []; return, end % all of them

EstimOpt.Correlated = chosen'; if isempty(chosen), EstimOpt.Correlated = 0; end
out = element(row ~= column & ~(ismember(row,chosen) & ismember(column,chosen))); EstimOpt.BActive(out) = 0; b0(out,:) = 0;
end

function b = first(INPUT,Results_old,EstimOpt,b0,model)
% What the check starts from: the means and standard deviations of the coefficients, and the effects of the covariates of the means and of the scale, in the order of MXL with independent
% coefficients, from the results of the model without correlations, else from the starting values
K = EstimOpt.NVarA; M = EstimOpt.NVarM; S = size(INPUT.Xs,2); L = 0; if strcmp(model,'HMXL'), L = EstimOpt.NLatent; end
factor = zeros(K); factor(tril(true(K))) = b0(K+(1:K*(K+1)/2),1); b = pick(b0(:,1),sqrt(sum(factor.^2,2)),K*(K+1)/2,L);
sources = {[model '_d'],size(b0,1)-K*(K+1)/2+K,L;'MXL_d',K*(2+M)+S,0};
for s = 1:2
    if isfield(Results_old,sources{s,1}) && isfield(Results_old.(sources{s,1}),'bhat') && numel(Results_old.(sources{s,1}).bhat) == sources{s,2}
        x = Results_old.(sources{s,1}).bhat(:); b = pick(x,abs(x(K+(1:K))),K,sources{s,3}); return
    end
end
    function b = pick(x,sd,random,latent), b = [x(1:K);sd;x(K+random+(1:K*M));x(K+random+K*(M+latent)+(1:S))]; end
end

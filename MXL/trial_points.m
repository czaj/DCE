function out = trial_points(action,model,varargin)
% Trial points without a finite likelihood, for the models with their own
% likelihood wrapper. The optimizer runs without FunValCheck, rejects such a
% point and shortens the step; there is no substitute value or gradient.
%
%   OptimOpt = trial_points('begin',model,OptimOpt)   before the optimizer
%   LL = trial_points('check',model,LL,g,f,j)         at the end of LL_*_MATlike:
%       LL, or NaN if LL or its gradient g is not finite and real. f and j are the
%       values and scores per respondent, or empty if a parameter exceeds its limit and
%       the likelihood was not computed, or their sums (MNL). The first point after 'begin'
%       is the starting point, where this is the error <model>:NonFiniteStart.
%   Results = trial_points('finish',model,Results,LL)  after the optimizer: error
%       <model>:NonFiniteSolution if there is no finite solution; otherwise adds
%       Results.RejectedEvaluations and warns if there were any.
persistent atStart rejected last evaluations lastRejected
switch action
    case 'begin'
        atStart = true; rejected = 0; last = false; evaluations = 0; lastRejected = 0;
        out = varargin{1};
        out.FunValCheck = 'off';
    case 'check'
        [out,g,f,j] = varargin{:};
        if isempty(evaluations), evaluations = 0; end
        evaluations = evaluations+1;
        last = ~(isfinite(out) && isreal(out) && all(isfinite(g(:))) && isreal(g));
        if last
            out = NaN;
            if isequal(atStart,true)
                atStart = false;
                if isempty(f)
                    error([model ':NonFiniteStart'],'The %s starting values are not finite or exceed EstimOpt.MaxAbsB in absolute value.',model);
                end
                if isscalar(f)
                    error([model ':NonFiniteStart'],'The %s log-likelihood or its gradient is not finite at the starting values. Use other starting values or rescale the attributes.',model)
                end
                bad = find(~isfinite(f(:)));
                if isempty(bad), bad = find(any(~isfinite(j),2)); end
                error([model ':NonFiniteStart'],['The %s log-likelihood or its gradient is not finite at the starting values '...
                    '(%d of %d respondents, first: %s). Use other starting values or rescale the attributes.'],...
                    model,numel(bad),numel(f),mat2str(bad(1:min(end,5))'));
            end
            if isempty(rejected), rejected = 0; end
            rejected = rejected+1;
            lastRejected = evaluations;
        end
        atStart = false;
    case 'finish'
        [out,LL] = varargin{:};
        if ~isfinite(LL) || any(~isfinite(out.g(:)))
            error([model ':NonFiniteSolution'],'The optimizer returned a point at which the %s log-likelihood or its gradient is not finite.',model)
        end
        out.RejectedEvaluations = rejected;
        if isfield(out,'output') && isfield(out.output,'funcCount')
            last = lastRejected == out.output.funcCount; % the last trial point; with HessEstFix = 0 the evaluations for the Hessian follow
        end
        if rejected > 0
            cprintf(rgb('DarkOrange'),'WARNING: %d trial point(s) without a finite likelihood were rejected by the optimizer.\n',rejected)
            if last
                cprintf(rgb('DarkOrange'),'WARNING: The optimizer stopped because its last steps had no finite likelihood - do not treat this solution as converged.\n')
            end
        end
end
end

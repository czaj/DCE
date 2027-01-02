function [IS,EstimOpt,DiagnosticsTail,SimDiagnosticsTail] = importance_results(fit,EstimOpt,W,model,Xstr,b0)
% Results of an estimation with importance-sampled draws (fit, from hybrid_importance.m): standard errors, checks and the rows of the output.
%   W         weights of the respondents
%   model     'HMXL' or 'MXL', for the messages
%   Xstr      covariates of the structural equations, [] in MXL
%   b0        the estimates of the first stage
%   EstimOpt  comes back with the parameters that have no standard error in BLimit

IS = struct('success',true,'bhat',fit.bhat,'R',[],'R_out',{{}},'stats',[],'LL',fit.LL,'LLdetailed',fit.LLdetailed,'exitf',fit.exitf, ...
    'g',fit.g,'jacobian',fit.jacobian,'hess',fit.hess,'NRep',fit.NRep,'Seed',fit.Seed,'NDraws',fit.NDraws,'ESS',fit.ESS,'Rounds',fit.Rounds,'HessianSets',fit.HessianSets,'Settled',fit.Settled,'LLnew',fit.LLnew,'Gain',fit.Gain,'LastStep',fit.LastStep,'Weak',fit.Weak,'Vanishing',fit.Vanishing,'ObservedHessian',fit.ObservedHessian,'HessianMethod',fit.HessianMethod,'Optimizer',fit.Optimizer, ...
    'SimulationSE',fit.SimulationSE,'SimulationErrorSE',fit.SimulationErrorSE,'SimulationBias',fit.SimulationBias,'EstimationSeconds',fit.EstimationSeconds,'b0_old',b0);

EstimOpt.HessEstFix = 5; EstimOpt.NumGrad = 0;
EstimOpt.BLimit = (diag(IS.hess)' == 0 & EstimOpt.BActive == 1);
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
free = EstimOpt.BActive(:) == 1;
IS.hess = IS.hess(free,free);
[IS.ihess,IS.HessDiagnostics] = hessianInverse(IS.hess,[model ' IS'],true);
IS.ihess = direcXpnd(direcXpnd(IS.ihess,EstimOpt.BActive)',EstimOpt.BActive);
unknown = sum(fit.Weak.Directions.^2,2) > fit.Weak.Share*diag(IS.ihess); % too much of the variance comes from directions that the data do not determine
[IS.diagnostics,DiagnosticsTail] = dceHessDiagnostics(IS,EstimOpt,W,[model ' IS'],[],EstimOpt.RobustStd == 1);
if isfield(IS.diagnostics,'Identified') && isequal(IS.diagnostics.Identified,false)
    IS.ihess(:) = NaN; IS.HessDiagnostics.ValidInference = false; % as in the first estimation
end
IS.diagnostics.Simulator = struct('label',[model ' IS'],'NDraws',mean(IS.NDraws),'MedianESS',median(IS.ESS),'MinESS',min(IS.ESS), ...
    'MaxSimulationSE',fit.SimulationError.Largest,'MedianSimulationSE',fit.SimulationError.Median,'MaxSimulationErrorSE',fit.SimulationError.LargestSE,'MaxSimulationBias',max(abs(IS.SimulationBias./sqrt(diag(IS.ihess)))));
K = EstimOpt.NVarA; elements = 0; if EstimOpt.FullCov == 1, elements = nnz(free(K+(1:K*(K+1)/2))); end % free elements of the covariance matrix of the coefficients
nothing = ~isempty(fit.Weak.Curvature) && all(unknown | ~free); % every parameter depends on what the data do not determine
if nothing, for f = {'MaxSimulationSE','MedianSimulationSE','MaxSimulationErrorSE','MaxSimulationBias'}, IS.diagnostics.Simulator.(f{1}) = NaN; end, end
S = IS.diagnostics.Simulator;
text = 'not available, because the Hessian is not positive definite'; if nothing, text = 'not available, because no parameter has a standard error'; end
if isfinite(S.MaxSimulationSE), text = sprintf('of the estimates: median %.2f SE, max %.2f SE; of the SE: max %s',S.MedianSimulationSE,S.MaxSimulationSE,percent(S.MaxSimulationErrorSE)); end
SimDiagnosticsTail = {'Importance sampling',sprintf('%d to %d draws per respondent, mean %.0f (seed %u, %d rounds, Hessian from %d sets of draws)',min(IS.NDraws),max(IS.NDraws),mean(IS.NDraws),IS.Seed,numel(IS.Rounds),IS.HessianSets); ...
    'Effective draws',sprintf('median %.0f, min %.0f',S.MedianESS,S.MinESS); 'Simulation error',text; 'LL with other draws',sprintf('%.4f',IS.LLnew)};
if ~isempty(fit.Weak.Curvature)
    SimDiagnosticsTail(end+1,:) = {'Weakly determined',sprintf('%d of %d directions in the covariance matrix of the coefficients (the curvature of the likelihood is not told from its simulation error); parameters that depend on them have no standard error',numel(fit.Weak.Curvature),elements)};
end
if any(fit.Vanishing), SimDiagnosticsTail(end+1,:) = {'Random part at zero',[strjoin(strtrim(cellstr(EstimOpt.NamesA(fit.Vanishing))),', '),' (not told from zero by the data; kept, without a standard error)']}; end
[IS.diagnostics.SEBound,rows] = dceSEBound(IS,EstimOpt,W,[model ' IS'],Xstr); SimDiagnosticsTail = [SimDiagnosticsTail;rows];
if nothing
    warning([model ':ISNoStandardErrors'],['%s IS: no parameter has a standard error, because every one depends on directions in the covariance matrix of the coefficients that the data do not determine (%d of %d). ', ...
        'Use fewer correlated coefficients; if the curvature is hidden by the simulation error, more draws (EstimOpt.ISNRep) may help.'],model,numel(fit.Weak.Curvature),elements);
end
if S.MaxSimulationSE > .3 || S.MaxSimulationErrorSE > .3
    warning([model ':ISDrawSensitivity'],'%s IS: the simulation error is up to %.2f SE in the estimates and up to %s in the standard errors. Use more draws (EstimOpt.ISNRep, ISNRepMax).', ...
        model,S.MaxSimulationSE,percent(S.MaxSimulationErrorSE));
end
if ~IS.Settled && IS.Gain >= 1
    warning([model ':ISNotSettled'],['%s IS: these estimates are not at the maximum of the likelihood. A Newton step would still add about %.1f to the log-likelihood (%.2f). ', ...
        'Use more draws (EstimOpt.ISNRep) or fewer correlated coefficients.'],model,IS.Gain,IS.LL);
elseif ~IS.Settled && IS.LastStep >= .3
    warning([model ':ISNotSettled'],['%s IS: these estimates are not at the maximum of the likelihood. A Newton step would still move one of them by %.1f standard errors and raise the log-likelihood (%.2f) a little. ', ...
        'Use more draws (EstimOpt.ISNRep) or fewer correlated coefficients.'],model,IS.LastStep,IS.LL);
elseif ~IS.Settled
    field = model; if EstimOpt.FullCov == 0, field = [model '_d']; end
    warning([model ':ISNotSettled'],['%s IS: these estimates are not final. They still moved by up to %.2f SE when new draws were made for them in the last round, ', ...
        'and with other draws their log-likelihood is %.2f instead of %.2f. Start again from them (Results.%s.b0 = Results.%s.IS.bhat) or use more draws ', ...
        '(EstimOpt.ISNRep, ISNRepMax).'],model,IS.Rounds(end).Step,IS.LLnew,IS.LL,field,field);
end
if EstimOpt.RobustStd == 1, IS.ihess = IS.ihess*(IS.jacobian'*IS.jacobian)*IS.ihess; end
IS.std = sqrt(diag(IS.ihess));
IS.std(~free | unknown | imag(IS.std) ~= 0) = NaN;
end

function text = percent(x)
if x <= 1, text = sprintf('%.0f%%',100*x); else, text = 'more than 100%'; end
end

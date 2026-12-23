function panel = mxl_panel_limit(panel,Y,X,base,M,bm,opt,scaleDraw)
% Panel probabilities (1 x draws) of one respondent in which NaN, from a lognormal
% coefficient beyond realmax, is replaced by the limit 0 or 1 where mxl_choice is
% certain of it. The other draws are returned as they are.
% base: coefficients (attributes x draws) before exp and before the covariates of
% means bm*M; scaleDraw: a scale for each draw.
draws = find(isnan(panel) & scaleDraw > 1e-100); % the scale must not cancel the overflow
if isempty(draws) || ~any(opt.Dist(:) == 1), return; end
K = opt.NVarA;
opt.NRep = numel(draws);
panel(draws) = mxl_choice(Y,X,M,zeros(size(X,1),0),base(:,draws),opt,zeros(K,1),bm,eye(K),[],0,scaleDraw(draws));
end

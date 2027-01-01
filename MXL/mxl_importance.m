function fit = mxl_importance(INPUT,EstimOpt,b,err,s)
% MXL estimated again with importance-sampled draws: hybrid_importance.m for a model without latent variables.
%   INPUT, EstimOpt  as MXL gives them to LL_mxl
%   b, err           the estimates of the first stage and its draws
%   s                settings of hybrid_importance (NRep, Seed, MaxDraws, Display)
E = EstimOpt; none = zeros(E.NP,0); M = INPUT.XXm;
if E.mCT && E.NVarM > 0, M = permute(reshape(M,E.NVarM,[],E.NP),[2 1 3]); end % covariates that vary between choice tasks
E.NLatent = 0; E.NVarStr = 0; E.ScaleLV = 0; E.MeaSpecMatrix = zeros(1,0); E.MeaMatrix = zeros(0,0); E.MeaExpMatrix = zeros(1,0); E.NVarMeaExp = 0; E.MissingIndMea = none;
fit = hybrid_importance({INPUT.YY,INPUT.XXa,M,INPUT.Xs,none,none,none,err,E,b},INPUT.W,s);
end

function BActiveX = StrSelect(EstimOpt,Model)

BActive = EstimOpt.BActive(:)';
StrMatrix = EstimOpt.StrMatrix;
if Model == 0 % MIMIC
   if length(BActive) == EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut
       l = 0;
       EstimOpt.NVarStr = EstimOpt.NVarStr;
   else
       error('Wrong length of EstimOpt.BActive')
   end
elseif Model == 1 % HMNL
    if length(BActive) == (EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut)
       l = EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarS; % the structural parameters follow those of scale
   else
       error('Wrong length of EstimOpt.BActive')
   end
elseif Model == 2 % HMXL_d
    if length(BActive) == (EstimOpt.NVarA*(2 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut)
       l = EstimOpt.NVarA*(2 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarS;
   else
       error('Wrong length of EstimOpt.BActive')
   end
elseif Model == 3 % HMXL
    if length(BActive) == (EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:EstimOpt.NVarA) + EstimOpt.NVarS + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut)
       l = EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:EstimOpt.NVarA) + EstimOpt.NVarS;
   else
       error('Wrong length of EstimOpt.BActive')
   end
elseif Model == 4 % HMXL_e (FullCov = 2)
    if length(BActive) == (EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:(EstimOpt.NVarA + EstimOpt.NLatent)) - EstimOpt.NLatent + EstimOpt.NVarS + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut)
       l = EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:(EstimOpt.NVarA + EstimOpt.NLatent)) - EstimOpt.NLatent + EstimOpt.NVarS; % the diagonal of the latent rows is not a parameter
   else
       error('Wrong length of EstimOpt.BActive')
   end
end
for i = 1:EstimOpt.NLatent
   BAcTmp = BActive(l+(i-1)*EstimOpt.NVarStr+1:l+i*EstimOpt.NVarStr);
   BAcTmp(StrMatrix(i,:) == 0) = 0;
   BActive(l+(i-1)*EstimOpt.NVarStr+1:l+i*EstimOpt.NVarStr) = BAcTmp;
end
BActiveX = BActive;
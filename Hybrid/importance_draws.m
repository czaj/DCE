function EstimOpt = importance_draws(EstimOpt,model)
% Numbers of draws and the seed of importance sampling (EstimOpt.ImportanceSampling = 1 in HMXL and MXL): defaults and checks.
if ~isfield(EstimOpt,'ISNRep') || isempty(EstimOpt.ISNRep), EstimOpt.ISNRep = 4*ceil(EstimOpt.NRep/4); end
validateattributes(EstimOpt.ISNRep,{'numeric'},{'real','scalar','finite','integer','>=',64},model,'ISNRep');
if mod(EstimOpt.ISNRep,4) ~= 0, error([model ':ISSpecification'],'EstimOpt.ISNRep must be a multiple of 4; it is %d.',EstimOpt.ISNRep), end
if ~isfield(EstimOpt,'ISNRepMax') || isempty(EstimOpt.ISNRepMax), EstimOpt.ISNRepMax = 8*EstimOpt.ISNRep; end
validateattributes(EstimOpt.ISNRepMax,{'numeric'},{'real','scalar','finite','>=',double(EstimOpt.ISNRep)},model,'ISNRepMax');
if ~isfield(EstimOpt,'ISSeed') || isempty(EstimOpt.ISSeed), EstimOpt.ISSeed = 1234; end
validateattributes(EstimOpt.ISSeed,{'numeric'},{'real','scalar','integer','>=',0,'<=',2^32-1},model,'ISSeed');
EstimOpt.ISNRep = double(EstimOpt.ISNRep); EstimOpt.ISNRepMax = double(EstimOpt.ISNRepMax); EstimOpt.ISSeed = double(EstimOpt.ISSeed);
end

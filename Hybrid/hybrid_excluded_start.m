function b0 = hybrid_excluded_start(model,o,b0)
% Starting values that MIMIC, HMNL or HMXL made themselves, from earlier results or from
% the global B_backup: the interactions that EstimOpt.LVMatrix leaves out and the
% structural covariates that EstimOpt.StrMatrix leaves out start, and so stay, at zero.
% Not used for starting values given by the user (Results.<model>.b0): there a zero in
% LVMatrix or StrMatrix holds the parameter at the value given.
excluded = [];
if ~strcmp(model,'MIMIC') && isfield(o,'LVMatrix') && ~isempty(o.LVMatrix)
    links = hybrid_lv_indices(model,o);
    excluded = links(o.LVMatrix(:) == 0);
end
if isfield(o,'StrMatrix') && ~isempty(o.StrMatrix) && o.NVarStr > 0
    kept = o.StrMatrix'; % covariates x latent variables, the order of the parameters
    if size(kept,1) ~= o.NVarStr, kept = repmat(kept,o.NVarStr,1); end
    structural = numel(b0)-o.NVarMea-o.NVarcut-o.NVarStr*o.NLatent+(1:o.NVarStr*o.NLatent);
    excluded = [excluded,structural(kept(:) == 0)];
end
if ~isempty(excluded) && min(excluded) >= 1 && max(excluded) <= numel(b0) && any(b0(excluded) ~= 0)
    b0(excluded) = 0;
    disp('What EstimOpt.LVMatrix and EstimOpt.StrMatrix leave out is held at zero, not at the values found in earlier results')
end
end

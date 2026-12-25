function b0 = hybrid_excluded_start(model,o,b0,byUser)
% Starting values of what EstimOpt.LVMatrix leaves out (interactions with the latent
% variables) and of what EstimOpt.StrMatrix leaves out (structural covariates), in MIMIC,
% HMNL and HMXL.
%   byUser = false  the model made the starting values itself, from earlier results, or they come
%                   from the global B_backup (startFromBackup), also when the user put there the
%                   estimates of a model without these restrictions: these elements start, and so
%                   stay, at zero
%   byUser = true   the user gave them (Results.<model>.b0): they stay as given, and the
%                   parameter is held at that value; a message says so if it is not zero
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
if isempty(excluded) || min(excluded) < 1 || max(excluded) > numel(b0) || all(b0(excluded) == 0), return, end
if byUser
    cprintf(rgb('DarkOrange'),'WARNING: %d of the %d parameters that EstimOpt.LVMatrix and EstimOpt.StrMatrix leave out are not zero in the starting values provided - they are held at these values. Set them to zero to leave them out. \n',nnz(b0(excluded)),numel(excluded))
else
    b0(excluded) = 0;
    disp('What EstimOpt.LVMatrix and EstimOpt.StrMatrix leave out is held at zero, not at the values found in earlier results')
end
end

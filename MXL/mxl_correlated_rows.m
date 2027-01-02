function rows = mxl_correlated_rows(Results,EstimOpt)
% Rows for the results file of MXL and HMXL with FullCov = 1: which coefficients are correlated (EstimOpt.Correlated) and what the check before the estimation said (Results.CorrelationCheck)
rows = cell(0,2); if EstimOpt.FullCov ~= 1, return, end
if isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    which = 'none'; if any(EstimOpt.Correlated), which = strjoin(strtrim(cellstr(EstimOpt.NamesA(EstimOpt.Correlated))),', '); end
    rows(end+1,:) = {'Correlated',[which ' (the others are independent: EstimOpt.Correlated)']};
end
if isfield(Results,'CorrelationCheck') && ~isempty(Results.CorrelationCheck), rows(end+1,:) = {'Correlation check',Results.CorrelationCheck.Summary}; end
end

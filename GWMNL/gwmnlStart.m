function b0 = gwmnlStart(Y,Xa,Weights,EstimOpt,OptimOpt,b0)
% Starting values of a local model in WTP-space: its maximum in preference space, where the log-likelihood is
% globally concave, with the non-monetary coefficients divided by those of the cost. In preference space b0 is returned as it is.
%
% Where the cost coefficient of a local model is close to zero or negative, its WTP goes to infinity or changes sign
% there. The likelihood of the WTP-space model is then almost flat, and an optimizer that starts from the WTP of such
% a model, or has to pass a cost coefficient of zero, stops far from the maximum with a positive exit flag.

if EstimOpt.WTP_space == 0
    return
end
NVarA = EstimOpt.NVarA - EstimOpt.WTP_space; % non-monetary attributes
bP = b0;
bP(1:NVarA) = b0(1:NVarA).*b0(EstimOpt.WTP_matrix);
EstimOpt.WTP_space = 0;
bP = fminunc(@(B) LL_gwmnl_MATlike(Y,Xa,Weights,EstimOpt,OptimOpt,B),bP,OptimOpt);
b = [bP(1:NVarA)./bP(EstimOpt.WTP_matrix);bP(NVarA+1:end)];
if all(isfinite(b))
    b0 = b;
end
end

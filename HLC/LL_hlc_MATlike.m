function [f,g,h] = LL_hlc_MATlike(YY,Xa,XXc,Xstr,Xmea,Xmea_exp,err_sliced,W,EstimOpt,OptimOpt,b0)

LLfun = @(B) LL_hlc(YY,Xa,XXc,Xstr,Xmea,Xmea_exp,err_sliced,EstimOpt,B);

LL = LLfun(b0);
j = [];
g = [];

if isequal(OptimOpt.GradObj,'on')
    if isequal(OptimOpt.Hessian,'user-supplied')
        j = numdiff(LLfun,LL,b0,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        j = j.*W;
        g = sum(j,1)';
        h = j'*j;
    else % OptimOpt.Hessian ~= 'user-supplied'
        j = numdiff(LLfun,LL,b0,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        j = j.*W;
        g = sum(j,1)';
    end
end
LL = LL.*W;
if any(~isfinite(b0)), LL(:) = NaN; end % with EstimOpt.RealMin > 0 and in the old likelihood it has a floor there
f = trial_points('check','HLC',sum(LL),g,LL,j); % NaN: the optimizer rejects the point

function [V,C] = importance_weak(V,C,Results,EstimOpt)
% Standard deviations and correlations without a standard error where too much of its square (Results.Weak.Share) comes from directions that the data do not determine
% (hybrid_weak_directions.m). V, C: as sdtri gives them, the standard deviations [value, SE, p] and the correlations [row, column, value, SE, p]; C may be empty.
if ~isfield(Results,'Weak') || isempty(Results.Weak.Curvature), return, end
K = EstimOpt.NVarA; element = K+(1:K*(K+1)/2); D = Results.Weak.Directions(element,:); [v,c] = sdtri(Results.bhat(element),D*D',EstimOpt);
V(v(:,2).^2 > Results.Weak.Share*V(:,2).^2,2:3) = NaN;
if ~isempty(C), C(c(:,4).^2 > Results.Weak.Share*C(:,4).^2,4:5) = NaN; end
end

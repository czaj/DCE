function ok = hessian_at_solution(Results,g,free)
% True if the Hessian returned by fminunc (EstimOpt.HessEstFix = 0) is the one at the solution Results.bhat.
%
% fminunc (quasi-newton) computes it after the last iteration as differences of the user-supplied gradient with
% steps of 1.5e-8, from the gradient that its last line search left. When this search fails (exit flag 5) and the
% point is accepted nevertheless, that gradient can belong to another trial point (R2026b): a distance of 1e-8
% between the two points gives errors as large as the Hessian itself, and wrong or no standard errors.
% Such a gradient is recognized by the gradient at the solution.
%   Results  with the fields hess and g as returned by fminunc
%   g        gradient at Results.bhat, evaluated anew
%   free     true for the parameters that are not held
% With EstimOpt.HybridStartHessian hybrid_optimize has compared them in the coordinates of the optimizer.
if isfield(Results,'output') && isfield(Results.output,'hybridHessianAtSolution'), ok = Results.output.hybridHessianAtSolution; return, end
free = free(:) ~= 0;
gap = abs(g(:)-Results.g(:));
ok = all(gap(free) <= 1e-4*sqrt(eps)*abs(full(diag(Results.hess(free,free))))); % error of the Hessian below 1e-4 of its diagonal
end

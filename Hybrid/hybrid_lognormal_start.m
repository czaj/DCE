function b = hybrid_lognormal_start(b,Xm)
% Starting values of lognormal coefficients from the estimates of a model in which the
% coefficients are linear in the covariates of the means and in the latent variables.
%   b   one row per coefficient: the constant, the effects of the covariates of the means
%       (columns of Xm), the effects of the latent variables
%   Xm  the covariates, one row per observation
% exp(c+d*x) has the value a+g*x of the linear coefficient, and its slope, at the mean of x with
% d = g/(a+g*mean(x)) and c = log(abs(a+g*mean(x)))-d*mean(x). Without this step the effects
% g, which are in the units of the coefficient, would be exponents: with a coefficient of
% 100 (a cost in thousands) an effect of 30 percent would start as exp(30*x). An effect is
% at most one per standard deviation of the covariate; the latent variables have mean 0 and
% standard deviation 1. A coefficient of zero is left as it is.
q = size(b,2)-1; M = size(Xm,2);
centre = [mean(Xm,1,'omitnan'),zeros(1,q-M)]'; limit = [std(Xm,0,1,'omitnan'),ones(1,q-M)]; limit(limit == 0) = 1; limit = 1./limit;
value = b(:,1)+b(:,2:end)*centre; ok = value ~= 0 & isfinite(value);
effects = max(-limit,min(limit,b(ok,2:end)./value(ok)));
b(ok,:) = [log(abs(value(ok)))-effects*centre,effects];
end

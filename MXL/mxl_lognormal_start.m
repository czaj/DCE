function b0 = mxl_lognormal_start(b0,NSecond,EstimOpt,INPUT)
% Starting values of the lognormal coefficients of MXL and GMXL from MNL.
% The parameters of a lognormal coefficient (Dist = 1) are those of its logarithm, the MNL estimates are those of the
% coefficient itself. The effects of Xm, which follow the NSecond second parameters, are exponents here. If the
% coefficient is above 1 in absolute value (a cost in small units) and an effect above 1 per standard deviation of the
% covariate, the effects are divided by the coefficient, both at the mean of Xm. Otherwise a coefficient of 50 with an
% effect of 15 would start at exp(15*x).
k = find(EstimOpt.Dist(:) == 1);
if isempty(k), return, end
b = b0(k);
atMean = zeros(numel(k),1);
if EstimOpt.NVarM > 0
    effectIdx = EstimOpt.NVarA*(0:EstimOpt.NVarM-1)+EstimOpt.NVarA+NSecond+k;
    effect = reshape(b0(effectIdx),[numel(k),EstimOpt.NVarM]);
    Xm = INPUT.Xm(INPUT.MissingInd(:) == 0,:);
    centre = mean(Xm,1,'omitnan')';
    limit = 1./std(Xm,0,1,'omitnan');
    limit(~isfinite(limit)) = 1; % a covariate that is the same for everybody
    value = b+effect*centre;
    large = abs(value) > 1 & any(abs(effect) > limit,2);
    effect(large,:) = max(-limit,min(limit,effect(large,:)./value(large,1))); % value(false) of a scalar would be 0 x 0, not 0 x 1
    atMean(large,1) = effect(large,:)*centre;
    b(large,1) = value(large,1);
    b0(effectIdx) = effect;
end
if any(b <= 0)
    cprintf(rgb('DarkOrange'),'WARNING: MNL estimates of log-normally distributed parameters negative - using arbitrary starting values (this may not solve the problem - sign of the attribute may need to be reversed \n')
    b(b <= 0) = 1.01;
end
b0(k) = log(b)-atMean;
end

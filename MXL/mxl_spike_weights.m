function [w,share,logw] = mxl_spike_weights(theta,inMass)
%MXL_SPIKE_WEIGHTS Probabilities of the 2^J mass patterns from the J logits.
%
% share(j) = 1/(1+exp(-theta(j))) is the probability of mass j and
% w(m) = prod_j share(j)^inMass(j,m)*(1-share(j))^(1-inMass(j,m)). Computed in
% logs, so that a logit far from zero leaves the other patterns exact.
theta = theta(:);
logIn = -max(-theta,0)-log1p(exp(-abs(theta)));
logOut = -max(theta,0)-log1p(exp(-abs(theta)));
terms = repmat(logOut,1,size(inMass,2));
active = repmat(logIn,1,size(inMass,2));
terms(inMass) = active(inMass);
logw = sum(terms,1);
w = exp(logw);
share = exp(logIn);
end

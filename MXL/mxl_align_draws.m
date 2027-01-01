function err = mxl_align_draws(err,YY,XXa,EstimOpt,back)
% The draws of every respondent, turned so that the first dimensions of the Sobol points lie where his or her choices depend on the coefficients most (EstimOpt.AlignDraws = 1).
%
%   err        standard normal draws, NVarA x NRep*NP (rows of zeros for constant coefficients)
%   YY, XXa    choices and attributes as MXL gives them to LL_mxl
%   back       true: undo it (for the diagnostics, which give the draws of every respondent to another one)
%
% Sobol points fill their first dimensions, and the planes of two of them, more evenly than the later ones. The choices of one respondent say much about a few
% directions in the space of the random coefficients and little about the others. The draws are therefore multiplied by an orthogonal matrix, another one for every
% respondent. This does not change the distribution of independent standard normal variates: the likelihood that is simulated stays the same, whatever the matrix is, and
% its simulation error gets smaller, the more so the more random coefficients there are and the fewer choices a respondent has made.
%
% The first column of the matrix is the gradient of the log-likelihood of the respondent, the next ones are the principal axes of the information in his or her
% choices, both at the estimates of a multinomial logit of the same data. They are taken with respect to variates that change the utility by the same amount for
% every attribute; in WTP space the variate of a monetary attribute changes all the coefficients that it multiplies.
%
% The matrices depend on the data, on which coefficients are random and on WTP_space. They do not depend on starting values, distributions, correlations or
% covariates: models that differ in these still have the same draws, and their log-likelihoods can be compared.
K = EstimOpt.NVarA; N = EstimOpt.NP; A = EstimOpt.NAlt; T = EstimOpt.NCT; R = EstimOpt.NRep; random = find(EstimOpt.Dist(:) ~= -1); J = numel(random);
if J < 2, return, end, if nargin < 5, back = false; end
X = reshape(permute(XXa,[1 3 2]),[],K); there = reshape(~any(isnan(X),2),A,[]); X(isnan(X)) = 0; Y = reshape(YY == 1,A,[]); used = sum(Y,1) == 1; there = there & used & ~isnan(reshape(YY,A,[])); if ~any(there(:)), return, end

% multinomial logit by Newton's method. The small ridge keeps it finite where an attribute predicts the choices perfectly or does not vary
b = zeros(K,1); s = sqrt(max(0,sum(X.^2.*there(:),1)'/nnz(there)-(sum(X.*there(:),1)'/nnz(there)).^2)); in = s > 0; if ~any(in), return, end
for k = 1:50
    [P,m] = probabilities(b); H = X'*(X.*P(:))-m'*m; step = zeros(K,1); step(in) = (H(in,in)+1e-6*nnz(used)*diag(s(in).^2))\(X(:,in)'*(Y(:).*there(:)-P(:)));
    step = step/max(1,max(abs(step.*s))/2); b = b+step; if max(abs(step.*s)) < 1e-9, break, end
end
P = probabilities(b); same = zeros(K,1); same(in) = mean(abs(b(in)).*s(in))./s(in); M = diag(same); if ~(mean(same) > 0), return, end % derivatives of the coefficients with respect to the variates
if EstimOpt.WTP_space > 0
    for k = K-EstimOpt.WTP_space+1:K, of = find(EstimOpt.WTP_matrix == k); if same(k) > 0, M(of,k) = b(of)*same(k)/max(abs(b(k)),.1*same(k)); end, end % a monetary attribute that does not vary says nothing
end
M = M(:,random); E = reshape(Y(:).*there(:)-P(:),A*T,N); P = reshape(P,A*T,N); X = permute(reshape(X,A*T,N,K),[1 3 2]);
for n = 1:N
    x = X(:,:,n)*M; g = x'*E(:,n); w = x.*P(:,n); m = reshape(sum(reshape(w,A,T,J),1),T,J); I = x'*w-m'*m; q = zeros(J,0); if g'*g > 1e-12*trace(I), q = g/norm(g); I = I-q*(q'*I); I = I-(I*q)*q'; end
    [V,l] = eig((I+I')/2,'vector'); [l,order] = sort(l,'descend'); V = V(:,order(l > 1e-9*max(l(1),0))); V = V(:,1:min(end,J-size(q,2)));
    [~,top] = max(abs(V),[],1); V = V.*(1-2*(V(top+(0:size(V,2)-1)*J) < 0)); if isempty([q V]), continue, end % the sign of an eigenvector is arbitrary
    [U,~] = qr([q V]); at = (n-1)*R+(1:R); if back, U = U'; end, err(random,at) = U*err(random,at); % the columns of U after those of q and V are the directions on which the choices say nothing
end
    function [P,m] = probabilities(b)
        v = reshape(X*b,A,[]); v(~there) = -inf; v = v-max(v,[],1); P = exp(v); P = P./sum(P,1); P(:,~used) = 0; m = reshape(sum(reshape(X.*P(:),A,[],K),1),[],K);
    end
end

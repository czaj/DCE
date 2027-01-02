function [S,M,shift,LL,d] = mxl_fast_estimate(D,S,W,linked,STEPS,DRAWS)
% Fast approximate estimate of the covariance matrix of the coefficients of a mixed logit with correlated coefficients: a few seconds, for the check before the estimation (mxl_correlation_check.m).
%
%   D       data of mxl_correlation_check.m: X (rows of the choice tasks x coefficients x respondents), Y (1 chosen, 0 not), there (rows that are available), scale (factor of the utilities, as Y),
%           means (coefficients x respondents), Dist, WTP_space, WTP_matrix, NAlt, random (numbers of the random coefficients; the others stay at means)
%   S, W    covariance matrix of the random coefficients to start from, or only their standard deviations (raised to two thirds of the standard deviation of an estimate from the choices of one
%           respondent, because those of the model without correlations can be much too small); weights of the respondents
%   linked  which elements of the covariance matrix are free, the others are zero: groups of coefficients that are correlated with each other (default: all)
%   STEPS, DRAWS   number of steps (140) and of draws for each respondent in every step (64)
%   S       its estimate
%   M       information in the choices of every respondent on these coefficients, at the mode of his or her posterior distribution
%   shift   change of the means
%   LL      log-likelihood before every step, with few draws
%   d       means of the posterior distributions of the respondents' coefficients, less the means of the coefficients
%
% As in hybrid_importance.m with correlated coefficients: in every step the means and the covariance matrix move towards the values that they have in the posterior distributions of the respondents'
% coefficients, first by steps of the EM algorithm, then by steps that know how much the choices say. The posterior distributions come from DRAWS weighted draws from a normal distribution at their mode,
% new draws in every step; the estimate is the mean of the last steps. So few draws are enough for a rough covariance matrix, not for estimates to report.
if nargin < 5, STEPS = 140; end, if nargin < 6, DRAWS = 64; end, EM = round(3/7*STEPS); WIDE = 1.1; best = struct('LL',-inf); V = [];
[Q,~,N] = size(D.X); r = D.random; n = numel(r); I = eye(n); if nargin < 4 || isempty(linked), linked = true(n); end, in = find(linked); w = reshape(W,1,1,N)/sum(W); d = zeros(n,1,N); shift = zeros(n,1); LL = zeros(STEPS,1);
if isvector(S) && n > 1, [~,M] = information(D,D.means); S = diag(max(abs(S(:)),2/3./sqrt(max(diag(mean(M,3)),1e-12))).^2); end, tiny = 1e-8*diag(diag(S));
stream = RandStream('mt19937ar','Seed',20270101); last = ceil(STEPS/3); mean_ = struct('S',0,'shift',0,'n',0); fall = 5+.6*sqrt(N);
for step = 1:STEPS
    z = randn(stream,n,DRAWS/2,N); z = cat(2,z,-z); square = .5*reshape(sum(z.^2,1),DRAWS,N); plain = exp(-(WIDE^2-1)*(square-min(square,[],1)));
    for newton = 1:1+9*(step == 1) % the information of the choices at the means of the last step, and the covariance matrix that it gives (first towards the modes)
        b = D.means; b(r,:) = b(r,:)+shift+reshape(d,n,N); [g,M] = information(D,b); P = pagemrdivide(repmat(S,1,1,N),I+pagemtimes(M,S)); P = (P+pagetranspose(P))/2; if step > 1, break, end
        change = pagemtimes(P,g+pagemtimes(M,d))-d; d = d+change./max(1,max(abs(change)./sqrt(diag(S)),[],1));
    end
    if step > 1, P = (P+V)/2; end % the draws come from half of it and half of the moments of the last step
    L = chol(S,'lower'); R = pagemldivide(L,pagetranspose(pagemldivide(L,P))); [U,x] = pagesvd((R+pagetranspose(R))/2,'vector'); x = max(x,1e-14); c = reshape(L\reshape(d,n,N),n,1,N); % in the units of L: the result does not depend on those of the attributes
    u = c+WIDE*pagemtimes(pagemtimes(U.*pagetranspose(sqrt(x)),'none',U,'transpose'),z); b = repmat(reshape(D.means,[],1,N),1,DRAWS); b(r,:,:) = b(r,:,:)+shift+pagemtimes(L,u);
    f = likelihood(D,b)-.5*reshape(sum(u.^2,1),DRAWS,N)+square+.5*reshape(sum(log(x),1),1,N); top = max(f,[],1); f = exp(f-top); f = min(f,sqrt(DRAWS)*mean(f,1)); LL(step) = sum(W(:)'.*(log(mean(f,1))+top))+sum(W)*n*log(WIDE); % no draw counts for more than sqrt(DRAWS) of them
    if step > EM && LL(step) < best.LL-fall, EM = STEPS; S = best.S; shift = best.shift; d = best.d; V = best.V; continue, end % the longer steps follow the simulation error down: back, and the plain ones from there
    if LL(step) > best.LL, best = struct('LL',LL(step),'S',S,'shift',shift,'d',d,'V',V); end
    % The moments of the normal distribution that the draws come from are known. The draws give only the difference from them, which has much less simulation error: the same draws with the weights for that distribution are subtracted.
    R = R+pagemtimes(c,'none',c,'transpose');
    [m1,V1] = difference(u,f,plain,1:DRAWS); half = reshape(1:DRAWS,[],4); [m2,V2] = difference(u,f,plain,half(:,[1 3])); [m3,V3] = difference(u,f,plain,half(:,[2 4])); m = c+m1; E = R+2*V1-(V2+V3)/2; V = R+V1; % mean and mean products of every respondent
    A = sum(w.*E,3); better = c+2*m1-(m2+m3)/2; move = sum(w.*better,3); % without the bias of the order 1/DRAWS (jackknife from the two halves of the draws)
    V = V-pagemtimes(m,'none',m,'transpose'); [Uv,x] = pagesvd((V+pagetranspose(V))/2,'vector'); V = pagemtimes(Uv.*pagetranspose(min(x,1)),'none',Uv,'transpose'); % posterior covariance matrices, none wider than the distribution of the coefficients
    if step <= EM
        A = A-move*move'; [U,x] = eig((A+A')/2.*linked,'vector'); C = (U.*max(x,.01)'.^1.7)*U';
    else % M1 = 1-V says how much of their variance (1) the choices of a respondent take away
        M1 = reshape(I-V,n*n,N); T = (M1.*W(:)'/sum(W))*M1'; T = reshape(permute(reshape(T,n,n,n,n),[1 3 2 4]),n*n,n*n);
        gain = .8; I1 = reshape(M1*(W(:)/sum(W)),n,n); move = gain*((I1+.01*mean(diag(I1))*I)\move); move = move/max(1,max(abs(move))/.25);
        A = A-I; B = zeros(n); B(in) = (T(in,in)+.05*eye(numel(in)))\A(in); [U,x] = eig(gain/2*(B+B')/2,'vector'); C = (U.*exp(2*min(max(x,-.1),.1))')*U';
    end
    d = pagemtimes(L,m)-L*move; shift = shift+L*move; S = L*C*L'; S = (S+S')/2.*linked+tiny; if step > STEPS-last, mean_ = struct('S',mean_.S+S,'shift',mean_.shift+shift,'n',mean_.n+1); end
    V = pagemtimes(pagemtimes(L,V),'none',L,'transpose'); V = (V+pagetranspose(V))/2;
end
S = mean_.S/mean_.n; d = reshape(d,n,N)+shift-mean_.shift/mean_.n; shift = mean_.shift/mean_.n; b = D.means; b(r,:) = b(r,:)+shift+d; [~,M] = information(D,b);
end

function [m,V] = difference(u,f,plain,which)
% moments of the draws u with the weights f less those with the weights plain
n = numel(which); N = size(f,2); a = f(which,:); a = a./max(sum(a,1),realmin); p = plain(which,:); a = reshape(a-p./sum(p,1),1,n,N); x = u(:,which,:); m = sum(a.*x,2); V = pagemtimes(x.*a,'none',x,'transpose');
end

function [g,M] = information(D,b)
% gradient and information of the choices of every respondent for his or her random coefficients, at the coefficients b
[Q,~,N] = size(D.X); n = numel(D.random); A = D.NAlt; T = Q/A; [v,Z] = utilities(D,reshape(b,[],1,N),true); p = reshape(v,A,T,1,N); p = exp(p-max(p,[],1)); p = p./sum(p,1); p(isnan(p)) = 0;
Z = reshape(Z,A,T,n,N); Z = reshape(Z-sum(p.*Z,1),Q,n,N); p = reshape(p,Q,1,N); g = pagemtimes(Z,'transpose',reshape(D.Y,Q,1,N)-p,'none'); M = pagemtimes(Z,'transpose',Z.*p,'none');
end

function f = likelihood(D,b)
% log of the probability of the choices of every respondent for each of the draws b of the coefficients
[Q,~,N] = size(D.X); R = size(b,2); v = reshape(utilities(D,b,false),D.NAlt,Q/D.NAlt,R,N); v = v-max(v,[],1); v = v-log(sum(exp(v),1)); v(~isfinite(v)) = 0; f = reshape(sum(sum(reshape(D.Y,D.NAlt,[],1,N).*v,1),2),R,N);
end

function [v,Z] = utilities(D,b,derivatives)
% utilities (rows x draws x respondents; -inf: not available), and with one draw their derivatives with respect to the random coefficients
[Q,K,N] = size(D.X); logs = D.Dist(:) == 1; b(logs,:,:) = exp(min(b(logs,:,:),50)); Z = []; if derivatives, Z = D.X; end
if D.WTP_space == 0, v = pagemtimes(D.X,b); else, v = zeros(Q,size(b,2),N); end
for c = K-D.WTP_space+1:K % a monetary coefficient multiplies the others
    of = find(D.WTP_matrix == c); t = D.X(:,c,:)+pagemtimes(D.X(:,of,:),b(of,:,:)); v = v+t.*b(c,:,:); if derivatives, Z(:,of,:) = D.X(:,of,:).*b(c,:,:); Z(:,c,:) = t; end
end
k = reshape(D.scale,Q,1,N); v = k.*v; v(repmat(~reshape(D.there,Q,1,N),1,size(b,2))) = -inf;
if derivatives, Z(:,logs,:) = Z(:,logs,:).*permute(b(logs,:,:),[2 1 3]); Z = k.*Z(:,D.random,:); end
end

function [l,g,B] = mxl_choice_curvature(X,chosen,available,opt,base,G)
% Logarithm of the probability of all choices of a respondent, its gradient and minus its Hessian, for every draw of the coefficients, in the directions G.
%
%   X          rows x coefficients x respondents: attributes (alternatives within choice tasks), with the scale of the respondent
%   chosen, available  rows x 1 x respondents
%   opt        NAlt, NCT, NVarA, Dist (0 normal, 1 lognormal), WTP_space, WTP_matrix
%   base       coefficients x draws x respondents: the normal values behind the coefficients
%   G          coefficients x directions
%   l          1 x draws x respondents
%   g          directions x draws x respondents
%   B          directions x directions x draws x respondents
%
% The coefficients of the utility are t or, in WTP space, t times the t of their monetary attribute, where t is base or its exponential. Their derivatives with
% respect to the directions are J = a.*G+e.*H, where the rows of H are those of G for the monetary attributes. With D = X'*(chosen-P) and the covariance matrix C
% of the attributes over the alternatives of a choice task, added over the tasks, B = J'*C*J less the second derivatives of the coefficients times D.
K = opt.NVarA; A = opt.NAlt; T = opt.NCT; W = opt.WTP_space; [~,R,L] = size(base); n = size(G,2); flag = opt.Dist(:) == 1; cost = zeros(K,1); if W > 0, cost(1:K-W) = opt.WTP_matrix; end
t = base; t(flag,:,:) = exp(t(flag,:,:)); c = ones(K,R,L,'like',t); c(cost > 0,:,:) = t(cost(cost > 0),:,:); first = ones(K,R,L,'like',t); first(flag,:,:) = t(flag,:,:); % first: derivative of t
V = pagemtimes(X,t.*c); V(repmat(~available,[1 R 1])) = -Inf; V = reshape(V,A,T,R,L); top = max(V,[],1); top(~isfinite(top)) = 0; P = exp(V-top); total = sum(P,1);
l = reshape(sum(sum(reshape(chosen,A,T,1,L).*max(V-top,-realmax),1)-log(max(total,realmin)).*reshape(any(reshape(chosen,A,T,1,L),1),1,T,1,L),2),1,R,L); % a task without a choice does not count
total(total == 0) = 1; P = reshape(P./total,A*T,R,L); if nargout == 1, return, end
D = pagemtimes(X,'transpose',chosen-P,'none'); a = first.*c; g = pagemtimes(G,'transpose',a.*D,'none');
[p,q] = find(tril(true(K))); C = pagemtimes(X(:,p,:).*X(:,q,:),'transpose',P,'none'); for k = 1:T, u = (k-1)*A+(1:A); m = pagemtimes(X(u,:,:),'transpose',P(u,:,:),'none'); C = C-m(p,:,:).*m(q,:,:); end
both = (reshape(G(p,:),[],n,1).*reshape(G(q,:),[],1,n)+(p ~= q).*reshape(G(q,:),[],n,1).*reshape(G(p,:),[],1,n)); column = @(x) reshape(x,size(x,1),R*L);
B = reshape(both,numel(p),n*n)'*column(C.*a(p,:,:).*a(q,:,:)); if any(flag), B(:,:) = B-reshape(reshape(G(flag,:),[],n,1).*reshape(G(flag,:),[],1,n),nnz(flag),n*n)'*column(D(flag,:,:).*a(flag,:,:)); end
place = zeros(K); place(sub2ind([K K],p,q)) = 1:numel(p); place = max(place,place'); z = cell(1,W);
for k = 1:W % through the monetary attribute
    in = find(cost == K-W+k); z{k} = zeros(K,R,L,'like',t); if isempty(in), continue, end
    e = t(in,:,:).*first(K-W+k,:,:); for j = 1:numel(in), z{k} = z{k}+C(place(:,in(j)),:,:).*e(j,:,:); end % C*e
    x = a.*z{k}; x(in,:,:) = x(in,:,:)-D(in,:,:).*first(in,:,:).*first(K-W+k,:,:); h = G(K-W+k,:)'; x = pagemtimes(G,'transpose',x,'none'); own = sum(D(in,:,:).*e,1); g = g+h.*own;
    x = column(reshape(reshape(x,n,1,R,L).*reshape(h,1,n),n*n,R,L)); B = B+x+reshape(permute(reshape(x,n,n,[]),[2 1 3]),n*n,[]);
    for j = 1:k, inner = find(cost == K-W+j); if isempty(inner), continue, end
        s = sum(t(inner,:,:).*first(K-W+j,:,:).*z{k}(inner,:,:),1); if j == k, s = s-own*flag(K-W+k); end % e'*C*e
        hh = h*G(K-W+j,:); if j < k, hh = hh+hh'; end, B = B+hh(:)*reshape(s,1,[]);
    end
end
B = reshape(B,n,n,R,L);
end

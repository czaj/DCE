function at = hybrid_places(model,E,M,D,W,Xmea)
% Numbers of the parameters of a hybrid model (the order is in Hybrid/README.md)
%
%   at = hybrid_places(model,EstimOpt,M,D,W,Xmea)
%
%   model    'MIMIC', 'HMNL', 'HMXL' or 'HLC'
%   M, D, W  numbers of covariates: of the means (HLC: of the class membership), of the latent variables, of the measurement equations
%   Xmea     indicators, respondents x indicators (for the number of their categories)
%
%   at.V      elements of the covariance factor, and at.Place where they are in it
%   at.Bm     coefficients x M, and at.G coefficients (HLC: classes but the last) x latent variables: the interactions
%   at.bs     effects of the latent variables on scale (EstimOpt.ScaleLV = 1), else empty
%   at.A      D x latent variables: the structural equations
%   at.load   latent variables x indicators: loadings, 0 where there is none; at.exp W x indicators; at.sigma 1 x indicators: log of sigma, 0 if there is none
%   at.Type   type of every indicator
%   at.P      number of parameters
L = E.NLatent; J = size(Xmea,2); K = 0; pos = 0; type = E.MeaSpecMatrix(:)'; if isscalar(type), type = repmat(type,1,J); end
at = struct('V',zeros(0,1),'Place',zeros(0,1),'Bm',[],'G',[],'bs',zeros(0,1),'A',[],'load',zeros(L,J),'exp',zeros(W,J),'sigma',zeros(1,J),'Type',type,'P',0);
if strcmp(model,'HLC')
    K = E.NClass-1; pos = E.NVarA*E.NClass; q = reshape(pos+(1:(M+L)*K),M+L,K); at.Bm = q(1:M,:)'; at.G = q(M+1:end,:)'; pos = pos+(M+L)*K;
elseif ~strcmp(model,'MIMIC')
    K = E.NVarA; pos = K;
    if strcmp(model,'HMXL')
        if E.FullCov == 0, at.Place = (1:K+1:K*K)'; elseif E.FullCov == 1, at.Place = find(tril(true(K))); else, q = tril(true(K+L)); q(K+1:end,K+1:end) = q(K+1:end,K+1:end) & ~eye(L); at.Place = find(q); end
        at.V = pos+(1:numel(at.Place))'; pos = pos+numel(at.Place);
    end
    at.Bm = reshape(pos+(1:K*M),K,M); pos = pos+K*M; at.G = reshape(pos+(1:K*L),K,L); pos = pos+K*L;
    byLatent = isfield(E,'ScaleLV') && E.ScaleLV == 1; pos = pos+E.NVarS-byLatent*L; if byLatent, at.bs = pos+(1:L)'; pos = pos+L; end
end
at.A = reshape(pos+(1:D*L),D,L); pos = pos+D*L;
for j = 1:J
    mine = E.MeaMatrix(:,j) == 1; n = nnz(mine); w = W*(E.MeaExpMatrix(j) ~= 0); values = unique(Xmea(~isnan(Xmea(:,j)),j)); start = pos;
    switch type(j)
        case 0, start = pos+1; pos = pos+2+n+w; at.sigma(j) = pos;
        case 1, start = pos+1; pos = pos+(1+n+w)*(numel(values)-1); % the loadings of the second category stand for all
        case 2, pos = pos+n+w+numel(values)-1;
        case {3,4}, start = pos+1; pos = pos+1+n+w+(type(j) == 4);
        otherwise, start = pos+1+n+w+1; pos = pos+2*(1+n+w)+(type(j) == 6);
    end
    at.load(mine,j) = start+(1:n); if w > 0, at.exp(:,j) = start+n+(1:W); end
end
at.P = pos;
end

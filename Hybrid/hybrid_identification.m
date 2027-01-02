function c = hybrid_identification(model,E,b,Xm,Xstr,Xexp,Xmea)
% Can the data determine the parameters of the latent variables of a hybrid model? Counted before the estimation, from the specification.
%
%   c = hybrid_identification(model,EstimOpt,b,Xm,Xstr,Xexp,Xmea)
%
%   model     'MIMIC', 'HMNL', 'HMXL' or 'HLC'
%   EstimOpt  as the model has it before the estimation (sizes, MeaMatrix, MeaSpecMatrix, BActive, ...)
%   b         starting values: what BActive holds stays at these values ([]: zeros)
%   Xm        covariates of the means (rows x covariates; HLC: of the class membership), Xstr of the latent variables and Xexp of the
%             measurement equations, with the same rows: the respondents, or their choice tasks where Xm vary
%   Xmea      indicators, respondents x indicators (only for the types of the equations)
%
%   c.Missing    number of directions in the parameters that change neither the distribution of the coefficients of the respondents nor that
%                of the indicators, nor how they go together: no data tell anything about them
%   c.Involved   numbers of the parameters that change in these directions
%   c.Single     free loadings of latent variables with one indicator, with a unit of its own (OLS, ordered probit or two categories): one row for each, with the
%                numbers of the parameter, the latent variable and the indicator
%   c.Hold       rows of c.Single whose loading has to be held so that the other parameters are determined
%   c.Left       directions that remain when these loadings are held, and c.LeftLatent the latent variables whose parameters change in them
%
% The coefficients of a respondent (their logarithms, when they are lognormal) and the answers behind the indicators are linear in
% the latent variables, which have the variance 1, and normal given the covariates. What data can tell about them is how their means depend on the
% covariates, and their variances and covariances; of the answer behind an ordered indicator only what does not depend on its unit. The
% parameters are determined when the matrix of derivatives of these quantities has a column of its own for every parameter. It is calculated for
% arbitrary values, because that holds for nearly all values or for none.
%
% One indicator y = a+l*LV+e of a latent variable that enters coefficients as g*LV tells the product g*l/sqrt(l^2+var(e)), the effect on the coefficient that goes
% with one standard deviation of the answer. How much of the answer is the latent variable and how much is error (the loading l), and with it the
% size of g, has to come from elsewhere: from a second indicator, from covariates in Xstr that do not change the coefficients directly, from coefficients
% that vary only with the latent variable, or from two or more coefficients that are assumed to have no other correlation.
L = E.NLatent; J = size(Xmea,2); D = size(Xstr,2); M = size(Xm,2); W = size(Xexp,2); b = b(:); K = 0; classes = strcmp(model,'HLC');
type = E.MeaSpecMatrix(:)'; if isscalar(type), type = repmat(type,1,J); end
full = 0; if strcmp(model,'HMXL'), full = E.FullCov; end

% numbers of the parameters (the order is in Hybrid/README.md)
at = struct('V',zeros(0,1),'Bm',[],'G',[],'bs',zeros(L,0),'A',[],'load',zeros(L,J),'exp',zeros(W,J),'sigma',zeros(1,J)); pos = 0; place = zeros(0,1);
if classes
    K = E.NClass-1; pos = E.NVarA*E.NClass; q = reshape(pos+(1:(M+L)*K),M+L,K); at.Bm = q(1:M,:)'; at.G = q(M+1:end,:)'; pos = pos+(M+L)*K;
elseif ~strcmp(model,'MIMIC')
    K = E.NVarA; pos = K;
    if strcmp(model,'HMXL')
        if full == 0, place = (1:K+1:K*K)'; elseif full == 1, place = find(tril(true(K))); else, q = tril(true(K+L)); q(K+1:end,K+1:end) = q(K+1:end,K+1:end) & ~eye(L); place = find(q); end
        at.V = pos+(1:numel(place))'; pos = pos+numel(place);
    end
    at.Bm = reshape(pos+(1:K*M),K,M); pos = pos+K*M; at.G = reshape(pos+(1:K*L),K,L); pos = pos+K*L;
end
if any(strcmp(model,{'HMNL','HMXL'})), byLatent = isfield(E,'ScaleLV') && E.ScaleLV == 1; pos = pos+E.NVarS-byLatent*L; if byLatent, at.bs = pos+(1:L)'; pos = pos+L; end, end
at.A = reshape(pos+(1:D*L),D,L); pos = pos+D*L;
for j = 1:J
    mine = E.MeaMatrix(:,j) == 1; n = nnz(mine); w = W*(E.MeaExpMatrix(j) ~= 0); values = unique(Xmea(~isnan(Xmea(:,j)),j)); start = pos; repeat = 1;
    switch type(j)
        case 0, start = pos+1; pos = pos+2+n+w; at.sigma(j) = pos;
        case 1, start = pos+1; repeat = numel(values)-1; pos = pos+(1+n+w)*repeat; % the loadings of the second category stand for all
        case 2, pos = pos+n+w+numel(values)-1;
        case {3,4}, start = pos+1; pos = pos+1+n+w+(type(j) == 4);
        otherwise, start = pos+1+n+w+1; pos = pos+2*(1+n+w)+(type(j) == 6);
    end
    at.load(mine,j) = start+(1:n); if w > 0, at.exp(:,j) = start+n+(1:W); end
end
if isempty(b), b = zeros(pos,1); end
active = true(pos,1); if isfield(E,'BActive') && ~isempty(E.BActive), active = E.BActive(:) ~= 0; end
if numel(b) ~= pos || numel(active) ~= pos, error('DCE:Hybrid:Identification','%d starting values and %d elements of BActive, %d parameters expected.',numel(b),numel(active),pos); end

% covariates: what varies, in coordinates of their own
Z = [Xm,Xstr,Xexp]; Z = Z(all(isfinite(Z),2),:); Z = Z-mean(Z,1); spread = sqrt(mean(Z.^2,1)); Z(:,spread < 1e-10) = 0; [~,R] = qr(Z./max(spread,1e-10)/sqrt(max(1,size(Z,1))),'econ'); R = R.*spread;
if isempty(Z), R = zeros(0,M+D+W); end
Sx = R(:,M+(1:D)); Sx = Sx'*Sx;
dist = zeros(1,K); if K > 0 && ~classes && isfield(E,'Dist') && ~isempty(E.Dist), dist = E.Dist(:)'; if isscalar(dist), dist = repmat(dist,1,K); end, end
inLogs = false(K,1); alone = true; if ~isempty(at.bs) && ~classes, money = false(K,1); money(K-E.WTP_space+1:K) = true; if E.WTP_space > 0, inLogs = money & dist(:) == 1; alone = ~all(dist(money) == 1); else, inLogs = dist(:) == 1; alone = ~all(inLogs); end, end
panel = ~classes && any(E.NCT > 1); if isfield(E,'NCTMiss') && ~isempty(E.NCTMiss), panel = panel && any(E.NCTMiss > 1); end % how coefficients vary together shows in repeated choices only
own = type == 0 | type == 3 | type == 5; % the unit of the answer is known

if ~isempty(place) && any(dist == -1), q = false(K+L); q(dist == -1,:) = true; q(:,dist == -1) = true; if full < 2, q = q(1:K,1:K); end, b(at.V(q(place))) = 0; active(at.V(q(place))) = false; end % a constant coefficient has no random part
considered = [at.V(:);at.Bm(:);at.G(:);at.bs(:);at.A(:);nonzeros(at.load);nonzeros(at.exp);nonzeros(at.sigma)]; considered = considered(active(considered));
still = at.A(spread(M+(1:D)) < 1e-10,:); considered = setdiff(considered,still(:),'stable'); still = at.Bm(:,spread(1:M) < 1e-10); considered = setdiff(considered,still(:),'stable'); % covariates without variation have a warning of their own
if W > 0, still = at.exp(spread(M+D+(1:W)) < 1e-10,:); considered = setdiff(considered,still(:),'stable'); end
c = struct('Missing',0,'Involved',zeros(0,1),'Single',zeros(0,3),'Hold',zeros(0,1),'Left',0,'LeftLatent',zeros(0,1));
for l = 1:L
    j = find(E.MeaMatrix(l,:) == 1); if ~isscalar(j) || sum(E.MeaMatrix(:,j) == 1) > 1 || ~active(at.load(l,j)), continue, end
    if type(j) == 0 || type(j) == 2 || (type(j) == 1 && numel(unique(Xmea(~isnan(Xmea(:,j)),j))) == 2), c.Single(end+1,:) = [at.load(l,j),l,j]; end
end
if isempty(considered) || L == 0, return, end
rs = RandStream('mt19937ar','Seed',1); best = -1; Jac = [];
for attempt = 1:3
    x = b; f = considered; x(f) = (.5+rand(rs,numel(f),1)).*sign(rand(rs,numel(f),1)-.5); x(nonzeros(at.sigma)) = .3*x(nonzeros(at.sigma)); n = numel(f); A = zeros(numel(moments(x)),n);
    for i = 1:n, y = x; y(f(i)) = y(f(i))+1e-30i; A(:,i) = imag(moments(y))/1e-30; end
    size_ = vecnorm(A); r = rank(A./max(size_,1e-12),1e-8); if r > best, best = r; Jac = A./max(size_,1e-12); end
end
c.Missing = size(Jac,2)-best; c.Left = c.Missing;
if c.Missing == 0, return, end
c.Involved = sort(considered(sum(null(Jac,1e-8).^2,2) > 1e-10));

% which of these loadings have to be held
kept = true(1,numel(considered));
for i = 1:size(c.Single,1)
    without = kept & considered' ~= c.Single(i,1); left = nnz(without)-rank(Jac(:,without),1e-8);
    if left < c.Left, kept = without; c.Left = left; c.Hold(end+1,1) = i; end
end
if c.Left > 0
    rest = considered(kept); rest = rest(sum(null(Jac(:,kept),1e-8).^2,2) > 1e-10);
    for l = 1:L
        mine = [reshape(at.A(:,l),[],1);at.load(l,:)']; if K > 0, mine = [mine;at.G(:,l)]; end, if ~isempty(at.bs), mine = [mine;at.bs(l)]; end %#ok<AGROW>
        if any(ismember(mine,rest)), c.LeftLatent(end+1,1) = l; end
    end
end

    function m = moments(x)
        a = x(at.A); if D*L == 0, a = zeros(D,L); end, a = reshape(a,D,L); s2 = 1+sum(a.*(Sx*a),1); scale = 1./sqrt(s2); G0 = reshape(x(at.G),K,L); G1 = G0; B = reshape(x(at.Bm),K,M);
        C = zeros(K,K+L); F = [zeros(L,K),eye(L)];
        if full == 2, raw = zeros(K+L); raw(place) = x(at.V); raw(sub2ind([K+L K+L],K+(1:L),K+(1:L))) = 1; C = raw(1:K,:); F = raw(K+1:end,:); F = F./sqrt(sum(F.^2,2)); elseif ~isempty(place), v = zeros(K); v(place) = x(at.V); C(:,1:K) = v; end
        if ~isempty(at.bs), g = x(at.bs).'; G1(inLogs,:) = G1(inLogs,:)+repmat(g,nnz(inLogs),1); if alone, G1(end+1,:) = g; C(end+1,:) = 0; B(end+1,:) = 0; end, end
        F = F.*scale.'; C = C+G1*F; % the coefficients given the covariates: what they consist of
        H = zeros(J,L); H(at.load.' > 0) = 1; loads = at.load.'; H(loads > 0) = x(loads(loads > 0)); N = H*F; noise = ones(J,1); noise(type == 0) = exp(2*x(at.sigma(type == 0))); noise(type == 3 | type == 5) = 0;
        unit = ones(J,1); free = sum(N.^2,2)+noise; unit(~own) = 1./sqrt(free(~own)); d = zeros(W,J); d(at.exp > 0) = x(at.exp(at.exp > 0));
        if classes, B = B./sqrt(sum(C.^2,2)+1); t = 1./sqrt(sum(C.^2,2)+1); C = C.*t; G1 = G1.*t; end % the unit of the utility of a class is not known, as with an ordered indicator
        bySlope = [B,G1*(scale.'.*a.'),zeros(size(G1,1),W)]*R.'; answers = unit.*[zeros(J,M),H*(scale.'.*a.'),d.']*R.'; N = unit.*N;
        V = C*C.'; V = V(tril(true(size(V,1)))); if ~panel, V = V([]); end
        Q = N*N.'; Q = Q(tril(true(J),-1)); T = C*N.'; level = free(own);
        m = [bySlope(:);answers(:);V(:);T(:);Q(:);level(:)];
    end
end

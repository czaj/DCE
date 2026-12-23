function [panel,S,Sm,Ss,Su] = mxl_choice(Y,X,M,Xs,E,opt,mu,bm,VC,bs,meanDraw,scaleDraw,heldAt)
% Conditional panel probabilities and draw-level log-probability derivatives.
% heldAt (optional, NVarA x 1): a coefficient with a finite entry is held at that
% value in every draw instead of following its distribution, NaN leaves it as it
% is. The value is on the scale of the coefficient: after exp for a lognormal, a
% WTP in WTP space. The derivatives of a held coefficient are zero.
K = opt.NVarA;
R = opt.NRep;
W = opt.WTP_space;
mapping = opt.WTP_matrix;
lognormal = opt.Dist(:) == 1;
if nargin < 11 || isempty(meanDraw), meanDraw = 0; end
if nargin < 12 || isempty(scaleDraw), scaleDraw = 1; end
if nargin < 13 || isempty(heldAt), heldAt = NaN(K,1); held = false(K,1); else, held = ~isnan(heldAt(:)); end
anyHeld = any(held);
available = ~isnan(Y);
chosen = Y == 1;
X(~available,:) = 0;
if size(M,2) > 1, M(:,~available) = 0; end
if isempty(Xs), Xs = zeros(numel(Y),0); end
Xs(~available,:) = 0;
if isempty(bs), scale = 1; else, scale = exp(Xs*bs); end
X = X.*scale;
base = mu + meanDraw + VC*E;
varying = size(M,2) > 1;
if ~varying
    z = base + bm*M;
    z(lognormal,:) = exp(z(lognormal,:));
    if anyHeld, z(held,:) = repmat(heldAt(held),1,R); end
    beta = z;
    if W > 0, beta(1:K-W,:) = z(1:K-W,:).*z(mapping,:); end
    V = (X*beta).*scaleDraw;
else
    % One alternative-by-draw buffer per attribute, not rows-by-K-by-R.
    fit = bm*M;
    V = zeros(size(X,1),R);
    costZ = cell(W,1);
    costX = cell(W,1);
    for c = 1:W
        k = K-W+c;
        zc = base(k,:) + fit(k,:)';
        if lognormal(k), zc = exp(zc); end
        if held(k), zc = heldAt(k); end
        costZ{c} = zc;
        costX{c} = X(:,k);
    end
    for k = 1:K-W
        zk = base(k,:) + fit(k,:)';
        if lognormal(k), zk = exp(zk); end
        if held(k), zk = heldAt(k); end
        term = X(:,k).*zk;
        if W > 0
            c = mapping(k)-(K-W);
            costX{c} = costX{c} + term;
        else
            V = V + term;
        end
    end
    for c = 1:W, V = V + costX{c}.*costZ{c}; end
    V = V.*scaleDraw;
end
V(~available,:) = 0;
P = choiceProbabilities(V,available,opt);
panel = prod(P(chosen,:),1);
overflow = isnan(panel);
if any(overflow) && any(lognormal)
    % A lognormal coefficient, or its product with a WTP, is beyond realmax in these
    % draws and the utilities are 0*Inf or Inf-Inf. The other draws are left as they are.
    VLimit = utilitiesAtLimit(X,base(:,overflow),bm*M,lognormal,W,mapping,heldAt);
    PLimit = choiceProbabilities(VLimit,available,opt);
    panelLimit = prod(PLimit(chosen,:),1);
    % Only 0 and 1 are certain limits. With a tie in the overflowing attribute the
    % smaller coefficients decide and are lost here: leave NaN, the point is rejected.
    unsure = panelLimit > 0 & panelLimit < 1;
    if ~isscalar(scaleDraw), unsure = unsure | ~(scaleDraw(overflow) > 1e-100); end % also NaN
    panelLimit(unsure) = NaN;
    panel(overflow) = panelLimit;
end
if nargout == 1, return; end
Ss = zeros(size(Xs,2),R);
Su = [];
if size(Xs,2) > 0 || nargout > 4
    weightedV = (chosen-P).*V;
    Su = sum(weightedV,1);
    Ss = Xs'*weightedV;
end
S = zeros(K,R);
Sm = zeros(K*size(M,1),R);
if ~varying
    D = (sum(X(chosen,:),1)' - X'*P).*scaleDraw;
    S = D;
    if W > 0
        S(1:K-W,:) = D(1:K-W,:).*z(mapping,:);
        for k = K-W+1:K
            linked = mapping == k;
            S(k,:) = D(k,:) + sum(D(linked,:).*z(linked,:),1);
        end
    end
    S(lognormal,:) = S(lognormal,:).*z(lognormal,:);
    if anyHeld, S(held,:) = 0; end
    for m = 1:size(M,1), Sm((m-1)*K+(1:K),:) = S.*M(m); end
else
    Q = chosen-P;
    for k = 1:K
        if held(k), continue; end
        if W > 0 && k > K-W
            c = k-(K-W);
            J = costX{c}.*scaleDraw;
            zk = costZ{c};
        else
            J = X(:,k).*scaleDraw;
            if W > 0, J = J.*costZ{mapping(k)-(K-W)}; end
            zk = base(k,:) + fit(k,:)';
            if lognormal(k), zk = exp(zk); end
        end
        if lognormal(k), J = J.*zk; end
        A = Q.*J;
        A(~available,:) = 0;
        S(k,:) = sum(A,1);
        Sm(k:K:end,:) = M*A;
    end
end
% At its limit, 0 or 1, a panel probability does not react to the parameters. The scores
% can overflow there also when the utilities do not.
settled = (panel == 0 | panel == 1) & ~all(isfinite([S;Sm;Ss;Su]),1);
if any(settled)
    S(:,settled) = 0;
    Sm(:,settled) = 0;
    Ss(:,settled) = 0;
    if ~isempty(Su), Su(settled) = 0; end
end
end

function P = choiceProbabilities(V,available,opt)
% Logit probabilities of the alternatives (rows) in every draw (columns).
R = size(V,2);
U = V;
U(~available,:) = -Inf;
U = reshape(U,[opt.NAlt,opt.NCT,R]);
missingTask = ~any(reshape(available,[opt.NAlt,opt.NCT]),1);
shift = max(U,[],1);
shift(:,missingTask,:) = 0;
U = exp(U-shift);
denominator = sum(U,1);
denominator(:,missingTask,:) = 1;
P = reshape(U./denominator,[opt.NAlt*opt.NCT,R]);
end

function V = utilitiesAtLimit(X,base,fit,lognormal,W,mapping,heldAt)
% Utilities of draws in which exp overflows, divided by a common factor per draw so
% that the largest coefficient is 1e100. The coefficients keep their proportions,
% computed in logs, and differences of this size give the same choice probabilities,
% 0 or 1, as the utilities themselves. NaN in the parameters or draws stays NaN.
[K,R] = size(base);
a = reshape(base,[1,K,R]) + fit'; % one row, or one per alternative
signs = ones(size(a));
signs(:,~lognormal,:) = sign(a(:,~lognormal,:));
logs = a;
logs(:,~lognormal,:) = log(abs(a(:,~lognormal,:)));
heldAt = heldAt(:)';
held = ~isnan(heldAt);
signs(:,held,:) = repmat(sign(heldAt(held)),[size(a,1),1,R]);
logs(:,held,:) = repmat(log(abs(heldAt(held))),[size(a,1),1,R]);
if W > 0
    signs(:,1:K-W,:) = signs(:,1:K-W,:).*signs(:,mapping,:);
    logs(:,1:K-W,:) = logs(:,1:K-W,:) + logs(:,mapping,:);
end
largest = max(max(logs,[],1),[],2);
V = reshape(sum(X.*signs.*exp(logs-largest+log(1e100)),2),[size(X,1),R]);
end

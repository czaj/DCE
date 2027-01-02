function [f,g,post] = hybrid_is_block(d,p,q,u,need)
% Likelihood of HMXL with importance-sampled draws, for a block of units (kernel of hybrid_importance.m).
%
%   f     minus the logarithm of the simulated likelihood of every unit
%   g     its gradient (units x parameters, the sign of f), if need is true
%   post  what the next proposal is made from (only with three outputs)
%
% d, p  data and parameters (hybrid_prepare, hybrid_parameters); FullCov 0 or 1
% q     draws: a unit is one randomized net of q.R points for one respondent (q.owner)
%         p0  the parameters at which the draws were made
%         F   coefficients x points x units: the standard normal variates behind the
%             coefficients when the draws were made
%         w   coefficients x 1 x units, from 0 to 1: how far the value of a coefficient
%             follows its level (mean, covariates, latent variables, other coefficients)
%             when the parameters change
%         Z   latent variables x points x units: the normalised latent variable where
%             q.cL is true, its standard normal disturbance eps where it is false
%         lw  minus the log density of the draws in these coordinates
%         follow  (coefficients, then latent variables) x coefficients x units, or no such field:
%             how far the values in the rows follow the level of the coefficient in the column
%         lead    coefficients x 1: those constant or with a small random part. The others follow
%             their value, not only their level
%         mid     latent variables x 1 x units: where the latent variables that follow see
%             the change of an interaction with them
%         first   1 x points x units, or no such field: how far a draw belongs to the first of
%             the two t distributions of the proposal (only for post)
%         each    when there is such a field: f is the log-likelihood of every draw (1 x points x units), without weights
% u     the units of this block
%
% With w = 0 ("centred" form) the value of the coefficient stays as it is and its density
% moves, with w = 1 the value moves and its density stays, as in the ordinary simulated
% likelihood; between them both do. All forms give the same integral, but not the same
% noise. The scores of the level are w*S+(1-w)*H, where S is the derivative of the
% likelihood of the choices and H that of the density of the coefficient: S has little
% noise where the choices of the respondent say little about the coefficient, H where they
% say much, and where they say about as much as the density, the noise of S and H cancels.
% The draws that count for a respondent who chooses almost without error lie between sharp limits,
% which move with the levels. When the values of the other coefficients and of the latent
% variables move as well, as C = follow says, most draws stay on their side of the limits: the
% score of a level gets the term C'*(S-H) of those that move. S-H has the posterior mean zero for
% everything that has a density, so that only the noise changes. This matters most for a constant
% coefficient, which has no density, and for one with a small random part, whose density is too
% narrow: they have only S.
o = d.opt; K = o.NVarA; L = o.NLatent; D = o.NVarStr; R = q.R;
o.NRep = R; d.opt = o;
who = q.owner(u); n = numel(u); p0 = q.p0;
F = q.F(:,:,u); Z = q.Z(:,:,u); lw = q.lw(:,:,u); part = q.w(:,:,u); cL = q.cL(:,:,u);
if isa(p.mu,'gpuArray') && ~isa(F,'gpuArray')
    F = gpuArray(F); Z = gpuArray(Z); lw = gpuArray(lw); part = gpuArray(part); cL = gpuArray(cL);
end
following = isfield(q,'follow') && ~isempty(q.follow);
partial = any(part(:) < 1) || following;
taskMeans = o.mCT ~= 0 && o.NVarM > 0; % covariates of the means that vary between choice tasks

% latent variables and their disturbances
x = reshape(d.Xstr(who,:)',D,1,n);
index = pagemtimes(p.bstr',x)-p.mean;
LV = choose(cL,Z,(index+Z)./p.s);
eps_ = choose(cL,p.s.*Z-index,Z);
T = p.V(:,1:K); t = diag(T); divisor = t+(t == 0);
M = d.M(:,:,who);
first = LV; push = 0;
if following
    C = q.follow(:,:,u); mid = q.mid(:,:,u); lead = q.lead(:); t1 = lead.*t;
    if isa(F,'gpuArray') && ~isa(C,'gpuArray'), C = gpuArray(C); mid = gpuArray(mid); end
    ahead = p.mu-p0.mu+pagemtimes(p.bl-p0.bl,mid)+t1.*F; % the same for all values of the latent variables: their density does not change its form
    if ~taskMeans && o.NVarM > 0, ahead = ahead+pagemtimes(p.bm-p0.bm,M); end
    push = pagemtimes(C(K+1:end,:,:),ahead); LV = LV+push; eps_ = eps_+p.s.*push;
end

% coefficients (their indices) and the standard normal variates behind them
level = p.mu+pagemtimes(p.bl,LV);
if ~taskMeans && o.NVarM > 0, level = level+pagemtimes(p.bm,M); end
if partial
    T0 = p0.V(:,1:K); t0 = diag(T0);
    ratio = t./(t0+(t0 == 0)); ratio(ratio <= 0) = NaN; % hybrid_importance halves or doubles t at most where w < 1
    width = choose(part == 1,t,t0.*ratio.^part);
    density = sum(choose(part == 1,0,(1-part).*log(ratio)),1);
    level0 = p0.mu+pagemtimes(p0.bl,choose(cL,Z,(pagemtimes(p0.bstr',x)-p0.mean+Z)./p0.s));
    if ~taskMeans && o.NVarM > 0, level0 = level0+pagemtimes(p0.bm,M); end
    fixed = part == 1; extra = zeros(K,1,'like',F); % fixed: the variates stay as they were drawn
    if following, extra = pagemtimes(C(1:K,:,:),level-level0+t1.*F); fixed = fixed & ~any(C(1:K,:,:) ~= 0,2); end
else
    width = t; density = 0;
end
if o.FullCov == 0 || ~partial
    if ~partial
        eta = F; base = level+pagemtimes(T,F);
    else
        behind = (1-part).*(level-level0)-extra; change = width.*F-behind; % of the value from the present level
        eta = choose(fixed,F,change./divisor); base = level+change;
    end
else
    eta = F; base = F; behind = F;
    for k = 1:K
        rest = level(k,:,:); rest0 = level0(k,:,:);
        if k > 1, rest = rest+pagemtimes(T(k,1:k-1),eta(1:k-1,:,:)); rest0 = rest0+pagemtimes(T0(k,1:k-1),F(1:k-1,:,:)); end
        behind(k,:,:) = (1-part(k,:,:)).*(rest-rest0)-extra(k,:,:); change = width(k,:,:).*F(k,:,:)-behind(k,:,:);
        eta(k,:,:) = choose(fixed(k,:,:),F(k,:,:),change/divisor(k)); base(k,:,:) = rest+change;
    end
end

% choices and indicators
if taskMeans, bm = p.bm; else, M = zeros(0,1,n,'like',F); bm = zeros(K,0,'like',F); end
scale = exp(pagemtimes(p.bsLV',LV));
none = zeros(0,R,n,'like',F);
scores = need || nargout > 2;
if scores
    [measurement,dl,gm] = hybrid_measurement(d,who,LV,p.bmea);
    [panel,S,Sm,Ss,Su] = mxl_choice_pages(d.X(:,:,who),none,M,d.Xs(:,:,who),d.Y(:,:,who),d.A(:,:,who),...
        o,0,bm,zeros(K,0,'like',F),p.bs,base,scale);
else
    measurement = hybrid_measurement(d,who,LV,p.bmea);
    panel = mxl_choice_pages(d.X(:,:,who),none,M,d.Xs(:,:,who),d.Y(:,:,who),d.A(:,:,who),...
        o,0,bm,zeros(K,0,'like',F),p.bs,base,scale);
end
if isfield(q,'each'), f = log(panel)+log(measurement); g = []; post = []; return, end
w = log(panel)+log(measurement)+lw-(sum(eta.^2,1)+sum(eps_.^2,1))/2-density+sum(cL.*log(p.s),1);
top = max(w,[],2);
w = exp(w-top); total = sum(w,2);
f = reshape(-(top+log(total/R)),n,1);
g = zeros(n,0,'like',F); post = [];
if ~scores, return; end
w = w./total;

% derivatives of the log weight of a draw with respect to the levels of the coefficients
G = S; H = S;
for k = K:-1:1
    h = -eta(k,:,:);
    if o.FullCov > 0 && k < K, h = h+sum(T(k+1:K,k).*G(k+1:K,:,:),1); end
    H(k,:,:) = -h/divisor(k);
    G(k,:,:) = part(k,:,:).*S(k,:,:)+(1-part(k,:,:)).*H(k,:,:);
end
if nargout > 2 % what S needs least noise from: covariance matrix of S-H of all coefficients and latent variables, and with S
    apart = [S-H;dl+pagemtimes(p.bl,'transpose',S,'none')+p.bsLV.*Su-p.s.*eps_]; apart = apart-sum(apart.*w,2);
    post.apart = pagemtimes(apart.*w,'none',apart,'transpose'); post.with = pagemtimes(apart.*w,'none',S,'transpose');
end
direct = G; % G: with what the other coefficients that follow add
if following, others = pagemtimes(C(1:K,:,:),'transpose',S-H,'none'); G = G+others; end
dl = dl+pagemtimes(p.bl,'transpose',G,'none')+p.bsLV.*Su;
if nargout > 2
    e = [eta;eps_];
    post.mean = sum(e.*w,2);
    if isfield(q,'first') % the part of the posterior that belongs to the first t distribution: its weight, sums and sums of products
        w1 = w.*q.first(:,:,u); post.weight1 = sum(w1,2); post.sum1 = sum(e.*w1,2); post.products1 = pagemtimes(e.*w1,'none',e,'transpose');
    end
    e = e-post.mean;
    post.third = sum(e.^3.*w,2);
    post.cov = pagemtimes(e.*w,'none',e,'transpose');
    post.ess = reshape(1./sum(w.^2,2),n,1);
    % simulation variance of the scores of the levels in both forms, and their covariance
    post.moved = [covariance(S,S,w);covariance(dl./p.s,dl./p.s,w)];
    post.kept = [covariance(H,H,w);covariance(eps_,eps_,w)];
    post.both = covariance(S,H,w);
    post.kept([t == 0;false(L,1)],:,:) = inf;
end
if ~need, return; end

wG = G.*w; wA = 0; wV = wG; % wA: through the latent variables that follow, wV: with respect to the random part
if following
    wA = pagemtimes(C(K+1:end,:,:),'transpose',dl-p.s.*eps_,'none').*w; wV = (direct+lead.*others).*w+lead.*wA;
end
own = -(1-part)./divisor; % from the density: the diagonal of the factor is also the width of the random part
if partial, own = own+part./divisor.*sum((S-H).*behind.*w,2); end
if o.FullCov == 0
    gv = sum(wV.*eta,2)+own;
else
    gv = pagemtimes(wG,'none',eta,'transpose');
    gv = reshape(gv,K*K,1,n);
    gv(1:K+1:K*K,:,:) = gv(1:K+1:K*K,:,:)+own;
    gv = gv(p.covIndex,:,:);
end
xc = x-reshape(d.moments.mean(1:D),D,1,1);
wl = dl.*w;
we = eps_.*w;
moved = pagemtimes(sum(wl,2)./p.s,'none',xc,'transpose')-sum(wl.*first+we.*p.s.*push,2).*reshape(p.correction(:,1:D),L,D,1);
kept = sum(we,2).*permute(xc,[2 1 3])+(1-p.s.*sum(we.*LV,2)).*reshape(p.correction(:,1:D),L,D,1);
gs = choose(cL,kept,moved);
gs = reshape(permute(gs,[2 1 3]),D*L,1,n);
gl = pagemtimes(wG,'none',LV,'transpose');
if following, gl = gl+sum(wA,2).*permute(mid,[2 1 3]); end
gl = reshape(gl,K*L,1,n);
level = sum(wG+wA,2);
if taskMeans
    gb = sum(Sm.*w,2);
elseif o.NVarM > 0
    gb = reshape(level.*permute(d.M(:,:,who),[2 1 3]),K*o.NVarM,1,n);
else
    gb = zeros(0,1,n,'like',F);
end
gc = sum(Ss.*w,2);
if o.ScaleLV, gc = [gc;sum(Su.*LV.*w,2)]; end
g = -reshape([level;gv;gb;gl;gc;gs;sum(gm.*w,2)],p.npar,n)';
end

function c = choose(first,a,b)
% a where first is true, b elsewhere (each has one element, or as many as the others, in every dimension)
if all(first(:)) || (isempty(a) && isempty(b)) % empty: no variables that explain the latent variables
    c = a;
elseif ~any(first(:))
    c = b;
else
    full_ = max([size(first,1:3);size(a,1:3);size(b,1:3)],[],1);
    c = repmat(b,full_./size(b,1:3)); a = repmat(a,full_./size(a,1:3)); first = repmat(first,full_./size(first,1:3));
    c(first) = a(first);
end
end

function v = covariance(x,y,w)
v = sum((x-sum(x.*w,2)).*(y-sum(y.*w,2)).*w,2);
end

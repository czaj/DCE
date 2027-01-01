function [e,fit] = hybrid_is_chains(d,p,who,e,fit,iterations,stream)
% Posterior of the standard normal variates of some respondents, by Markov chains (for hybrid_importance.m).
%
%   [e,fit] = hybrid_is_chains(d,p,who,e,fit,iterations,stream)
%
%   d, p        data and parameters (hybrid_prepare, hybrid_parameters)
%   who         the respondents
%   e           variates (coefficients, then latent variables) x chains x respondents: where
%               the chains start; in the output where they end
%   fit         empty for chains that start anywhere; else what the last run returned: mean and
%               cov, the posterior moments, centre and spread, those of two normal
%               distributions that share the posterior between them half and half
%   iterations  length of the chains
%   stream      cell array with a random number stream for every 16 respondents
%
% Weighted draws adapt the proposals of hybrid_importance.m well as long as some of them count. With many random coefficients
% and a respondent who chooses almost without error there may be next to none, and the proposals never find the place where
% the likelihood is. A chain finds it from anywhere. A step is one of elliptical slice sampling: a point on an ellipse
% through the present one and a random one, nearer and nearer to the present one until its density is above a random level
% (Murray, Adams, MacKay 2010), so that there is no step length to choose. The random points come from the model
% distribution at first and later from a t distribution fitted to the chains (Nishihara, Murray, Adams 2014). The chains
% only place the proposals: the weights of the draws make up for what is not exact in them.
[J,C,n] = size(e); K = d.opt.NVarA; nu = 5; TRIES = 12; like = p.mu;
e = cast(e,'like',like); q = struct('R',C,'owner',who(:),'p0',p,'lw',zeros(1,C,n,'like',like),'w',ones(K,1,n,'like',like),'cL',false(J-K,1,n),'each',true);
if isa(like,'gpuArray'), q.cL = gpuArray(q.cL); end
plain = isempty(fit); M = zeros(J,1,n,'like',like); G = repmat(eye(J,'like',like),1,1,n); B = G; % G: factor of the scale matrix of the ellipses, B: its inverse
if plain, updates = unique(round(iterations*[.1 .2 .35 .5 .7])); from = floor(iterations*2/3); else, updates = ceil(iterations/3); from = updates-1; [M,G,B] = scaled(fit.mean,fit.cov,like); end
kept = zeros(J,C,n,iterations); l = logl(e); group = repelem(1:numel(stream),16); group = group(1:n);
for i = 1:iterations
    if any(i == updates)
        h = reshape(permute(kept(:,:,:,max(1,round(i/2)):i-1),[1 2 4 3]),J,[],n); [m,V] = momentsOf(h,C); [M,G,B] = scaled(m,V,like); plain = false;
    end
    z = zeros(J,C,n); u = zeros(TRIES+2,C,n); t = ones(1,C,n);
    for g = 1:numel(stream)
        in = group == g; z(:,:,in) = randn(stream{g},J,C,nnz(in)); u(:,:,in) = rand(stream{g},TRIES+2,C,nnz(in)); t(1,:,in) = gammaincinv(rand(stream{g},1,C,nnz(in)),(nu+J)/2);
    end
    z = cast(z,'like',like); u = cast(u,'like',like);
    if plain, scale = 1; else, scale = sqrt((nu+sum(pagemtimes(B,e-M).^2,1))./(2*cast(t,'like',like))); end % width of the ellipse, given that the point comes from the t distribution
    other = scale.*pagemtimes(G,z); centred = e-M; level = l+rest(e)+log(u(1,:,:));
    angle_ = 2*pi*u(2,:,:); low = angle_-2*pi; high = angle_; open_ = true(1,C,n); next = e; lnext = l;
    for k = 1:TRIES
        x = M+centred.*cos(angle_)+other.*sin(angle_); lx = logl(x); good = open_ & lx+rest(x) > level;
        next = good.*x+~good.*next; lnext(good) = lx(good); open_ = open_ & ~good; if ~any(open_(:)), break, end
        below = angle_ < 0; low(below) = angle_(below); high(~below) = angle_(~below); angle_ = low+(high-low).*u(2+k,:,:);
    end
    e = next; l = lnext; kept(:,:,:,i) = gather(e);
end
e = gather(e); h = reshape(permute(kept(:,:,:,from+1:end),[1 2 4 3]),J,[],n); if size(h,2) > 4096, h = h(:,round(linspace(1,size(h,2),4096)),:); end
fit = struct(); [fit.mean,fit.cov] = momentsOf(h,C); fit.centre = zeros(J,n,2); fit.spread = zeros(J,J,n,2);
for m = 1:n, [fit.centre(:,m,:),fit.spread(:,:,m,:)] = halves(h(:,:,m),fit.mean(:,m),fit.cov(:,:,m)); end
    function y = logl(x)
        q.F = x(1:K,:,:); q.Z = x(K+1:end,:,:); y = hybrid_is_block(d,p,q,1:n,false); y(isnan(y)) = -inf;
    end
    function y = rest(x) % the model distribution relative to the one that the ellipses belong to
        if plain, y = 0; else, y = -sum(x.^2,1)/2+(nu+J)/2*log1p(sum(pagemtimes(B,x-M).^2,1)/nu); end
    end
end

function [M,G,B] = scaled(m,V,like)
[J,n] = size(m); G = zeros(J,J,n); B = G; M = cast(reshape(m,J,1,n),'like',like);
for k = 1:n, c = chol((V(:,:,k)+V(:,:,k)')/2+1e-9*eye(J),'lower'); G(:,:,k) = c; B(:,:,k) = c\eye(J); end
G = cast(G,'like',like); B = cast(B,'like',like);
end

function [m,V] = momentsOf(h,chains)
% Means and covariance matrices of pages of points; with few chains a little of the matrix gives way to its diagonal and to the model distribution.
[J,R,n] = size(h); m = mean(h,2); h = h-m; V = pagemtimes(h,'none',h,'transpose')/R; m = reshape(m,J,n);
share = min(.5,J/(J+R/8)); if R < 8*chains, share = max(share,J/(J+chains)); end
V = (1-share)*V+share*(.2*eye(J)+.8*V.*eye(J));
end

function [centre,spread] = halves(x,m,V)
% Two normal distributions with equal shares for the points x, by the EM algorithm, at first apart in the direction of the most skewed variate.
[J,R] = size(x); sd = sqrt(diag(V)); skewness = mean((x-m).^3,2)./sd.^3; [~,k] = max(abs(skewness)); direction = V(:,k)/sd(k)*(1-2*(skewness(k) < 0));
centre = [m-.5*direction,m+1.5*direction]; spread = repmat(V,1,1,2); lp = zeros(2,R);
for round_ = 1:15
    for g = 1:2, c = chol((spread(:,:,g)+spread(:,:,g)')/2+1e-9*eye(J),'lower'); lp(g,:) = -sum((c\(x-centre(:,g))).^2,1)/2-sum(log(diag(c))); end
    w = 1./(1+exp(min(max(lp(2,:)-lp(1,:),-700),700))); w = [w;1-w];
    for g = 1:2
        total = sum(w(g,:)); if total < 2, centre(:,g) = m; spread(:,:,g) = V; continue, end % it covers nothing: start again
        centre(:,g) = x*w(g,:)'/total; y = x-centre(:,g); spread(:,:,g) = ((w(g,:).*y)*y'+J*V)/(total+J);
    end
end
centre = reshape(centre,J,1,2); spread = reshape(spread,J,J,1,2);
end

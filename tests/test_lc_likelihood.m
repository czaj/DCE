function test_lc_likelihood(parts)
% LC: the log-likelihood and the analytical gradient against a direct computation
% with loops over respondents, classes and choice tasks (synthetic data, seconds).
% 'bactiveclass'  scale covariates (INPUT.Xs) together with EstimOpt.BActiveClass: the scale
%                 parameters were read from the wrong place of the parameter vector, so
%                 another function than the likelihood of the model was maximised.
% 'scalewtp'      scale covariates with WTP_space = 2: the analytical gradient stopped with
%                 a reshape error. It equals central differences of the direct likelihood.
% 'scalealternatives'  scale covariates that differ between the alternatives of a choice task: the
%                 gradient took those of the first alternative for the whole task, so the optimizer
%                 stopped away from the maximum. In WTP space (one and two monetary attributes) too.
if nargin < 1, parts = {'bactiveclass','scalewtp','scalealternatives'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% BActiveClass with scale covariates
function part_bactiveclass()
[I,E,b] = choices(3,2,1,0); E.BActiveClass = [1 0 1];
b(5) = b(2); % the second attribute has the same coefficient in both classes
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,0);
LL = -sum(directLC(I,r.EstimOpt,b));
assert(abs(r.LL-LL) < 1e-9*abs(LL),'LC, BActiveClass with Xs: LL %.10f at the starting values, direct %.10f.',r.LL,LL);
r = estimate(b,I,R,E,O,[]);
full = [reshape(r.DetailsA(:,1:4:end),[],1);reshape(r.DetailsS(:,1:4:end),[],1);reshape(r.DetailsV(:,1:4:end-4),[],1)];
LL = -sum(directLC(I,r.EstimOpt,full));
assert(r.DetailsA(2,1) == r.DetailsA(2,5),'LC, BActiveClass: the constrained coefficient differs between the classes.');
assert(abs(r.LL-LL) < 1e-9*abs(LL),'LC, BActiveClass with Xs: LL %.10f, direct LL at the reported estimates %.10f.',r.LL,LL);
fprintf('LC_BACTIVECLASS_SCALE_PASS LL %.6f\n',LL);
end

%% Scale covariates in WTP space with two monetary attributes
function part_scalewtp()
[I,E,b] = choices(4,2,1,2);
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,0);
f = @(x) sum(directLC(I,r.EstimOpt,x));
assert(abs(r.LL+f(b)) < 1e-9*abs(r.LL),'LC, Xs with WTP_space = 2: LL %.10f, direct %.10f.',r.LL,-f(b));
g = zeros(size(b));
for k = 1:numel(b)
    e = zeros(size(b)); e(k) = 1e-5*max(1,abs(b(k))); g(k) = (f(b+e)-f(b-e))/(2*e(k));
end
gap = max(abs(r.g(:)-g))/max(abs(g));
assert(r.EstimOpt.NumGrad == 0 && gap < 1e-6,'LC, Xs with WTP_space = 2: analytical gradient differs from central differences by %.2g.',gap);
fprintf('LC_SCALE_WTP2_PASS LL %.6f, gradient difference %.1e\n',r.LL,gap);
end

%% Scale covariates that differ between the alternatives of a choice task
function part_scalealternatives()
for W = 0:2
    [I,E,b] = choices(4,2,2,W,true);
    [I,R,E,O] = prepare(I,E);
    r = estimate(b,I,R,E,O,0);
    f = @(x) sum(directLC(I,r.EstimOpt,x)); g = zeros(size(b));
    for k = 1:numel(b)
        e = zeros(size(b)); e(k) = 1e-5*max(1,abs(b(k))); g(k) = (f(b+e)-f(b-e))/(2*e(k));
    end
    gap = max(abs(r.g(:)-g))/max(abs(g));
    assert(abs(r.LL+f(b)) < 1e-9*abs(r.LL) && r.EstimOpt.NumGrad == 0 && gap < 1e-6,'LC, Xs by alternative, WTP_space = %d: LL %.10f, direct %.10f; analytical gradient differs from central differences by %.2g.',W,r.LL,-f(b),gap);
end
fprintf('LC_SCALE_BY_ALTERNATIVE_PASS gradient difference %.1e\n',gap);
end

%% Helpers
function [I,E,b] = choices(K,C,S,W,alternatives)
% Synthetic choices of two latent classes: K attributes (the last W are monetary and enter
% with a minus sign), S respondent-specific scale covariates (0/1). b is the full parameter
% vector [attributes by class; scale by class; class membership], used as starting values.
% alternatives = true: the scale covariates are drawn for every alternative of every choice task.
rng(3,'twister'); N = 80; T = 5; A = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2:K) = randn(2,T,N,K-1);
X(1:2,:,:,K-max(W,1)+1:K) = -abs(X(1:2,:,:,K-max(W,1)+1:K));
B = [1.1 -.4;.7 .3;.6 1.3;.9 .5]; B = B(1:K,1:C); bs = repmat([.4 -.3],S,1); theta = .3;
xs = double(rand(N,S) > .5); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); scale = 1; if S > 0, scale = exp(xs(n,:)*bs(:,c)); end
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c)*scale,A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if S > 0, I.Xs = repelem(xs,A*T,1); end
if nargin > 4 && alternatives, I.Xs = double(rand(A*T*N,S) > .5); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',C,'WTP_space',W);
b = [B(:);bs(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lc_likelihood'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function r = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LC from the starting values b; maxIter = 0 returns the likelihood and the gradient at b.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; R.LC.b0 = b(:);
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[~,r] = evalc('LC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function nll = directLC(I,E,b)
% Minus log-likelihood of every respondent; b = [attributes K x C; scale S x C; membership].
N = E.NP; T = E.NCT; A = E.NAlt; C = E.NClass; K = size(I.Xa,2); S = 0; if isfield(I,'Xs'), S = size(I.Xs,2); end
B = reshape(b(1:K*C),K,C); bs = reshape(b(K*C+(1:S*C)),S,C); theta = [reshape(b((K+S)*C+1:end),1,C-1),0];
if E.WTP_space > 0, B(1:K-E.WTP_space,:) = B(1:K-E.WTP_space,:).*B(E.WTP_matrix,:); end
share = exp(theta)/sum(exp(theta)); nll = zeros(N,1);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); P = ones(1,C);
    for c = 1:C
        for t = 1:T
            r = rows((t-1)*A+(1:A)); y = I.Y(r); a = ~isnan(y); scale = 1;
            if ~any(a), continue, end
            if S > 0, scale = exp(I.Xs(r(a),:)*bs(:,c)); end
            p = exp(I.Xa(r(a),:)*B(:,c).*scale); p = p/sum(p); y = y(a);
            P(c) = P(c)*p(y == 1);
        end
    end
    nll(n) = -log(P*share');
end
end

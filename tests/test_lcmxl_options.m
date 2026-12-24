function test_lcmxl_options(parts)
% LCMXL: options that stopped the model, were ignored or gave another model than the one
% asked for (synthetic data, a few seconds each part).
% 'constvaractive'  EstimOpt.ConstVarActive = 1 (fmincon with equality constraints): LCMXL
%          stopped before the estimation (the fmincon options have no HessUpdate property),
%          and the constraints held the parameters with BActive = 0 at zero instead of their
%          starting values. The result equals the one of fminunc with the same BActive.
% 'constant'  Dist = -1 (a coefficient without variation in its class) with pseudo-random
%          (Draws = 1) or Latin hypercube draws (Draws = 2): the draws of that coefficient
%          were set to zero only for the quasi-random draws, otherwise it was normally
%          distributed with its st. deviation held at the starting value. The likelihood
%          equals a direct computation with a constant coefficient for every type of draws.
% 'distributions'  Dist = 3 ... 7 (triangular, Weibull, sinh-arcsinh, Johnson) are listed in the
%          header and are not implemented: such a coefficient was normal with pseudo-random
%          draws and mean + sd*u, u uniform on (0,1), with quasi-random draws, without a
%          word. The model now stops with the error LCMXL:Dist; -1, 0, 1 and 2 still run.
% 'scores'  EstimOpt.Scores = 1 with unavailable alternatives: the model stopped after the
%          estimation (BayesScoresLCMXL assumed NAlt alternatives in every completed task).
%          Posterior class probabilities and posterior means of the coefficients equal a
%          direct computation, with unavailable alternatives and skipped choice tasks.
if nargin < 1, parts = {'constvaractive','constant','distributions','scores'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Equality constraints (fmincon)
function part_constvaractive()
[I,E,b] = choices(); b(1) = .9; active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active;
held = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R1,F,O] = prepare(I,E); R1.MNL = R.MNL; F.BActive = active;
assert(isa(O,'optim.options.Fmincon'),'DataCleanDCE should return fmincon options for ConstVarActive = 1.');
r = estimate(held.bhat,J,R1,F,O,[]); % from the solution of fminunc: the two optimizers need not reach the same local maximum
assert(abs(r.bhat(1)-b(1)) < 1e-8 && isnan(r.std(1)),'LCMXL, ConstVarActive = 1: the held parameter is %.6f, its starting value %.6f.',r.bhat(1),b(1));
assert(abs(r.LL-held.LL) < 1e-4 && max(abs(r.bhat-held.bhat)) < 1e-2,'LCMXL, ConstVarActive = 1: LL %.6f, with fminunc and the same BActive %.6f; estimates differ by %.2g.',r.LL,held.LL,max(abs(r.bhat-held.bhat)));
assert(all(isfinite(r.std(2:end))) && r.stats(9) == numel(b)-1,'LCMXL, ConstVarActive = 1: standard errors of the free parameters or the number of parameters.');
fprintf('LCMXL_CONSTVARACTIVE_PASS LL %.6f (fminunc %.6f), held parameter %.6f\n',r.LL,held.LL,r.bhat(1));
end

%% A coefficient without variation in its class, by type of draws
function part_constant()
[I,E,b] = choices(); E.Dist = [-1 0 1]; Dist = repmat([-1;0;1],1,2);
for draws = [1 2 3 6]
    F = E; F.Draws = draws;
    [J,R,F,O] = prepare(I,F);
    r = estimate(b,J,R,F,O,0);
    LL = -sum(directLCMXL(J,r.EstimOpt,b,r.err,Dist));
    assert(all(r.err([1 4],:) == 0,'all'),'LCMXL, Dist = -1, Draws %d: the constant coefficient has draws (largest %.2f).',draws,max(abs(r.err([1 4],:)),[],'all'));
    assert(abs(r.LL-LL) < 1e-9*abs(LL),'LCMXL, Dist = -1, Draws %d: LL %.10f, direct with a constant coefficient %.10f.',draws,r.LL,LL);
    fprintf('LCMXL_CONSTANT_PASS Draws %d: LL %.6f\n',draws,LL);
end
end

%% Distributions that LCMXL does not have
function part_distributions()
[I,E,b] = choices();
for dist = 3:7
    F = E; F.Dist = [0 dist 1]; [J,R,F,O] = prepare(I,F); id = '';
    try
        estimate(b,J,R,F,O,0);
    catch problem
        id = problem.identifier;
    end
    assert(strcmp(id,'LCMXL:Dist'),'LCMXL, Dist = %d: expected the error LCMXL:Dist, got "%s".',dist,id);
end
F = E; F.Dist = [-1 2 1 0 0 1]; [J,R,F,O] = prepare(I,F); r = estimate(b,J,R,F,O,0);
LL = -sum(directLCMXL(J,r.EstimOpt,b,r.err,reshape(F.Dist,3,2)));
assert(abs(r.LL-LL) < 1e-9*abs(LL),'LCMXL, Dist = [-1 2 1; 0 0 1]: LL %.10f, direct %.10f.',r.LL,LL);
fprintf('LCMXL_DISTRIBUTIONS_PASS Dist 3-7 stop with LCMXL:Dist; -1, 0, 1, 2 give LL %.6f\n',LL);
end

%% Individual scores with unavailable alternatives and skipped choice tasks
function part_scores()
[I,E,b] = choices(true); E.Scores = 1; Dist = repmat([0;0;1],1,2);
[J,R,F,O] = prepare(I,E);
r = estimate(b,J,R,F,O,5);
[nll,posterior,scores] = directLCMXL(J,r.EstimOpt,r.bhat,r.err,Dist);
assert(abs(r.LL+sum(nll)) < 1e-9*abs(r.LL),'LCMXL with unavailable alternatives: LL %.10f, direct %.10f.',r.LL,-sum(nll));
gapP = max(abs(r.PScores-posterior),[],'all'); gapB = max(abs(r.BScores-scores),[],'all');
assert(gapP < 1e-10 && gapB < 1e-10,'LCMXL, Scores with unavailable alternatives: posterior class probabilities differ by %.2g, posterior means of the coefficients by %.2g.',gapP,gapB);
fprintf('LCMXL_SCORES_MISSING_PASS differences from the direct computation: %.1e (classes), %.1e (coefficients)\n',gapP,gapB);
end

%% Helpers
function [I,E,b] = choices(missing)
% Synthetic choices of two latent classes with three normally distributed coefficients in
% each (the third one, of minus the cost, is lognormal in the model). b is the parameter
% vector of the model without correlations: [means by class; st. deviations by class;
% class membership], used as starting values. missing = true: the last alternative is
% unavailable in about a third of the choice tasks and every second respondent skips a task.
rng(6,'twister'); N = 100; T = 5; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; S = [.5 .4;.4 .5;.3 .3]; theta = .3; Y = zeros(A,T,N); M = false(A,T,N);
if nargin > 0 && missing, M(A,rand(T,N) < 1/3) = true; for n = 1:2:N, M(:,2+mod(n,T-1),n) = true; end, end
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); a = B(:,c)+S(:,c).*randn(K,1); a(3) = B(3,c)*exp(S(3,c)*randn);
    u = reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(A,T))); u(M(:,:,n)) = -Inf;
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
Y(M) = NaN;
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if any(M(:)), I.MissingInd = double(M(:)); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'WTP_space',0,'FullCov',0,'Dist',[0 0 1],'NRep',20,'Drawskeep',1);
M = B; M(3,:) = log(M(3,:));
b = [M(:);S(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lcmxl_options'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
if E.ConstVarActive == 0, [~,R.MNL] = evalc('MNL(I,R,E,O)'); end % with constraints MNL would ask for its own BActive
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LCMXL from the starting values b ([] = the model's own); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; name = 'LCMXL_d'; if E.FullCov == 1, name = 'LCMXL'; end
if ~isempty(b), R.(name).b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LCMXL(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function [nll,posterior,scores] = directLCMXL(I,E,b,err,Dist)
% Minus simulated log-likelihood of every respondent of the model without correlations,
% from the draws of the model (rows: coefficients by class, columns: draws by respondent);
% posterior class probabilities and posterior means of the coefficients (N x K).
% b = [means K x C; st. deviations K x C; class membership]; Dist: K x C, -1 constant,
% 0 normal, 1 lognormal, 2 normal censored at zero.
N = E.NP; T = E.NCT; A = E.NAlt; C = E.NClass; R = E.NRep; K = size(I.Xa,2);
m = reshape(b(1:K*C),K,C); s = reshape(b(K*C+(1:K*C)),K,C); share = [1/(1+exp(-b(end))),1/(1+exp(b(end)))];
nll = zeros(N,1); posterior = zeros(N,C); scores = zeros(N,K);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T); P = zeros(1,C); means = zeros(K,C);
    for c = 1:C
        a = m(:,c)+s(:,c).*err((c-1)*K+(1:K),(n-1)*R+(1:R)); d = Dist(:,c);
        a(d == -1,:) = repmat(m(d == -1,c),1,R); a(d == 1,:) = exp(a(d == 1,:)); a(d == 2,:) = max(a(d == 2,:),0);
        p = ones(1,R);
        for t = 1:T
            r = rows((t-1)*A+(1:A)); y = I.Y(r); ok = ~isnan(y);
            if ~any(ok), continue, end
            u = exp(I.Xa(r(ok),:)*a); u = u./sum(u,1); y = y(ok); p = p.*u(y == 1,:);
        end
        P(c) = mean(p); means(:,c) = a*p'/sum(p);
    end
    nll(n) = -log(P*share'); posterior(n,:) = P.*share/(P*share'); scores(n,:) = (means*posterior(n,:)')';
end
end

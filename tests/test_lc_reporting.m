function test_lc_reporting(parts)
% LC: what the model reports, against a direct computation with loops over
% respondents, classes and choice tasks (synthetic data, seconds).
% 'missing'  Ben-Akiva-Lerman's pseudo-R2 with missing choice tasks: the probability of a
%            respondent's choices was raised to 1/NCT instead of 1 over the number of tasks
%            he or she completed; with an unavailable alternative in every task the model
%            stopped after the estimation.
% 'bactiveclass'  Results.bhat with EstimOpt.BActiveClass: it held the coefficients of the
%            first class and the class-membership parameters of the first class only. It is
%            the vector of all classes, which the model takes back as starting values.
% 'classscores'  EstimOpt.ClassScores = 1 was ignored. Results.ClassScores holds the posterior
%            class membership probabilities of every respondent (Bayes rule), also with
%            missing choice tasks and with BActiveClass.
if nargin < 1, parts = {'missing','bactiveclass','classscores'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Missing choice tasks and unavailable alternatives
function part_missing()
[I,E,b] = choices('tasks');
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,0);
[nll,tasks] = directLC(I,r.EstimOpt,b);
assert(any(tasks < E.NCT) && abs(r.LL+sum(nll)) < 1e-9*abs(r.LL),'LC with missing choice tasks: LL %.10f, direct %.10f.',r.LL,-sum(nll));
R2 = mean(exp(-nll./tasks));
assert(abs(r.stats(4)-R2) < 1e-12,'LC with missing choice tasks: Ben-Akiva-Lerman pseudo-R2 %.6f, direct %.6f.',r.stats(4),R2);
assert(r.stats(7) == sum(tasks),'LC with missing choice tasks: %d observations reported, %d choices made.',r.stats(7),sum(tasks));
fprintf('LC_MISSING_TASKS_PASS pseudo-R2 %.6f (%.6f with all tasks in the exponent)\n',R2,mean(exp(-nll/E.NCT)));
[I,E,b] = choices('alternative');
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,0);
nll = directLC(I,r.EstimOpt,b);
assert(abs(r.LL+sum(nll)) < 1e-9*abs(r.LL),'LC with an unavailable alternative in every task: LL %.10f, direct %.10f.',r.LL,-sum(nll));
assert(abs(r.stats(4)-mean(exp(-nll/E.NCT))) < 1e-12,'LC with an unavailable alternative in every task: Ben-Akiva-Lerman pseudo-R2.');
fprintf('LC_UNAVAILABLE_ALTERNATIVE_PASS LL %.6f\n',r.LL);
end

%% Results.bhat with coefficients constrained equal between the classes
function part_bactiveclass()
[I,E,b] = choices('none'); E.BActiveClass = [1 0 1]; b(5) = b(2);
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,[]);
full = [reshape(r.DetailsA(:,1:4:end),[],1);reshape(r.DetailsV(:,1:4:end-4),[],1)];
assert(numel(r.std) == numel(b)-1 && r.DetailsA(2,1) == r.DetailsA(2,5),'LC, BActiveClass: one coefficient less is estimated and it is equal in both classes.');
assert(isequal(r.bhat,full),'LC, BActiveClass: Results.bhat has %d elements and is not the vector of all classes shown in the table (%d).',numel(r.bhat),numel(full));
nll = directLC(I,r.EstimOpt,r.bhat);
assert(abs(r.LL+sum(nll)) < 1e-9*abs(r.LL),'LC, BActiveClass: LL %.10f, direct LL at Results.bhat %.10f.',r.LL,-sum(nll));
again = estimate(r.bhat,I,R,E,O,0);
assert(abs(again.LL-r.LL) < 1e-9*abs(r.LL),'LC, BActiveClass: Results.bhat as starting values gives LL %.10f, not %.10f.',again.LL,r.LL);
fprintf('LC_BACTIVECLASS_BHAT_PASS %d estimated parameters, %d in Results.bhat\n',numel(r.std),numel(r.bhat));
end

%% Posterior class membership probabilities
function part_classscores()
for variant = 1:3
    kind = {'none','tasks','none'}; [I,E,b] = choices(kind{variant}); E.ClassScores = 1;
    if variant == 3, E.BActiveClass = [1 0 1]; b(5) = b(2); end
    [I,R,E,O] = prepare(I,E);
    r = estimate(b,I,R,E,O,10);
    assert(isfield(r,'ClassScores'),'LC: EstimOpt.ClassScores = 1 returns no Results.ClassScores.');
    full = [reshape(r.DetailsA(:,1:4:end),[],1);reshape(r.DetailsV(:,1:4:end-4),[],1)];
    [~,~,P,share] = directLC(I,r.EstimOpt,full); posterior = P.*share./sum(P.*share,2);
    gap = max(abs(r.ClassScores-posterior),[],'all');
    assert(isequal(size(r.ClassScores),[E.NP,2]) && gap < 1e-12,'LC, ClassScores, variant %d: posterior class probabilities differ from Bayes'' rule by %.2g.',variant,gap);
    off = estimate(b,I,R,setfield(E,'ClassScores',0),O,10); %#ok<SFLD>
    assert(~isfield(off,'ClassScores') && isequal(off.bhat,r.bhat),'LC: ClassScores = 0 must return no scores and the same estimates.');
end
fprintf('LC_CLASSSCORES_PASS difference from Bayes'' rule %.1e\n',gap);
end

%% Helpers
function [I,E,b] = choices(missing)
% Synthetic choices of two latent classes with three attributes. missing: 'none',
% 'tasks' (a quarter of the choice tasks is missing) or 'alternative' (the last
% alternative is unavailable in every task). b is the full parameter vector
% [attributes by class; class membership], used as starting values.
rng(4,'twister'); N = 80; T = 5; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; theta = .3; Y = zeros(A,T,N); M = zeros(A,T,N);
if strcmp(missing,'tasks'), skip = rand(T,N) < .25; skip(1,:) = false; M(:,skip) = 1; end
if strcmp(missing,'alternative'), M(A,:,:) = 1; end
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta)));
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c),A,T)-log(-log(rand(A,T))); u(M(:,:,n) == 1) = -Inf;
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
Y(M == 1) = NaN;
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if any(M(:)), I.MissingInd = M(:); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'WTP_space',0);
b = [B(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lc_reporting'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LC from the starting values b; maxIter = 0 returns the likelihood and the statistics at b.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; R.LC.b0 = b(:);
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function [nll,tasks,P,share] = directLC(I,E,b)
% Minus log-likelihood and number of completed choice tasks of every respondent, the
% probabilities of his or her choices in each class (P) and the class shares;
% b = [attributes K x C; class membership].
N = E.NP; T = E.NCT; A = E.NAlt; C = E.NClass; K = size(I.Xa,2);
B = reshape(b(1:K*C),K,C); theta = [reshape(b(K*C+1:end),1,C-1),0];
share = exp(theta)/sum(exp(theta)); nll = zeros(N,1); tasks = zeros(N,1); P = ones(N,C);
for n = 1:N
    rows = (n-1)*A*T+(1:A*T);
    for t = 1:T
        r = rows((t-1)*A+(1:A)); y = I.Y(r); a = ~isnan(y);
        if ~any(a), continue, end
        tasks(n) = tasks(n)+1; y = y(a);
        for c = 1:C
            p = exp(I.Xa(r(a),:)*B(:,c)); p = p/sum(p); P(n,c) = P(n,c)*p(y == 1);
        end
    end
    nll(n) = -log(P(n,:)*share');
end
end

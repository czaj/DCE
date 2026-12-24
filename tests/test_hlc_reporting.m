function test_hlc_reporting(parts)
% HLC: what the model reports, against direct computations (synthetic data, seconds).
% 'stats'  "LL at constant(s) only" and McFadden's pseudo-R2: the log-likelihood of HLC is
%          that of the choices and the indicators together, but it was compared with the
%          constants-only model of the choices alone, so the pseudo-R2 was far too low and
%          usually negative. As in HMNL and HMXL the reference is now MNL0 with MIMIC0.
% 'null'   the measurement model with constants only (Results.MIMIC0), which enters LL at
%          constants: its optimizer started at 0.001 for every parameter, where the likelihood of
%          an indicator far from zero is flat (a mean of 100: LL -69078 for 100 respondents),
%          it left out the weights, and it censored counts at 80, which the likelihood of HLC does
%          not. It equals the closed form for weighted data.
% 'nomnl0'  Results_old without the constants-only model of DataCleanDCE (MNL0): HLC stopped
%          after the estimation. The two statistics that need the model are NaN.
% 'oneclass'  EstimOpt.NClass = 1 stopped after the estimation with an unrelated message;
%          it is refused at the start with the error HLC:NClass.
% 'shares'  average class probabilities: they were computed at LV = Xstr*bstr, without the
%          error term of the latent variable and without its standardisation, so they were
%          not the shares of the estimated model, and their standard errors left out the
%          structural parameters. They equal the mean over respondents and draws of the
%          class probabilities, computed here from the draws made outside the model; the
%          standard errors equal the delta method with another step.
if nargin < 1, parts = {'stats','null','nomnl0','oneclass','shares'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Log-likelihood at constants only
function part_stats()
[I,E,b] = choices();
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,5);
y = reshape(I.Y,E.NAlt,[]); n = sum(y,2); choicesOnly = sum(n.*log(n/sum(n)));
m = I.Xmea(1:E.NAlt*E.NCT:end,:); levels = accumarray(m(:,2),1);
indicators = sum(log(normpdf(m(:,1),mean(m(:,1)),std(m(:,1),1))))+sum(levels.*log(levels/sum(levels)));
assert(abs(R.MNL0.LL-choicesOnly) < 1e-6*abs(choicesOnly) && abs(r.MIMIC0.LL-indicators) < 1e-5*abs(indicators),...
    'HLC: the models with constants only have LL %.4f (choices, direct %.4f) and %.4f (indicators, direct %.4f).',R.MNL0.LL,choicesOnly,r.MIMIC0.LL,indicators);
assert(abs(r.stats(2)-(choicesOnly+indicators)) < 1e-5*abs(indicators),'HLC: LL at constants only is reported as %.4f; choices and indicators together give %.4f (choices alone %.4f).',r.stats(2),choicesOnly+indicators,choicesOnly);
assert(abs(r.stats(3)-(1-r.LL/(choicesOnly+indicators))) < 1e-6 && r.stats(3) > 0,'HLC: McFadden''s pseudo-R2 is reported as %.4f; 1 - LL/LL0 is %.4f.',r.stats(3),1-r.LL/(choicesOnly+indicators));
fprintf('HLC_STATS_PASS LL %.4f, LL at constants %.4f, McFadden''s pseudo-R2 %.4f\n',r.LL,r.stats(2),r.stats(3));
end

%% The measurement model with constants only: starting values and weights
function part_null()
[I,E,b] = choices(); rng(16,'twister'); rows = E.NAlt*E.NCT; weights = exp(.7*randn(E.NP,1)); count = poissrnd(100,E.NP,1);
I.W = repelem(weights,rows,1); names = {'an OLS indicator with mean 100','counts around 100'};
for k = 1:2
    J = I; J.Xmea(:,1) = 100+I.Xmea(:,1); start = b; start(10) = 100+b(10);
    if k == 2, J.Xmea(:,1) = repelem(count,rows,1); E.MeaSpecMatrix = [3 2]; start = [b(1:9);log(100);.05;b(13:16)]; end
    [J,R,F,O] = prepare(J,E);
    r = estimate(start,J,R,F,O,2);
    w = J.W; m = J.Xmea(1:rows:end,:); average = sum(w.*m(:,1))/sum(w); share = accumarray(m(:,2),w)/sum(w);
    if k == 1, density = log(normpdf(m(:,1),average,sqrt(sum(w.*(m(:,1)-average).^2)/sum(w)))); else, density = m(:,1)*log(average)-average-gammaln(m(:,1)+1); end
    LL = sum(w.*density)+sum(w.*log(share(m(:,2))));
    assert(numel(w) == E.NP && std(w) > .1,'The example needs one weight per respondent.');
    assert(abs(r.MIMIC0.LL-LL) < 1e-5*abs(LL),'HLC, %s: LL of the indicators with constants only %.4f, closed form with weights %.4f.',names{k},r.MIMIC0.LL,LL);
end
fprintf('HLC_NULL_MEASUREMENT_PASS LL %.6f\n',r.MIMIC0.LL);
end

%% Results_old without MNL0
function part_nomnl0()
[I,E,b] = choices();
[I,R,E,O] = prepare(I,E);
with = estimate(b,I,R,E,O,3);
r = estimate(b,I,rmfield(R,'MNL0'),E,O,3);
assert(isequal(r.bhat,with.bhat) && isequaln(r.std,with.std),'HLC without Results_old.MNL0: estimates or standard errors differ.');
assert(all(isnan(r.stats(2:3))) && isequal(r.stats([1 4:9]),with.stats([1 4:9])),'HLC without Results_old.MNL0: LL at constants and McFadden''s pseudo-R2 should be NaN, the other statistics as with it.');
fprintf('HLC_NO_MNL0_PASS LL %.6f\n',r.LL);
end

%% One class
function part_oneclass()
[I,E,b] = choices(); E.NClass = 1; id = '';
[I,R,E,O] = prepare(I,E);
try
    estimate(b([1:3 9:end]),I,R,E,O,2);
catch problem
    id = problem.identifier;
end
assert(strcmp(id,'HLC:NClass'),'HLC with NClass = 1: expected the error HLC:NClass, got "%s".',id);
fprintf('HLC_ONE_CLASS_PASS\n');
end

%% Average class probabilities and their standard errors
function part_shares()
[I,E,b] = choices();
[I,R,E,O] = prepare(I,E);
r = estimate(b,I,R,E,O,2); % near the values the data were made with; HessEstFix = 1
F = dceSimulationDefaults(r.EstimOpt); rng(F.Seed1); z = -sqrt(2)*erfcinv(2*dceQuasiDraws(F,1))'; % the draws of the model, by respondent
x = I.Xstr(1:E.NAlt*E.NCT:end); x = (x-mean(x))/std(x);
at = 7:9; share = @(p) classShares(p,x,z,E.NRep); expected = share(r.bhat(at)); G = zeros(2,3);
for k = 1:3, e = zeros(3,1); e(k) = 1e-4; G(:,k) = (share(r.bhat(at)+e)-share(r.bhat(at)-e))'/2e-4; end
se = sqrt(diag(G*r.ihess(at,at)*G'))';
assert(max(abs(r.PClass([1 5])/100-expected)) < 1e-8,'HLC: class shares %s per cent, shares of the model %s.',mat2str(r.PClass([1 5]),6),mat2str(100*expected,6));
assert(max(abs(r.PClass([3 7])/100./se-1)) < 1e-4,'HLC: standard errors of the class shares %s per cent, delta method %s.',mat2str(r.PClass([3 7]),5),mat2str(100*se,5));
assert(max(abs(r.PClass([4 8])-2*normcdf(-expected./se))) < 1e-6 && isequal(size(r.PClass95ci),[2 2]) && all(r.PClass95ci(1,:) < expected & expected < r.PClass95ci(2,:)),'HLC: p-values or the 95%% interval of the class shares.');
fprintf('HLC_CLASS_SHARES_PASS shares %s per cent, standard errors %s\n',mat2str(r.PClass([1 5]),5),mat2str(r.PClass([3 7]),4));
end

function p = classShares(b,x,z,R)
% b: constant and coefficient of the latent variable in the membership of class 1, structural parameter.
LV = repelem(x'*b(3),1,R)+z; LV = (LV-mean(LV))/std(LV);
q = 1./(1+exp(-b(1)-b(2)*LV)); p = [mean(q),1-mean(q)];
end

%% Helpers
function [I,E,b] = choices()
% Two latent classes with three attributes; membership depends on a latent variable driven
% by x and measured by a continuous indicator (OLS) and one with four ordered levels.
% b: [attributes by class; class membership (constant, LV); structural; OLS (constant, LV,
% log sigma); ordered probit (LV, first threshold, log increments)], used as starting values.
rng(11,'twister'); N = 100; T = 5; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; x = randn(N,1); LV = .6*x+randn(N,1); LV = (LV-mean(LV))/std(LV); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-.3-LV(n))));
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c),A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
mea = [.5+.9*LV+.6*randn(N,1),1+sum(.7*LV+randn(N,1) > [-.8 .1 .9],2)];
I = struct('Y',Y(:),'Xa',reshape(X,[],K),'Xstr',repelem(x,A*T,1),'Xmea',repelem(mea,A*T,1));
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'NLatent',1,'WTP_space',0,'MeaSpecMatrix',[0 2],'MeaMatrix',[1 1],'NRep',30);
b = [B(:);.3;1;.6;.5;.9;log(.6);.7;-.8;log(.9);log(.8)];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_hlc_reporting'; E.GPU = 'cpu'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% HLC from the starting values b; maxIter = 0 evaluates at the starting values.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; R.HLC.b0 = b(:);
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('HLC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function test_lc_bhhh_scores(parts)
% LC, LCMXL, HLC: standard errors with HessEstFix = 2 ("high-precision" BHHH).
% The scores come from jacobianest (Tools/DERIVESTsuite), whose first steps are 100 times the
% value of a parameter. In a model with latent classes the likelihood of a respondent no
% longer depends on the coefficient of a class once that class is far from his or her
% choices: the differences at those steps are exactly zero, look perfectly converged and
% were returned as the score, so standard errors were off by up to a few per cent. The cause
% is corrected in jacobianest: this test needs Tools of 24 December 2026 or later. With
% HessEstFix = 2 the standard errors equal those of HessEstFix = 1 (BHHH from forward
% differences, or from the analytical scores in LCMXL) to the precision of the latter. Each
% model is run on complete data and with a missing choice task per respondent (where LC has no
% analytical gradient). 'lc', 'lcmxl', 'hlc': one model each (synthetic data, a few seconds).
if nargin < 1, parts = {'lc','lcmxl','hlc'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    [model,b,I,E] = feval(['setup_' p{1}]); gap = zeros(1,2);
    for missing = 0:1
        J = I; if missing, J.MissingInd = skipped(E); end
        [J,R,F,O] = prepare(model,J,E);
        F.HessEstFix = 1; one = estimate(model,b,J,R,F,O);
        F.HessEstFix = 2; two = estimate(model,b,J,R,F,O);
        assert(isequal(one.bhat,two.bhat) && all(isfinite(one.std)),'%s: HessEstFix must not change the estimates.',model);
        gap(missing+1) = max(abs(two.std./one.std-1));
        assert(gap(missing+1) < 1e-5,'%s (missing choice tasks: %d): standard errors with HessEstFix = 2 differ from those with HessEstFix = 1 by %.2g.',model,missing,gap(missing+1));
    end
    fprintf('%s_BHHH_SCORES_PASS SE difference between HessEstFix 2 and 1: %.1e, with missing choice tasks %.1e\n',model,gap);
end
end

function [model,b,I,E] = setup_lc()
model = 'LC'; [I,E,B] = choices(0); b = [B(:);.3];
end

function [model,b,I,E] = setup_lcmxl()
model = 'LCMXL'; [I,E,B] = choices(.4); E.FullCov = 0; E.Dist = [0 0 0]; E.NRep = 20;
b = [B(:);.4*ones(6,1);.3];
end

function [model,b,I,E] = setup_hlc()
model = 'HLC'; [I,E,B,x,LV] = choices(0);
I.Xstr = repelem(x,E.NAlt*E.NCT,1); I.Xmea = repelem(.5+.9*LV+.6*randn(E.NP,1),E.NAlt*E.NCT,1);
E.NLatent = 1; E.MeaSpecMatrix = 0; E.MeaMatrix = 1; E.NRep = 30;
b = [B(:);.3;1;.6;.5;.9;log(.6)];
end

function [I,E,B,x,LV] = choices(sd)
% Two classes with clearly different coefficients of three attributes; membership depends
% on a latent variable driven by x. sd: st. deviation of the coefficients within a class.
rng(8,'twister'); N = 120; T = 6; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.6 -1.2;1.1 -.4;.5 1.8]; x = randn(N,1); LV = .6*x+randn(N,1); LV = (LV-mean(LV))/std(LV); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-.3-LV(n)))); a = B(:,c)+sd*randn(K,1);
    u = reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K));
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'WTP_space',0);
end

function M = skipped(E)
% Every respondent skips one of the choice tasks (never the first one).
M = zeros(E.NAlt,E.NCT,E.NP); t = 2+mod(1:E.NP,E.NCT-1);
for n = 1:E.NP, M(:,t(n),n) = 1; end
M = M(:);
end

function [I,R,E,O] = prepare(model,I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = ['bhhh_scores_' model]; E.GPU = 'cpu'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.RobustStd = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function r = estimate(model,b,I,R,E,O) %#ok<INUSL>
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; name = model; if strcmp(model,'LCMXL'), name = 'LCMXL_d'; end
R.(name).b0 = b(:); O.MaxIter = 15; %#ok<NASGU>
[~,r] = evalc('feval(model,I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

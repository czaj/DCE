function test_mnl_weights(outDir)
% MNL keeps respondent weights as given with EstimOpt.NoScalingW = 1 and
% rescales them to mean 1 over choice tasks otherwise. In both cases the
% estimates are the same and the reported LL is the weighted LL on the
% scale of the weights used, checked against an independent computation, which
% has its maximum at the estimates. Some choice tasks are missing: the mean is
% over the completed ones. Covariates of the means (Xm) in preference space
% give the results of interactions put into Xa by hand.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
rng(20261221,'twister');
NP = 60; NCT = 4; NAlt = 3; NVarA = 2;
N = NP*NCT*NAlt;
X = randn(N,NVarA);
b = [0.8;-0.5];
V = reshape(X*b,NAlt,[]);
P = exp(V)./sum(exp(V),1);
U = rand(1,NP*NCT);
choice = 1 + (U > P(1,:)) + (U > sum(P(1:2,:),1));
Y = zeros(NAlt,NP*NCT);
Y(sub2ind(size(Y),choice,1:NP*NCT)) = 1;
w = 0.5 + 2*rand(NP,1);                 % mean about 1.5, not 1
done = true(NCT,NP); done(1,1:3:end) = false; done(2:end,2) = false; done = done(:); % respondents complete different numbers of tasks
Y(:,~done) = NaN;
I = struct('Y',Y(:),'Xa',X,'W',repelem(w,NCT*NAlt));
tasks = repelem(w,NCT); meanW = mean(tasks(done));
global B_backup %#ok<GVMIS>

base = struct('NAlt',NAlt,'NCT',NCT,'NP',NP,'Display',0,'SaveTxtOutput',0, ...
    'RobustStd',0,'HessEstFix',4,'OutputDir',outDir);
LLind = @(bb,wt) sum(repelem(wt,NCT).*log(sum(Y.*exp(reshape(X*bb,NAlt,[])),1)'./ ...
    sum(exp(reshape(X*bb,NAlt,[])),1)'),'omitnan');

out = struct();
for keep = [0 1]
    e = base;
    e.ProjectName = sprintf('mnl_weights_noscaling%d',keep);
    if keep, e.NoScalingW = 1; end
    [input,old,e,oo] = DataCleanDCE(I,e);
    oo.Display = 'off';
    B_backup = []; r = MNL(input,old,e,oo);
    if keep
        wt = w;                                       % as given
    else
        wt = w/meanW;                                 % mean 1 over completed tasks
    end
    ref = LLind(r.bhat(:),wt);
    assert(abs(r.LL - ref) < 1e-8*max(1,abs(ref)), ...
        'NoScalingW=%d: LL %.10f, independent %.10f',keep,r.LL,ref);
    h = 1e-5; g = [LLind(r.bhat(:)+[h;0],wt)-LLind(r.bhat(:)-[h;0],wt),LLind(r.bhat(:)+[0;h],wt)-LLind(r.bhat(:)-[0;h],wt)]/(2*h);
    assert(max(abs(g),[],'includenan') < 1e-2,'NoScalingW=%d: the estimates do not maximise the weighted LL, its gradient there is %s.',keep,mat2str(g,3));
    out.(sprintf('k%d',keep)) = r;
    fprintf('MNL_WEIGHTS_LL_PASS NoScalingW=%d LL=%.6f\n',keep,r.LL);
end
assert(max(abs(out.k0.bhat(:) - out.k1.bhat(:))) < 1e-5, ...
    'Weight scaling must not change the estimates.');
ratio = out.k1.LL/out.k0.LL;
assert(abs(ratio - meanW) < 1e-6,'LL ratio %.8f, mean weight %.8f',ratio,meanW);
fprintf('MNL_WEIGHTS_SCALE_PASS LL ratio = mean weight = %.6f\n',ratio);

xm = repelem(randn(NP,1),NCT*NAlt); r = cell(1,2);
for hand = 0:1
    J = I; if hand, J.Xa = [X,X.*xm]; else, J.Xm = xm; end
    e = base; e.ProjectName = sprintf('mnl_xm_%d',hand);
    [input,old,e,oo] = DataCleanDCE(J,e);
    oo.Display = 'off'; oo.OptimalityTolerance = 1e-9;
    B_backup = []; r{hand+1} = MNL(input,old,e,oo);
end
assert(numel(r{1}.bhat) == 4 && abs(r{1}.LL-r{2}.LL) < 1e-7 && max(abs(r{1}.bhat(:)-r{2}.bhat(:))) < 1e-5 && max(abs(r{1}.std(:)-r{2}.std(:))) < 1e-5, ...
    'MNL with Xm: LL %.8f, estimates %s; interactions by hand: LL %.8f, estimates %s.',r{1}.LL,mat2str(r{1}.bhat(:)',6),r{2}.LL,mat2str(r{2}.bhat(:)',6));
fprintf('MNL_XM_PASS LL %.6f\n',r{1}.LL);
end

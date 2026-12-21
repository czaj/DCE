function test_mnl_weights(outDir)
% MNL keeps respondent weights as given with EstimOpt.NoScalingW = 1 and
% rescales them to mean 1 over choice tasks otherwise. In both cases the
% estimates are the same and the reported LL is the weighted LL on the
% scale of the weights used, checked against an independent computation.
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
I = struct('Y',Y(:),'Xa',X,'W',repelem(w,NCT*NAlt));

base = struct('NAlt',NAlt,'NCT',NCT,'NP',NP,'Display',0,'SaveTxtOutput',0, ...
    'RobustStd',0,'HessEstFix',4,'OutputDir',outDir);
LLind = @(bb,wt) sum(repelem(wt,NCT).*log(sum(Y.*exp(reshape(X*bb,NAlt,[])),1)'./ ...
    sum(exp(reshape(X*bb,NAlt,[])),1)'));

out = struct();
for keep = [0 1]
    e = base;
    e.ProjectName = sprintf('mnl_weights_noscaling%d',keep);
    if keep, e.NoScalingW = 1; end
    [input,old,e,oo] = DataCleanDCE(I,e);
    oo.Display = 'off';
    r = MNL(input,old,e,oo);
    if keep
        wt = w;                                       % as given
    else
        wt = w*(NP*NCT)/sum(repelem(w,NCT));          % mean 1 over tasks
    end
    ref = LLind(r.bhat(:),wt);
    assert(abs(r.LL - ref) < 1e-8*max(1,abs(ref)), ...
        'NoScalingW=%d: LL %.10f, independent %.10f',keep,r.LL,ref);
    out.(sprintf('k%d',keep)) = r;
    fprintf('MNL_WEIGHTS_LL_PASS NoScalingW=%d LL=%.6f\n',keep,r.LL);
end
assert(max(abs(out.k0.bhat(:) - out.k1.bhat(:))) < 1e-5, ...
    'Weight scaling must not change the estimates.');
ratio = out.k1.LL/out.k0.LL;
assert(abs(ratio - mean(w)) < 1e-6,'LL ratio %.8f, mean weight %.8f',ratio,mean(w));
fprintf('MNL_WEIGHTS_SCALE_PASS LL ratio = mean weight = %.6f\n',ratio);
end

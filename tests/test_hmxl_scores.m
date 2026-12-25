function test_hmxl_scores
% Results.Scores of HMXL (EstimOpt.Scores = 1) against plain loops, and the cases in
% which they cannot be computed (data of hybrid_public_fixture, FullCov = 0, one
% iteration from the data-generating values).
%
% The scores are posterior means given the respondent's choices: of the ratios of
% the coefficients to the last one (the monetary one) and of that coefficient.
% 1. Complete data and missing choice tasks: equal to the loops.
% 2. Tasks with different numbers of available alternatives: equal to the loops.
%    Before the fix BayesScoresHMXL stopped after the estimation ("Size arguments
%    must be real integers"), because it reshaped the utilities with the mean
%    number of alternatives. With a whole mean (tasks with two and with four
%    alternatives) it did not stop: the scores of these respondents were wrong.
% 3. INPUT.Xm that vary between choice tasks: the error HMXL:ScoresXm before the
%    estimation starts. Before the fix the function stopped after the estimation.
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
cases = {{'complete data'},{'missing first task','missFirst',12},{'uneven alternatives','missAlt',15},{'two and four alternatives','NAlt',4,'NCT',2}};
for k = 1:numel(cases)
    F = hybrid_public_fixture('HMXL',cases{k}{2:end});
    if k == 4 % two alternatives that were not chosen are missing in the first task of 20 respondents
        for n = 1:20, out = find(F.raw.Y(1:4,n) == 0); F.raw.Y(out(1:2),n) = NaN; end
        F.INPUT.Y = F.raw.Y(:); F.INPUT.MissingInd = double(isnan(F.INPUT.Y));
    end
    r = run(F,1);
    assert(isfield(r,'Scores') && isequal(size(r.Scores),[F.EstimOpt.NP,3]) && all(isfinite(r.Scores),'all'),'%s: no finite scores.',cases{k}{1});
    difference = max(abs(r.Scores-loopScores(F,r)),[],'all');
    assert(difference < 1e-8,'%s: scores differ from the loops by %.3g.',cases{k}{1},difference);
    fprintf('HMXL_SCORES_PASS %s (max difference %.1e)\n',cases{k}{1},difference);
end
F = hybrid_public_fixture('HMXL','M',1,'mCT',1);
id = '';
try
    run(F,1);
catch ex
    id = ex.identifier;
end
assert(strcmp(id,'HMXL:ScoresXm'),'Scores with Xm between tasks: expected the error HMXL:ScoresXm, got "%s".',id);
fprintf('HMXL_SCORES_XM_ERROR_PASS\n');
end

function expected = loopScores(F,r)
% Posterior means given the choices, for FullCov = 0 without Xm and Xs.
K = 3; N = F.EstimOpt.NP; R = r.EstimOpt.NRep; A = F.EstimOpt.NAlt; T = F.EstimOpt.NCT;
b = r.bhat; ba = b(1:K); sd = b(K+(1:K)); bl = b(2*K+(1:K)); bstr = b(F.index.bstr);
x = F.raw.Xstr; x = (x-mean(x,1))./std(x,0,1);
e = reshape(r.err,K+1,R,N);
LV = reshape(x*bstr,1,1,N)+e(K+1,:,:); LV = (LV-mean(LV(:)))/std(LV(:));
expected = zeros(N,K);
for n = 1:N
    beta = ba+bl.*LV(1,:,n)+sd.*e(1:K,:,n);
    p = ones(1,R);
    for t = 1:T
        rows = (t-1)*A+(1:A); rows = rows(~isnan(F.raw.Y(rows,n)));
        if isempty(rows), continue, end
        v = F.raw.X(rows,:,n)*beta;
        p = p.*sum(exp(v).*(F.raw.Y(rows,n) == 1),1)./sum(exp(v),1);
    end
    expected(n,:) = [mean(p.*beta(1:K-1,:)./beta(K,:),2)',mean(p.*beta(K,:),2)]/mean(p);
end
end

function r = run(F,iterations)
% DataCleanDCE and HMXL from the data-generating values, quietly, with scores.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; E.Scores = 1; E.Drawskeep = 1;
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
R.(F.field).b0 = F.b0;
B_backup = [];
[~,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

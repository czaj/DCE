function test_mxl_correlation_check(outDir)
% Which correlations of the random coefficients the data can determine (mxl_correlation_check.m, mxl_fast_estimate.m, mxl_correlated.m), before MXL and HMXL with FullCov = 1 are estimated.
%
% 1. A survey that is planned (attributes and assumed means and standard deviations, no choices): a few choices for each of many coefficients are not enough for all correlations, more choices of more
%    respondents are. The result depends neither on the units of the attributes nor on the random stream of the caller, and does not change that stream. The coefficients that hardly vary are left out.
%    Covariates of the means and of the scale.
% 2. With choices: the rough estimate of the standard deviations and correlations is close to the true ones, also where the model without correlations gave a standard deviation near zero.
% 3. MXL gives the warning before the estimation and keeps the specification, and the results file has the check; EstimOpt.CorrelationCheck = 0 is silent and 2 leaves out the other correlations.
% 4. EstimOpt.Correlated: the covariance matrix has zeros for the other pairs, the number of parameters is right, and the estimates are those of the same constraints given by BActive.
% 5. Importance sampling with such a matrix: EM steps and the Hessian from the posterior distributions; the estimates agree with those of many ordinary draws.
% 6. The same options in HMXL, and errors for impossible choices.
if nargin < 1 || isempty(outDir), outDir = tempname; end, if ~isfolder(outDir), mkdir(outDir); end
state = rng; restore = onCleanup(@() rng(state)); warnings = warning; back = onCleanup(@() warning(warnings)); warning('off','all'); %#ok<NASGU>

[I,E,b] = data(6,60,3); few = mxl_correlation_check(struct('Xa',I.Xa),E,b); [I,E,b] = data(4,400,12); plan = struct('Xa',I.Xa); rng(5); before = rng; many = mxl_correlation_check(plan,E,b); assert(isequal(before,rng),'The check uses the random stream of the caller.');
b3 = b; b3(6) = .03; small = mxl_correlation_check(plan,E,b3); fprintf('planned: 6 coefficients, 60 respondents with 3 choice tasks leave %g (%d to %d) of %d directions undetermined; 4 coefficients, 400 respondents with 12 leave %g (%d to %d), and %g (%d to %d) when a coefficient hardly varies\n',few.Undetermined,few.Range,few.Elements,many.Undetermined,many.Range,small.Undetermined,small.Range);
assert(~few.Supported && isempty(few.Correlated) && many.Supported && isequal(many.Correlated,1:4) && max(few.SE(:)) > 3*max(many.SE(:)) && small.Undetermined > many.Undetermined,'The check does not tell few data from many.');
unit = [10 .1 1 1]; b2 = b; b2(1:4) = b(1:4)./unit'; b2(5:8) = b(5:8)./unit'; same = mxl_correlation_check(struct('Xa',I.Xa.*unit),E,b2); assert(max(abs(same.SE(:)-many.SE(:))) < 1e-9 && same.Undetermined == many.Undetermined,'The check depends on units.');
z = randn(RandStream('mt19937ar','Seed',4),400,1); plan.Xm = repelem(z,36,1); moved = mxl_correlation_check(plan,E,[b;1;0;0;.5]); kept = struct('XXa',permute(reshape(I.Xa,36,400,4),[1 3 2]),'XXm',z'); same = mxl_correlation_check(kept,E,[b;1;0;0;.5]); % as MXL keeps the data
assert(max(abs(moved.SE(:)-same.SE(:))) < 1e-9 && max(abs(moved.SE(:)-many.SE(:))) > 1e-3,'Covariates of the means.');
plan = struct('Xa',I.Xa,'Xs',ones(14400,1)); twice = mxl_correlation_check(plan,E,[b;log(2)]); b4 = [2*b(1:3);b(4)+log(2);2*b(5:7);b(8)]; same = mxl_correlation_check(rmfield(plan,'Xs'),E,b4); assert(max(abs(twice.SE(:)-same.SE(:))) < 1e-9 && all(twice.SE(~eye(4)) < many.SE(~eye(4))),'Covariates of the scale.');

low = tril(true(4),-1); rng(5); before = rng;
for space = 0:1
    [I,E,b] = data(4,600,12,space); E.WTP_space = space; b3 = b; b3(6) = .01; hidden = mxl_correlation_check(I,E,b3); far = [max(abs(hidden.SD(:)./b(5:8)-1)),max(abs(hidden.Correlations(low)-.4))];
    fprintf('with choices, WTP_space %d: standard deviations differ from the true ones by up to %.0f%%, correlations by up to %.2f; %g of %d directions undetermined\n',space,100*far(1),far(2),hidden.Undetermined,hidden.Elements);
    assert(far(1) < .35 && far(2) < .35 && hidden.Supported && isempty(hidden.Range),'The rough estimate of the covariance matrix.');
end
assert(isequal(before,rng),'The check uses the random stream of the caller.');

[J,E] = data(4,40,2,1); E.OutputDir = outDir; [~,J,R,E,O] = evalc('DataCleanDCE(J,E)'); E.Dist = [0 0 0 1]; E.WTP_space = 1; E.NRep = 128; O.Display = 'off'; [~,R.MXL_d] = evalc('MXL(J,R,E,O)'); E.FullCov = 1; O.MaxIter = 3; O.MaxIterations = 3;
warning('on','MXL:Correlations'); [text,r] = evalc('MXL(J,R,E,O)'); text = regexprep(text,'\s+',' '); c = r.CorrelationCheck; fprintf('40 respondents with 2 choice tasks: %s\n',c.Summary);
assert(contains(text,'Warning: MXL: correlations of the coefficients') && all(r.EstimOpt.BActive == 1) && ~c.Supported && (numel(c.Correlated) < 2 || contains(text,sprintf('EstimOpt.Correlated = %s',mat2str(c.Correlated)))),'No warning before the estimation: %s.',text);
F = E; F.Display = 1; F.Correlated = [1 4]; [~,r] = evalc('MXL(J,R,F,O)'); file = readcell(r.OutputFile); text = file(cellfun(@ischar,file)); assert(all(ismember({'Correlated','Correlation check','MXL (with correlations of 2 of 4 coefficients)'},text)),'The choice of the correlations or the check is not in the results file.');
E.CorrelationCheck = 0; [text,r] = evalc('MXL(J,R,E,O)'); assert(~contains(regexprep(text,'\s+',' '),'correlations of the coefficients') && isempty(r.CorrelationCheck),'CorrelationCheck = 0 is not silent.');
E.CorrelationCheck = 2; [~,r] = evalc('MXL(J,R,E,O)'); assert(pattern(r,c.Correlated),'CorrelationCheck = 2 does not leave out the other correlations.');

warning('off','MXL:Correlations'); [J,E] = data(4,120,6); E.OutputDir = outDir; [~,J,R,E,O] = evalc('DataCleanDCE(J,E)'); E.Dist = [0 0 0 1]; E.NRep = 256; O.Display = 'off'; [~,R.MXL_d] = evalc('MXL(J,R,E,O)'); E.FullCov = 1;
E.Correlated = [3 1]; [~,c] = evalc('MXL(J,R,E,O)'); F = rmfield(E,'Correlated'); F.CorrelationCheck = 0; [row,column] = find(tril(true(4))); keep = row == column | (row == 3 & column == 1); F.BActive = [ones(1,4),double(keep')]; Q = R; Q.MXL.b0 = [R.MXL_d.bhat(1:4);zeros(10,1)]; Q.MXL.b0(4+find(row == column)) = abs(R.MXL_d.bhat(5:8)); [~,h] = evalc('MXL(J,Q,F,O)');
fprintf('correlation of two coefficients only: LL %.4f, by BActive %.4f, without correlations %.4f; %d parameters\n',c.LL,h.LL,R.MXL_d.LL,c.stats(end));
assert(pattern(c,[1 3]) && abs(c.LL-h.LL) < 1e-4 && max(abs(c.bhat-h.bhat)./max(h.std,1e-3),[],'omitnan') < .02 && c.LL >= R.MXL_d.LL-1e-4 && c.stats(end) == 9 && nnz(isfinite(c.LatentCorrelations(:,4))) == 1,'EstimOpt.Correlated does not estimate this model.');

E.ImportanceSampling = 1; E.ISNRep = 512; E.Correlated = [1 3 4]; [~,r] = evalc('MXL(J,R,E,O)'); s = r.IS; assert(s.success && s.Settled && contains(s.HessianMethod,'Louis'),'Importance sampling with some of the correlations: %s.',s.HessianMethod); E.ImportanceSampling = 0; E.NRep = 8192; A = R; A.MXL.b0 = s.bhat; [~,a] = evalc('MXL(J,A,E,O)');
moved = abs(s.bhat(1:4)-a.bhat(1:4))./a.std(1:4); ratio = s.std(1:4)./a.std(1:4); V = [s.DetailsV(:,1),a.DetailsV(:,1)]; fprintf('importance sampling with the correlations of three: LL %.3f, 8192 ordinary draws %.3f; means moved by up to %.2f SE, SE ratio %.2f to %.2f, standard deviations by up to %.1f%%\n',s.LL,a.LL,max(moved),min(ratio),max(ratio),100*max(abs(V(:,1)./V(:,2)-1)));
assert(all(s.bhat(s.EstimOpt.BActive(:) ~= 1) == 0) && abs(s.LL-a.LL) < 1 && max(moved) < .25 && all(abs(ratio-1) < .25) && max(abs(V(:,1)./V(:,2)-1)) < .15,'Importance sampling with some of the correlations does not agree with many ordinary draws.');
for wrong = {[1 9],2,[1 2.5]}, F = E; F.Correlated = wrong{1}; id = 'none'; try, evalc('MXL(J,R,F,O)'); catch x, id = x.identifier; end, assert(strcmp(id,'MXL:Correlated'),'EstimOpt.Correlated = %s: the error is %s.',mat2str(wrong{1}),id); end

[J,E] = data(4,40,2,1); z = randn(RandStream('mt19937ar','Seed',3),40,3)*[.5 0 0;1 1 0;1 0 1]; J.Xstr = repelem(z(:,3),6,1); J.Xmea = repelem(1+(z(:,1) > -.8)+(z(:,1) > 0)+(z(:,1) > .8),6,1); J.Xm = repelem(z(:,3),6,1); % HMXL: one latent variable with one ordered indicator, a covariate of the means
E.NLatent = 1; E.MeaMatrix = true; E.MeaSpecMatrix = 2; E.NRep = 64; E.FullCov = 1; E.OutputDir = outDir; [~,J,H,E,O] = evalc('DataCleanDCE(J,E)'); E.Dist = [0 0 0 1]; E.WTP_space = 1; O.Display = 'off'; O.MaxIterations = 2; L = diag([1 1 1 .6]); H.HMXL.b0 = [.8;-.8;.8;0;L(tril(true(4)));.1;0;0;0;.2;0;0;0;.3;1;-.8;log(.8);log(.8)];
warning('on','HMXL:Correlations'); [text,h] = evalc('HMXL(J,H,E,O)'); text = regexprep(text,'\s+',' '); c = h.CorrelationCheck; assert(contains(text,'Warning: HMXL: correlations of the coefficients') && ~c.Supported && all(h.EstimOpt.BActive == 1),'No warning in HMXL: %s.',text);
E.CorrelationCheck = 2; warning('off','HMXL:Correlations'); [~,h] = evalc('HMXL(J,H,E,O)'); assert(pattern(h,c.Correlated),'CorrelationCheck = 2 in HMXL.'); E.CorrelationCheck = 0; E.Correlated = [1 3 4]; [~,h] = evalc('HMXL(J,H,E,O)'); assert(pattern(h,[1 3 4]),'EstimOpt.Correlated in HMXL.');
fprintf('test_mxl_correlation_check passed\n');
end

function yes = pattern(r,correlated)
% the covariance matrix of the results has correlations of these coefficients only, and the same is in EstimOpt
G = zeros(4); G(tril(true(4))) = r.bhat(5:14); S = G*G'; in = false(4); in(correlated,correlated) = true; in = in | logical(eye(4)); if numel(correlated) < 2, correlated = 0; end
yes = all(S(~in) == 0) && all(S(in) ~= 0) && isequal(r.EstimOpt.Correlated,correlated);
end

function [I,E,b] = data(K,N,T,space)
% K-1 attributes with normal coefficients and a cost with a lognormal one, all correlated by 0.4, 3 alternatives, the third without attributes
if nargin < 4, space = 0; end, rs = RandStream('mt19937ar','Seed',100*K+N); A = 3; mu = [.8*(-1).^(1:K-1)';0]; sd = [ones(K-1,1);.6]; C = .4*ones(K)+.6*eye(K); G = sd.*chol(C,'lower'); X = zeros(A*T,K,N); Y = zeros(A*T,N); cost = [.25 .5 1 1.5 2];
for n = 1:N
    b = mu+G*randn(rs,K,1); b(K) = exp(b(K)); if space, b(1:K-1) = b(1:K-1)*b(K); end
    for t = 1:T, r = (t-1)*A+(1:A); x = zeros(A,K); x(1:2,1:K-1) = randi(rs,[0 2],2,K-1); x(1:2,K) = -cost(randi(rs,5,2,1)); [~,j] = max(x*b-log(-log(rand(rs,A,1)))); Y(r(j),n) = 1; X(r,:,n) = x; end
end
b = [mu;sd]; I = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','corr_check','Dist',[zeros(1,K-1) 1]);
end

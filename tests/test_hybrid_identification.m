function test_hybrid_identification(outDir)
% Latent variables with one indicator: what data can determine in a hybrid model (Hybrid/hybrid_identification.m) and what the models hold (Hybrid/hybrid_loadings.m).
%
% 1. The number of directions that no data can determine, for 23 specifications of MIMIC, HMNL, HMXL and HLC in which it is known.
% 2. The reason: with another loading and the interactions, thresholds and covariance factor that belong to it the likelihood of HMXL is the same.
% 3. The effects of one standard deviation of the answer (Hybrid/hybrid_answer_effects.m) against their definition, and their standard errors against the delta method with numerical derivatives.
% 4. HMXL: the loading is held at the value of EstimOpt.IndicatorReliability, with a warning and a row in the results file; the interactions are proportional to
%    1/sqrt(reliability), and the log-likelihood and the table of the effects of one standard deviation of the answer stay the same. 0 leaves the loading free, with another warning.
% 5. MIMIC, HMNL and HLC: the same check; HMNL determines the loading by assumption and says so, unless the reliability is given.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
warnings = warning; restoreWarnings = onCleanup(@() warning(warnings)); %#ok<NASGU>
counts(); sameLikelihood(); effects(); warning('off','all'); models(outDir);
fprintf('HYBRID_IDENTIFICATION_PASS\n');
end

function counts
% name, model, indicators of every latent variable, type, Dist, FullCov, interactions, covariates [Xm Xstr, the same variables], expected: missing, latent variables to hold, left
one = [1;0;0]; all_ = [1;1;1]; c = {
    'one ordered indicator, one interaction','HMXL',1,2,[0 0 1],0,one,[0 0 0],1,1,0
    'one ordered indicator, three interactions, independent coefficients','HMXL',1,2,[0 0 1],0,all_,[0 0 0],0,[],0
    'one ordered indicator, correlated coefficients','HMXL',1,2,[0 0 1],1,all_,[0 0 0],1,1,0
    'one OLS indicator, correlated coefficients','HMXL',1,0,[0 0 1],1,all_,[0 0 0],1,1,0
    'one indicator with two categories','HMXL',1,1,[0 0 1],1,all_,[0 0 0],1,1,0
    'one Poisson indicator: its variance tells the loading','HMXL',1,3,[0 0 1],1,all_,[0 0 0],0,[],0
    'two indicators','HMXL',2,2,[0 0 1],1,all_,[0 0 0],0,[],0
    'two latent variables, 1 and 3 indicators','HMXL',[1 3],2,[0 0 1],1,[all_,all_],[0 0 0],1,1,0
    'three latent variables with one indicator each, one interaction each','HMXL',[1 1 1],2,[0 0 1],0,eye(3),[0 0 0],3,1:3,0
    'covariates of the latent variable','HMXL',1,2,[0 0 1],1,all_,[0 2 0],0,[],0
    'the same covariates change the means directly','HMXL',1,2,[0 0 1],1,all_,[2 2 1],1,1,0
    'other covariates of the means','HMXL',1,2,[0 0 1],1,all_,[2 2 0],0,[],0
    'interaction with a constant coefficient','HMXL',1,2,[-1 0 1],0,one,[0 0 0],0,[],0
    'coefficients and latent variable correlated, no covariates','HMXL',3,2,[0 0 1],2,all_,[0 0 0],3,[],3
    'HMNL: all coefficients vary with the latent variable only','HMNL',1,2,[0 0 0],0,all_,[0 0 0],0,[],0
    'HMNL: two latent variables and one coefficient','HMNL',[1 1],2,[0 0 0],0,[one,one],[0 0 0],1,1,0
    'MIMIC: one indicator and covariates','MIMIC',1,2,0,0,zeros(0,1),[0 2 0],1,1,0
    'MIMIC: two indicators','MIMIC',2,2,0,0,zeros(0,1),[0 0 0],1,[],1
    'MIMIC: three indicators','MIMIC',3,2,0,0,zeros(0,1),[0 0 0],0,[],0
    'HLC: one indicator','HLC',1,2,0,0,1,[0 0 0],1,1,0
    'HLC: two indicators','HLC',2,2,0,0,1,[0 0 0],0,[],0};
for i = 1:size(c,1)
    [E,Xm,Xstr,Xmea] = specification(c{i,2:8}); r = hybrid_identification(c{i,2},E,[],Xm,Xstr,zeros(size(Xmea,1),0),Xmea);
    assert(r.Missing == c{i,9} && isequal(r.Single(r.Hold,2)',reshape(c{i,10},1,[])) && r.Left == c{i,11},'%s: %d directions, loadings of latent variables %s, %d left; %d, %s and %d expected.', ...
        c{i,1},r.Missing,mat2str(r.Single(r.Hold,2)'),r.Left,c{i,9},mat2str(c{i,10}),c{i,11});
end
[E,Xm,Xstr,Xmea] = specification(c{1,2:8}); E.BActive(10) = 0; b = zeros(numel(E.BActive),1); b(10) = 1; r = hybrid_identification('HMXL',E,b,Xm,Xstr,zeros(size(Xmea,1),0),Xmea); assert(r.Missing == 0 && isempty(r.Single),'The loading is held by BActive.');
[E,Xm,Xstr,Xmea] = specification('HMXL',3,2,[0 0 1],0,ones(3,1),[0 0 0]); E.WTP_space = 1; E.ScaleLV = 1; E.NVarS = 1; E.BActive = []; r = hybrid_identification('HMXL',E,[],Xm,Xstr,zeros(size(Xmea,1),0),Xmea);
assert(r.Missing == 1 && r.Left == 1 && isequal(r.LeftLatent,1),'In WTP space the interaction with the lognormal cost is the effect on scale: %d directions.',r.Missing);
[E,Xm,Xstr,Xmea] = specification(c{3,2:8}); E.NCT = 1; r = hybrid_identification('HMXL',E,[],Xm,Xstr,zeros(size(Xmea,1),0),Xmea); assert(r.Missing == 1 && r.Left == 0,'One choice of every respondent also tells how the coefficients vary together: %d directions.',r.Missing);
fprintf('HYBRID_IDENTIFICATION_COUNTS_PASS %d\n',size(c,1)+3);
end

function [E,Xm,Xstr,Xmea] = specification(model,indicators,type,Dist,FullCov,links,covariates)
rs = RandStream('mt19937ar','Seed',7); N = 60; L = numel(indicators); J = sum(indicators); K = 3; Xstr = randn(rs,N,covariates(2)); Xm = randn(rs,N,covariates(1)); if covariates(3), Xm = Xstr; end
Xmea = repmat((1:N)',1,J); if type == 1, Xmea = 1+(Xmea > N/2); elseif type > 1, Xmea = 1+mod(Xmea,4); end
E = struct('NP',N,'NCT',8,'NVarA',K,'NVarM',size(Xm,2),'NVarS',0,'NVarMeaExp',0,'NLatent',L,'MeaMatrix',repelem(eye(L),1,indicators),'MeaSpecMatrix',type*ones(1,J),'MeaExpMatrix',zeros(1,J),'Dist',Dist,'FullCov',FullCov,'WTP_space',0,'ScaleLV',0,'NClass',2,'NVarC',1,'BActive',[]);
if strcmp(model,'HLC'), Xm = ones(N,1); elseif ~strcmp(model,'MIMIC') % what the interactions leave out is held at zero
    E.FullCov = FullCov; n = K+(strcmp(model,'HMXL'))*(K*(FullCov == 0)+K*(K+1)/2*(FullCov == 1)+((K+L)*(K+L+1)/2-L)*(FullCov == 2))+K*size(Xm,2); each = [3 2 4 2]; E.BActive = ones(1,n+K*L+L*size(Xstr,2)+each(type+1)*J); E.BActive(n+find(links == 0)) = 0;
end
end

function sameLikelihood
% four respondents and 65536 draws: the likelihood at two sets of parameters that differ in the loading, sigma, the interactions and the covariance factor
state = rng; restore = onCleanup(@() rng(state)); rng(1); R = 65536; C = hybrid_fixture('HMXL',0,1,0,0,0,0,[1 2 4 R 0]); A = C.Args; b = A{end}; K = 3; %#ok<NASGU>
A{8} = -sqrt(2)*erfcinv(2*net(scramble(sobolset(4),'MatousekAffineOwen'),4*R)'); V = K+(1:6); g = K+6+(1:K); loading = K+6+K+2; low = tril(true(K)); assert(numel(b) == loading+1);
b(g) = [.15;-.12;.1]; b(loading) = .6; b(loading+1) = log(.8); G = zeros(K); G(low) = b(V); other = b; other(loading) = .8; other(loading+1) = log(.6); other(g) = b(g)*.6/.8;
W = chol(G*G'+b(g)*b(g)'-other(g)*other(g)','lower'); other(V) = W(low); wrong = other; wrong(g) = b(g); f = [LL_hmxl(A{1:end-1},b),LL_hmxl(A{1:end-1},other),LL_hmxl(A{1:end-1},wrong)];
same = max(abs(f(:,1)-f(:,2))); changed = max(abs(f(:,1)-f(:,3))); assert(same < 1e-3 && changed > 10*same,'The likelihood of a respondent changes by %.2g with another loading, and by %.2g when the interactions stay as they are.',same,changed);
fprintf('HYBRID_IDENTIFICATION_LIKELIHOOD_PASS %.1g %.1g\n',same,changed);
end

function effects
% artificial respondents whose random terms have exactly the means, variances and covariances of the model: the covariance of the coefficients with the answer among respondents with the same covariates, divided by the standard deviation of the answer among them
c = {'HMXL',1,2,0,0,0;'HMXL',1,0,1,2,0;'HMXL',1,1,1,0,1;'HMXL',[1 3],2,2,2,0;'HMXL',[1 1],0,2,1,1;'HMNL',[3 1],2,0,2,1}; worst = [0 0]; % indicators, their type, FullCov, covariates of the latent variables, ScaleLV
for i = 1:size(c,1)
    [model,indicators,type,FullCov,D,ScaleLV] = c{i,:}; K = 3; L = numel(indicators); J = sum(indicators); [E,~,Xstr,Xmea] = specification(model,indicators,type,[0 0 1],FullCov,ones(K,L),[0 D 0]); N = size(Xmea,1);
    E.NVarStr = D; E.ScaleLV = ScaleLV; E.NVarS = ScaleLV*L; E.NamesA = {'a';'b';'c'}; E.BActive = []; at = hybrid_places(model,E,0,D,0,Xmea); rs = RandStream('mt19937ar','Seed',i); x = (.3+rand(rs,at.P,1)).*sign(rand(rs,at.P,1)-.4);
    C = randn(rs,at.P); C = C*C'/at.P/100; [q,~] = qr([ones(N,1),Xstr,randn(rs,N,K+L+J)],'econ'); e = q(:,D+2:end)*sqrt(N); R = struct('bhat',x,'ihess',C,'Identification',struct('Held',zeros(0,5),'Assumed',zeros(0,1),'Why','','Open',0,'LeftLatent',zeros(0,1)));
    r = hybrid_answer_effects(model,R,E,struct('Xstr',Xstr,'Xmea',Xmea)); right = artificial(x,at,E,Xstr,e); slopes = zeros(numel(right),at.P); for p = 1:at.P, d = zeros(at.P,1); d(p) = 1e-6; slopes(:,p) = reshape(artificial(x+d,at,E,Xstr,e)-artificial(x-d,at,E,Xstr,e),[],1)/2e-6; end
    se = reshape(sqrt(sum((slopes*C).*slopes,2)),size(right)); worst = max(worst,[max(abs(r.Effects(:)-right(:))),max(abs(r.Std(:)./se(:)-1))]); names = {'a';'b';'c (log)'}; if ScaleLV, names{4,1} = 'Scale'; end
    assert(worst(1) < 1e-10 && worst(2) < 1e-6 && isequal(r.Latent',find(indicators == 1)) && isequal(r.Names,names) && isequal(r.Details(:,[1:4:end,3:4:end]),[r.Effects,r.Std]),'Specification %d: effects %s instead of %s, standard errors %s instead of %s.',i,mat2str(r.Effects,4),mat2str(right,4),mat2str(r.Std,4),mat2str(se,4));
end
flat = false(1,at.P); flat(at.G(1,2)) = true; E.BLimit = flat; R.bhat(at.G(2,2)) = 0; R.ihess(at.G(2,2),:) = 0; R.ihess(:,at.G(2,2)) = 0; r = hybrid_answer_effects(model,R,E,struct('Xstr',Xstr,'Xmea',Xmea));
assert(isequal(isnan(r.Std)',[1 1 0 0]) && r.Effects(2) == 0,'No standard error without curvature, or for an interaction that is held at zero: %s.',mat2str(r.Std,3));
[r,rows] = hybrid_answer_effects(model,R,rmfield(E,'NamesA'),struct('Xstr',Xstr,'Xmea',Xmea)); assert(isempty(r) && contains(rows{2},'not calculated'),'An error in the table must not stop the model.');
% covariates that change the latent variable and the coefficients: another loading, with the structural coefficient, interactions, effects on the means and covariance factor that belong to it, has the same effects
[E,Xm,Xstr,Xmea] = specification('HMXL',1,2,[0 0 1],1,ones(3,1),[1 1 1]); E.NVarStr = 1; E.NamesA = names(1:3); at = hybrid_places('HMXL',E,1,1,0,Xmea); S = var(Xstr,1); low = tril(true(3)); x = [1;1;1;.9;.2;-.1;.8;.3;.7;.2;-.3;.1;.5;-.4;.3;.6;.8;-1;0;0]; assert(numel(x) == at.P && at.load == 17);
other = x; share = @(a) 1/(1+a^2*S); slope = @(l,a) l*sqrt(share(a))*a/sqrt(l^2*share(a)+1); other(at.load) = 1.6; other(at.A) = fzero(@(a) slope(1.6,a)-slope(x(at.load),x(at.A)),x(at.A)); s = [share(x(at.A)),share(other(at.A))]; l = [x(at.load),other(at.load)]; w = l.*s./sqrt(l.^2.*s+1);
other(at.G) = x(at.G)*w(1)/w(2); other(at.Bm) = x(at.Bm)+x(at.G)*sqrt(s(1))*x(at.A)-other(at.G)*sqrt(s(2))*other(at.A); V = zeros(3); V(low) = x(at.V); V = chol(V*V'+x(at.G)*x(at.G)'*s(1)-other(at.G)*other(at.G)'*s(2),'lower'); other(at.V) = V(low);
R.ihess = eye(at.P); R.bhat = x; a = hybrid_answer_effects('HMXL',R,E,struct('Xstr',Xstr,'Xmea',Xmea)); R.bhat = other; b = hybrid_answer_effects('HMXL',R,E,struct('Xstr',Xstr,'Xmea',Xmea)); simple = [x(at.G(1))*l(1)/sqrt(l(1)^2+1),other(at.G(1))*l(2)/sqrt(l(2)^2+1)];
assert(max(abs(a.Effects-b.Effects)) < 1e-10 && abs(diff(simple)) > .01,'The effects change with the loading: %s and %s.',mat2str(a.Effects,4),mat2str(b.Effects,4));
fprintf('HYBRID_IDENTIFICATION_EFFECTS_PASS %.1g %.1g\n',worst);
end

function m = artificial(x,at,E,Xstr,e)
K = 3; L = E.NLatent; C = blkdiag(zeros(K),eye(L)); if E.FullCov == 2, C(at.Place) = x(at.V); C(K+1:end,:) = C(K+1:end,:)./vecnorm(C(K+1:end,:),2,2); elseif ~isempty(at.V), V = zeros(K); V(at.Place) = x(at.V); C(1:K,1:K) = V; end
u = e(:,1:K+L)*C'; LV = Xstr*reshape(x(at.A),[],L)+u(:,K+1:end); LV = LV./std(LV,1); b = LV*reshape(x(at.G),K,L)'+u(:,1:K); if ~isempty(at.bs), b = [b,LV*x(at.bs)]; end
single = find(sum(E.MeaMatrix,2) == 1)'; m = zeros(size(b,2),numel(single)); known = [ones(size(e,1),1),Xstr]; b = b-known*(known\b);
for i = 1:numel(single)
    j = find(E.MeaMatrix(single(i),:) == 1); noise = 1; if at.Type(j) == 1, noise = pi/sqrt(3); elseif at.Type(j) == 0, noise = exp(x(at.sigma(j))); end
    y = x(at.load(single(i),j))*LV(:,single(i))+noise*e(:,K+L+j); y = y-known*(known\y); m(:,i) = mean(b.*y)'/std(y,1);
end
end

function models(outDir)
F = hybrid_public_fixture('HMXL','mea',2,'D',0,'NP',150); I = rmfield(F.INPUT,'Xstr'); E = F.EstimOpt; E.OutputDir = outDir; E.NRep = 256; E.LVMatrix = [1;0;0]; E.NamesMea = {'Trust'}; fits = cell(1,3); given = {[],.8,0}; b = F.b0; b(8:9) = 0; at = 10; % 3 means, 3 standard deviations, 3 interactions
for i = 1:3
    E.IndicatorReliability = given{i}; E.Display = double(i == 1); [fits{i},id,text] = estimate('HMXL',I,E,b);
    if i == 1, assert(contains(text,'loading, which no data can tell, held at 1')); sheet = readcell(fits{1}.OutputFile,'Sheet','Results'); assert(any(cellfun(@(x) ischar(x) && contains(x,'Interactions x 0.71'),sheet(:))),'No row in the results file.');
        [k,c] = find(cellfun(@(x) ischar(x) && strcmp(x,'Effects of one SD of the answer'),sheet)); assert(isscalar(k) && contains(text,'Effects of one SD of the answer') && contains(sheet{k+1,c},'Trust') && max(abs([sheet{k+3,c},sheet{k+3,c+2}]-[fits{1}.AnswerEffects.Effects(1),fits{1}.AnswerEffects.Std(1)])) < 1e-10,'The table of the effects is not in the results file.'); end
    names = {'HMXL:OneIndicator','HMXL:OneIndicator','HMXL:NotIdentified'}; assert(ismember(names{i},id),'The warning %s is missing: %s.',names{i},strjoin(id,', '));
end
assert(abs(fits{1}.bhat(at)-1) < 1e-12 && abs(fits{2}.bhat(at)-2) < 1e-12 && isnan(fits{1}.std(at)) && isequal(fits{1}.Identification.Held,[1 1 1 .5 1]) && isfinite(fits{1}.std(7)) && isempty(fits{3}.Identification.Held) && fits{3}.bhat(at) ~= 1);
effect = [fits{1}.AnswerEffects.Effects(1),fits{2}.AnswerEffects.Effects(1)]; right = [fits{1}.bhat(7)*sqrt(.5),fits{2}.bhat(7)*sqrt(.8)]; error_ = [fits{1}.AnswerEffects.Std(1),fits{2}.AnswerEffects.Std(1)]; z = [fits{1}.bhat(7)/fits{1}.std(7),fits{2}.bhat(7)/fits{2}.std(7)];
assert(max(abs(effect-right)) < 1e-12 && max(abs(error_./[fits{1}.std(7)*sqrt(.5),fits{2}.std(7)*sqrt(.8)]-1)) < 1e-9 && abs(diff(error_)) < .1*error_(1) && abs(diff(effect)) < .25*error_(1) && abs(diff(z)) < .5 && abs(fits{1}.LL-fits{2}.LL) < .5,'Effects of one standard deviation of the answer %s, z %s, LL %.3f and %.3f.',mat2str(effect,3),mat2str(z,3),fits{1}.LL,fits{2}.LL);
E.IndicatorReliability = 1; try, estimate('HMXL',I,E,b); failed = false; catch problem, failed = strcmp(problem.identifier,'HMXL:IndicatorReliability'); end, assert(failed,'A reliability of 1 is not possible.');
E.IndicatorReliability = []; E.BActive = ones(1,numel(b)); E.BActive(at) = 0; b(at) = .3; [r,id] = estimate('HMXL',I,E,b); assert(r.bhat(at) == .3 && ~any(contains(id,{'OneIndicator','NotIdentified'})) && isempty(rowsOf('HMXL',r)) && abs(r.AnswerEffects.Effects(1)-r.bhat(7)*.3/sqrt(1.09)) < 1e-12,'A loading held by the user changed.');
fprintf('HYBRID_IDENTIFICATION_HMXL_PASS effect %.3f and %.3f, z %.2f and %.2f, LL %.3f and %.3f\n',effect,z,fits{1}.LL,fits{2}.LL);

F = hybrid_public_fixture('MIMIC','mea',0,'D',2,'NP',150); E = F.EstimOpt; E.OutputDir = outDir; [r,id] = estimate('MIMIC',F.INPUT,E,F.b0); y = F.raw.Ymea; total = exp(2*r.bhat(5))+r.bhat(4)^2;
assert(ismember('MIMIC:OneIndicator',id) && abs(r.bhat(4)-sqrt(.5)*std(y,1)) < 1e-10 && abs(total-var(y,1)) < .05*var(y,1),'MIMIC: warnings %s, loading %.6f, variance of the answer %.4f, in the model %.4f.',strjoin(id,', '),r.bhat(4),var(y,1),total);
F = hybrid_public_fixture('HMNL','mea',2,'D',0); I = rmfield(F.INPUT,'Xstr'); E = F.EstimOpt; E.OutputDir = outDir; [r,id] = estimate('HMNL',I,E,F.b0); assert(~any(contains(id,{'OneIndicator','NotIdentified'})) && isequal(r.Identification.Assumed,1) && contains(rowsOf('HMNL',r),'from the assumption') && all(r.AnswerEffects.Std > 0));
E.IndicatorReliability = .5; [r,id] = estimate('HMNL',I,E,F.b0); assert(~any(contains(id,'OneIndicator')) && r.bhat(7) == 1 && isequal(r.Identification.Held,[1 1 1 .5 0]));
fprintf('HYBRID_IDENTIFICATION_MODELS_PASS\n');
end

function text = rowsOf(model,r)
[~,rows] = hybrid_answer_effects(model,r,r.EstimOpt,r.INPUT); text = char(strjoin(string(rows(:,2)),' '));
end

function [r,ids,text] = estimate(model,I,E,b0) %#ok<INUSD>
% the results, the identifiers of the warnings and what was printed
global B_backup %#ok<GVMIS>
B_backup = []; field = model; if strcmp(model,'HMXL'), field = 'HMXL_d'; end
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); O.Display = 'off'; O.OutputFcn = []; R.(field).b0 = b0; for name = {'OneIndicator','NotIdentified'}, warning('on',[model ':' name{1}]); end %#ok<NASGU>
[text,r] = evalc([model '(I,R,E,O)']); ids = {};
if contains(text,'whose loading cannot be estimated'), ids{end+1} = [model ':OneIndicator']; end, if contains(text,'standard errors mean nothing'), ids{end+1} = [model ':NotIdentified']; end
end

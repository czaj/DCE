function test_mxl_spike(outDir,parts)
% Estimated probability masses in MXL (EstimOpt.Spike).
%
%   test_mxl_spike(outDir)            % everything, about five minutes
%   test_mxl_spike(outDir,parts)      % a cellstr with some of the parts
%
%   'likelihood' - LL_mxl against a separately coded likelihood with explicit
%                  loops, and its gradient against central differences, for
%                  preference/WTP space x FullCov 0/1 x Xm x Xs x missing data;
%                  a mass of zero and the option switched off reproduce MXL;
%   'scores'     - individual scores and posterior probabilities of the masses against
%                  the same separate code, also with Xm that vary between tasks;
%   'options'    - unsupported specifications and wrong dimensions raise a clear
%                  error, starting values with and without the masses;
%   'estimation' - MXL on simulated data: masses recovered, LL not below the
%                  nested MXL, delta-method SE, logit interval, LR test, ESS,
%                  individual scores and the .xlsx output;
%   'boundary'   - data without a mass: warning, no SE, the rest unaffected.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if nargin < 2 || isempty(parts), parts = {'likelihood','scores','options','estimation','boundary'}; end
parts = cellstr(parts);
if ~isfolder(outDir), mkdir(outDir); end
if ismember('likelihood',parts), testLikelihood(); end
if ismember('scores',parts), testScores(); end
if ismember('options',parts), testOptions(outDir); end
if ismember('estimation',parts), testEstimation(outDir); end
if ismember('boundary',parts), testBoundary(outDir); end
fprintf('MXL_SPIKE_PASS %s\n',strjoin(parts,', '));
end

%% likelihood and gradient

function testLikelihood()
worst = zeros(1,5);
count = 0;
for wtp = 0:2
    for fullCov = 0:1
        for meanMode = 0:2
            for scaleMode = 0:1
                for missing = 0:2
                    C = fixture(wtp,fullCov,meanMode,scaleMode,missing);
                    name = sprintf('WTP%d FullCov%d Xm%d Xs%d missing%d',wtp,fullCov,meanMode,scaleMode,missing);
                    [f,g] = evaluate(C,C.b);
                    value = evaluate(C,C.b);
                    err = [max(abs(f-reference(C,C.b))),max(abs(f-value)),0,0,0];
                    numeric = zeros(size(g));
                    for j = 1:numel(C.b)
                        h = 5e-4; % fourth-order central differences
                        step = @(s) evaluate(C,C.b+s*h*((1:numel(C.b))' == j));
                        numeric(:,j) = (8*(step(1)-step(-1))-(step(2)-step(-2)))/(12*h);
                    end
                    err(3) = max(abs(g-numeric),[],'all')/max(1,max(abs(g),[],'all'));
                    % the masses vanish: MXL without them, value and gradient
                    J = nnz(C.EstimOpt.Spike);
                    gone = [C.b(1:end-J);-40*ones(J,1)];
                    [f0,g0] = evaluate(C,gone);
                    plain = C;
                    plain.EstimOpt.Spike = zeros(1,C.EstimOpt.NVarA);
                    [f1,g1] = evaluate(plain,C.b(1:end-J));
                    err(4) = max(max(abs(f0-f1)),max(abs(g0(:,1:end-J)-g1),[],'all'));
                    err(4) = max(err(4),max(abs(g0(:,end-J+1:end)),[],'all'));
                    % the option off is the code path without the option
                    plain.EstimOpt = rmfield(plain.EstimOpt,{'Spike','SpikeAt'});
                    [f2,g2] = evaluate(plain,C.b(1:end-J));
                    err(5) = max(max(abs(f1-f2)),max(abs(g1-g2),[],'all'));
                    assert(err(1) < 1e-12 && err(2) < 1e-13,'%s: likelihood %.3g',name,max(err(1:2)))
                    assert(err(3) < 1e-9,'%s: gradient %.3g',name,err(3))
                    assert(err(4) < 1e-12 && err(5) == 0,'%s: nested MXL %.3g %.3g',name,err(4),err(5))
                    worst = max(worst,err);
                    count = count+1;
                end
            end
        end
    end
end
fprintf(['SPIKE_LIKELIHOOD_PASS %d cases: independent code %.2g, gradient against central ', ...
    'differences %.2g, vanishing masses %.2g, option off %.2g\n'],count,worst(1),worst(3),worst(4),worst(5));
end

function [f,g] = evaluate(C,b)
if nargout > 1
    [f,g] = LL_mxl(C.YY,C.XXa,C.XXm,C.Xs,C.err,C.EstimOpt,b);
else
    f = LL_mxl(C.YY,C.XXa,C.XXm,C.Xs,C.err,C.EstimOpt,b);
end
end

function testScores()
worst = zeros(1,3);
count = 0;
for wtp = 0:2
    for fullCov = 0:1
        for meanMode = 0:2
            for scaleMode = 0:1
                for missing = 0:2
                    C = fixture(wtp,fullCov,meanMode,scaleMode,missing);
                    [~,score,mass] = reference(C,C.b);
                    [a,p] = BayesScoresMXL(C.YY,C.XXa,C.XXm,C.Xs,C.err,C.EstimOpt,C.b);
                    done = any(~isnan(C.YY),1)'; % the coefficients of a respondent without choices vary with nothing
                    err = [max(abs(a(done,:)-score(done,:)),[],'all'),max(abs(p-mass),[],'all'),0];
                    if meanMode == 2 || missing == 0 % other cases: test_mxl_distributions
                        plain = C;
                        plain.EstimOpt = rmfield(plain.EstimOpt,{'Spike','SpikeAt'});
                        plain.b = C.b(1:end-nnz(C.EstimOpt.Spike));
                        [~,score] = reference(plain,plain.b);
                        a = BayesScoresMXL(C.YY,C.XXa,C.XXm,C.Xs,C.err,plain.EstimOpt,plain.b);
                        err(3) = max(abs(a(done,:)-score(done,:)),[],'all');
                    end
                    assert(all(err < 1e-10),'WTP%d FullCov%d Xm%d Xs%d missing%d: scores differ by %s',wtp,fullCov,meanMode,scaleMode,missing,mat2str(err,2));
                    worst = max(worst,err);
                    count = count+1;
                end
            end
        end
    end
end
fprintf('SPIKE_SCORES_PASS %d cases: scores %.1e, probabilities of the masses %.1e, scores without the option %.1e\n',count,worst);
end

function [f,score,posterior] = reference(C,b)
% Loops over respondents, patterns, draws and tasks; shares no code with MXL.
E = C.EstimOpt;
K = E.NVarA; A = E.NAlt; T = E.NCT; R = E.NRep;
if isfield(E,'Spike'), masses = find(E.Spike); else, masses = []; end
J = numel(masses);
mu = b(1:K);
L = zeros(K);
if E.FullCov
    pos = K;
    for c = 1:K
        for r = c:K
            pos = pos+1;
            L(r,c) = b(pos);
        end
    end
else
    for k = 1:K, L(k,k) = b(K+k); end
    pos = 2*K;
end
D = reshape(b(pos+1:pos+K*E.NVarM),K,E.NVarM); pos = pos+K*E.NVarM;
phi = b(pos+1:pos+E.NVarS); pos = pos+E.NVarS;
share = 1./(1+exp(-b(pos+1:pos+J)));
f = zeros(E.NP,1);
score = zeros(E.NP,K);    % posterior means of the coefficients, averaged over the completed tasks
posterior = zeros(E.NP,J); % and probabilities of the masses
for n = 1:E.NP
    total = 0;
    for pattern = 0:2^J-1
        on = bitget(pattern,1:J) == 1;
        weight = prod(share(on))*prod(1-share(~on));
        for r = 1:R
            latent = mu+L*C.err(:,(n-1)*R+r);
            prob = 1;
            average = zeros(1,K);
            tasks = 0;
            for t = 1:T
                V = NaN(A,1);
                own = zeros(0,K);
                for a = 1:A
                    row = (t-1)*A+a;
                    if isnan(C.YY(row,n)), continue; end
                    all_ = (n-1)*A*T+row;
                    beta = latent;
                    if E.NVarM > 0
                        if E.mCT, beta = beta+D*C.XXm(:,all_); else, beta = beta+D*C.XXm(:,n); end
                    end
                    for k = 1:K
                        if E.Dist(k) == 1, beta(k) = exp(beta(k)); end
                    end
                    if any(on), beta(masses(on)) = E.SpikeAt(masses(on)); end
                    own(end+1,:) = beta'; %#ok<AGROW>
                    for k = 1:K-E.WTP_space
                        if E.WTP_space > 0, beta(k) = beta(k)*beta(E.WTP_matrix(k)); end
                    end
                    V(a) = C.XXa(row,:,n)*beta;
                    if E.NVarS > 0, V(a) = V(a)*exp(C.Xs(all_,:)*phi); end
                end
                y = find(C.YY((t-1)*A+(1:A),n) == 1);
                if ~isempty(y), prob = prob*exp(V(y))/sum(exp(V),'omitnan'); end
                if ~isempty(own), average = average+mean(own,1); tasks = tasks+1; end
            end
            total = total+weight*prob/R;
            score(n,:) = score(n,:)+weight*prob/R*average/tasks;
            posterior(n,:) = posterior(n,:)+weight*prob/R*on;
        end
    end
    f(n) = -log(total);
    score(n,:) = score(n,:)/total;
    posterior(n,:) = posterior(n,:)/total;
end
end

function C = fixture(wtp,fullCov,meanMode,scaleMode,missing)
stream = RandStream('mt19937ar','Seed',1000*wtp+100*fullCov+10*meanMode+scaleMode+missing);
K = 5; A = 3; T = 4; NP = 5; R = 12;
E = struct('NAlt',A,'NCT',T,'NP',NP,'NRep',R,'NVarA',K,'NVarM',2*(meanMode > 0), ...
    'NVarS',scaleMode,'Dist',[0 1 -1 1 1],'WTP_space',wtp,'WTP_matrix',[],'FullCov',fullCov, ...
    'Triang',[],'NVarNLT',0,'NLTVariables',[],'NLTType',[],'Johnson',0, ...
    'NCTMiss',T*ones(NP,1),'NAltMiss',A*ones(NP,1),'NAltMissInd',A*ones(T,NP), ...
    'NAltMissIndExp',A*ones(A*T,NP),'MissingCT',false(T,NP),'RealMin',0,'ExpB',[], ...
    'mCT',double(meanMode == 2),'GPU','cpu');
E.Spike = [1 1 0 0 0];
E.SpikeAt = [0 .7 0 0 0];
switch wtp
    case 0, E.Spike(5) = 1;                      % the cost in preference space
    case 1, E.WTP_matrix = 5*ones(1,4);
    case 2, E.WTP_matrix = [4 5 5];
end
index = tril(ones(K));
index(index == 1) = 1:K*(K+1)/2;
E.DiagIndex = diag(index);
[i,j] = find(tril(true(K)));
E.indx1 = i'; E.indx2 = j';
C.XXa = randn(stream,A*T,K,NP);
C.XXa(:,4:5,:) = -abs(C.XXa(:,4:5,:));
C.err = randn(stream,K,R*NP);
C.err(3,:) = 0;
C.YY = zeros(A*T,NP);
for n = 1:NP
    for t = 1:T, C.YY((t-1)*A+randi(stream,A),n) = 1; end
end
if missing == 1                                  % whole tasks, one respondent with none left
    C.YY(1:A,1) = NaN; C.YY(A+1:3*A,2) = NaN; C.YY(:,4) = NaN;
elseif missing == 2                              % some alternatives
    for n = 1:NP
        row = find(C.YY(1:A,n) == 0,1);
        C.YY(row,n) = NaN;
    end
    C.YY(A+1:2*A,3) = NaN;
end
missingRows = isnan(C.YY);
for k = 1:K
    x = reshape(C.XXa(:,k,:),A*T,NP); x(missingRows) = NaN; C.XXa(:,k,:) = x;
end
switch meanMode
    case 0, C.XXm = zeros(0,NP);
    case 1, C.XXm = randn(stream,2,NP);
    case 2, C.XXm = randn(stream,2,A*T*NP);
end
C.Xs = randn(stream,A*T*NP,scaleMode);
L = tril(.25*randn(stream,K))+diag([.8 .5 0 .4 .6]);
L(3,:) = 0; L(:,3) = 0;
if fullCov, spread = L(tril(true(K))); else, spread = diag(L); end
C.b = [.4;-.5;.3;-.2;.1;spread;.2*randn(stream,K*E.NVarM,1);.3*ones(scaleMode,1); ...
    -1+.8*(1:nnz(E.Spike))'];
C.EstimOpt = E;
end

%% options and starting values

function testOptions(outDir)
[I,E] = simulate(5,40,4,[.3 .3 .3]);
[I,R,E,O] = prepare(I,E,outDir);
E.NRep = 20;
O.MaxIter = 0; % the estimates are the starting values
quiet = onlySpikeWarnings();
restore = onCleanup(@() warning(quiet));
K = 4;

% what is not supported stops with an error before the estimation
bad = 'MXL:SpikeSpecification';
fails(bad,I,R,E,O,'Spike',[1 0 0]);
fails(bad,I,R,E,O,'Spike',[1 0 .5 0]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'SpikeAt',[0 0]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'SpikeAt',NaN);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'SpikeStart',[0 .5]);
fails(bad,I,R,E,O,'Spike',[0 0 0 1]);                       % the cost in WTP-space
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'Dist',[-1 0 0 1]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'Dist',[0 3 0 1]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'Dist',[2 0 0 1]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'NLTVariables',2,'WTP_space',0);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'ExpB',[zeros(1,2*K),1]);
fails(bad,I,R,E,O,'Spike',[1 0 0 0],'BActive',[ones(1,2*K),0]); % held, but at what value?
fails('MXL:ISSpecification',I,R,E,O,'Spike',[1 0 0 0],'ImportanceSampling',1);
fails('MXL:ISSpecification',I,R,E,O,'Spike',[1 0 0 0],'ImportanceSampling','fixed');
Im = I;                                                      % Xm that varies between alternatives
Im.Xm = randn(size(I.Y));
Em = E;
Em.Spike = [1 0 0 0];
Em.Scores = 1;
Em.NVarM = 1;
Em.NamesM = {'m1'};
A = run(Im,R,Em,O);
assert(isequal(size(A.Scores),[E.NP K]) && all(isfinite(A.Scores),'all') && isequal(size(A.SpikeScores),[E.NP 1]) && all(A.SpikeScores > 0 & A.SpikeScores < 1))

% nothing changes with the option switched off
off = E;
off.Spike = zeros(1,K);
A = run(I,R,E,O);
B = run(I,R,off,O);
assert(isequal(A.bhat,B.bhat) && A.LL == B.LL && ~isfield(B,'Spike') && isequaln(A.R_out,B.R_out))

% starting values: with the logits, without them, from earlier estimates
E.Spike = [0 1 1 0];
b = [.5;1;1.5;-.5;1;1;1;.5];
S = startAt(R,struct('b0',[b;-1;.3]));
A = run(I,S,E,O);
assert(isequal(A.b0_old,[b;-1;.3]))
S.MXL_d.b0 = b;
A = run(I,S,E,O);
shares = 1./(1+exp(-A.b0_old(9:10)));
assert(isequal(A.b0_old(1:8),b) && all(min(abs(shares-[.05 .2 .5]),[],2) < 1e-12))
E.SpikeStart = .3;
A = run(I,S,E,O);
assert(isequal(A.b0_old(1:8),b) && max(abs(1./(1+exp(-A.b0_old(9:10)))-.3)) < 1e-12)
E = rmfield(E,'SpikeStart');
S.MXL_d.b0 = [b;1];                                          % the wrong length is not used
[A,text] = run(I,S,E,O);
assert(contains(text,'Incorrect no. of starting values') && numel(A.b0_old) == 10 && ~isequal(A.b0_old(1:8),b))

S = startAt(R,struct('b0',[b;-1;.3]));
spiked = run(I,S,E,O);
one = E;
one.Spike = [1 1 0 0];                                       % the logit of attribute 2 is known
A = run(I,startAt(R,spiked),one,O);
assert(isequal(A.b0_old(1:8),b) && A.b0_old(10) == -1 && ismembertol(1/(1+exp(-A.b0_old(9))),[.05 .2 .5]))
full = E;
full.FullCov = 1;
A = run(I,startAt(R,spiked),full,O);
C = diag(b(5:8));
assert(isequal(A.b0_old,[b(1:4);C(tril(true(K)));-1;.3]))
full.Spike = zeros(1,K);                                     % MXL after a model with masses
A = run(I,startAt(R,spiked),full,O);
assert(isequal(A.b0_old,[b(1:4);C(tril(true(K)))]))

% a mass held at a given share, and constraints on the other parameters only
E.BActive = [ones(1,8),0,1];
O.MaxIter = 3;
A = run(I,startAt(R,struct('b0',[b;-1;.3])),E,O);
assert(A.bhat(9) == -1 && A.bhat(10) ~= .3 && isnan(A.std(9)) && ~isempty(A.Spike.Test.Note))
E.BActive = [0,ones(1,7)];
A = run(I,startAt(R,struct('b0',[b;-1;.3])),E,O);
assert(A.bhat(1) == b(1) && A.bhat(9) ~= -1)

% settings that are switched off rather than refused
E = rmfield(E,'BActive');
O.MaxIter = 0;
E.HessEstFix = 4;
[A,text] = run(I,startAt(R,struct('b0',[b;-1;.3])),E,O);
assert(A.EstimOpt.HessEstFix ~= 4 && contains(text,'exact Hessian not available'))
E.HessEstFix = 5;
E.GPU = 'gpu';
[~,text] = run(I,startAt(R,struct('b0',[b;-1;.3])),E,O);
assert(contains(text,'Using the CPU'))

% warnings
E.GPU = 'cpu';
E.WTP_space = 0;
E.Spike = [0 0 0 1];
[~,text] = run(I,startAt(R,struct('b0',[b;-1])),E,O);
assert(contains(text,'WTP is not defined'))

% covariates of the means and of the scale, weights and missing tasks together
[Ia,Ea] = simulate(6,40,4,[.3 .3 .3]);
rng(6)
person = @(x) repelem(x,12,1);
Ia.Xm = person(randn(40,1));
Ia.Xs = person(randn(40,1));
Ia.W = person(.5+rand(40,1));
Ia.Y(1:3) = NaN;
Ia.Y(12*7+(1:12)) = NaN;
[Ia,Ra,Ea,Oa] = prepare(Ia,Ea,outDir);
Ea.NRep = 20; Ea.WTP_space = 0; Ea.FullCov = 1; Ea.Spike = [1 0 1 0]; Ea.SpikeAt = [.5 0 0 0]; Ea.SpikeStart = .3; Ea.Scores = 1;
Oa.MaxIter = 5;
[A,text] = run(Ia,Ra,Ea,Oa);
assert(numel(A.bhat) == 4+10+4+1+2 && isequal(A.Spike.At,[.5;0]) && contains(text,'Probability masses'))
f = LL_mxl(A.INPUT.YY,A.INPUT.XXa,A.INPUT.XXm,A.INPUT.Xs,A.err,A.EstimOpt,A.bhat);
assert(std(A.INPUT.W) > 0 && abs(A.LL+sum(A.INPUT.W.*f)) < 1e-9)
assert(isequal(size(A.SpikeScores),[size(A.INPUT.YY,2),2]) && all(A.SpikeScores >= 0 & A.SpikeScores <= 1,'all'))
fprintf('SPIKE_OPTIONS_PASS\n')
end

%% estimation

function testEstimation(outDir)
quiet = onlySpikeWarnings();
restore = onCleanup(@() warning(quiet));
mass = [.3 .5 0];
for fullCov = 0:1
    [I,E] = simulate(14,300,12,mass);
    [I,R,E,O] = prepare(I,E,outDir);
    E.FullCov = fullCov;
    E.NRep = 100;
    name = 'MXL_d';
    if fullCov == 1, name = 'MXL'; end
    R.(name) = run(I,R,E,O);
    E.Spike = [1 1 0 0];
    E.Scores = 1;
    if fullCov == 1, E.SpikeStart = .2; end
    A = run(I,R,E,O);
    P = A.Spike;
    J = 2;
    rows = numel(R.(name).bhat)+(1:J);
    assert(A.exitf > 0 && A.LL > R.(name).LL+2 && all(abs(P.Share-mass(1:2)') < 3*P.SE), ...
        'LL %.4f, %.4f without the masses; shares %s, SE %s',A.LL,R.(name).LL,mat2str(P.Share',3),mat2str(P.SE',2))
    assert(fullCov == 1 || max(abs(P.Starts.Start1-[.05;.2;.5])) < 1e-12)
    assert(abs(max(P.Starts.LL)-A.LL) < 1e-9)

    % tables: shares, delta-method SE, interval through the logit
    theta = A.bhat(rows);
    se = sqrt(diag(A.ihess));
    se = se(rows);
    share = 1./(1+exp(-theta));
    h = 1e-5;
    slope = (1./(1+exp(-theta-h))-1./(1+exp(-theta+h)))/(2*h);
    assert(max(abs(P.Share-share)) < 1e-12 && max(abs(P.SE-slope.*se)) < 1e-8)
    assert(max(abs(P.CI95-1./(1+exp(-[theta-1.959964*se,theta+1.959964*se]))),[],'all') < 1e-7)
    assert(isequal(P.Attribute,[1;2]) && isequal(A.DetailsSpike(:,1),P.Share) && all(isnan(A.DetailsSpike(:,4))))

    % LR test
    LR = 2*(A.LL-R.(name).LL);
    p = .5*(1-gammainc(LR/2,.5))+.5*(1-gammainc(LR/2,1));
    assert(abs(P.Test.LR-LR) < 1e-9 && abs(P.Test.p-p) < 1e-10 && isempty(P.Test.Note))

    % the average posterior probability of a mass is its share at the maximum
    assert(max(abs(mean(A.SpikeScores)'-share)) < 1e-4)
    checkScores(A.INPUT,E,A)
    [ess,ll] = mxl_drawESS(A.INPUT,A.EstimOpt,A.err,A.bhat);
    assert(abs(ll-A.LL) < 1e-7 && all(ess >= 1 & ess <= E.NRep+1e-9))
    assert(isfield(A.diagnostics,'Simulator') && ~isempty(A.diagnostics.Simulator))

    % saved table
    kind = {'no','with'};
    file = dir(fullfile(E.OutputDir,['MXL (',kind{fullCov+1},' correlations, probability masses)*.xlsx']));
    sheet = readcell(fullfile(file(end).folder,file(end).name));
    title = cellfun(@(x) isequal(x,'Probability masses'),sheet);
    title(:,1) = false; % the note below the table
    [row,column] = find(title,1);
    assert(abs(sheet{row+2,column}-share(1)) < 1e-6 && abs(sheet{row+3,column}-share(2)) < 1e-6)
    line = string(sheet(row+2,cellfun(@ischar,sheet(row+2,:))));
    assert(~any(contains(line,'*')))

    % no test against a model that is not the same without the masses
    other = R;
    other.(name).EstimOpt.NRep = 99;
    O0 = O;
    O0.MaxIter = 0;
    other.(name).b0 = A.bhat;
    B = run(I,other,E,O0);
    assert(contains(B.Spike.Test.Note,'NRep') && isnan(B.Spike.Test.p))
    fprintf('SPIKE_ESTIMATION_PASS FullCov %d: masses %.3f (%.3f), %.3f (%.3f); true %.2f, %.2f; LR %.2f, p %.2g\n', ...
        fullCov,share(1),P.SE(1),share(2),P.SE(2),mass(1:2),LR,p);
end
end

function checkScores(I,E,A)
% Posterior means and mass probabilities of three respondents, explicit loops.
b = A.bhat;
K = E.NVarA;
if E.FullCov == 0
    L = diag(b(K+1:2*K));
else
    L = zeros(K);
    L(tril(true(K))) = b(K+1:K+K*(K+1)/2);
end
share = [A.Spike.Share;0;0];
draws = A.err;
R = E.NRep;
for n = [1 17 200]
    top = zeros(1,K);
    mass = zeros(1,2);
    bottom = 0;
    for m1 = 0:1
        for m2 = 0:1
            in = [m1;m2;0;0];
            w = prod(share(1:2).^in(1:2).*(1-share(1:2)).^(1-in(1:2)));
            for r = 1:R
                beta = b(1:K)+L*draws(:,(n-1)*R+r);
                beta(4) = exp(beta(4));
                beta(in == 1) = 0;
                v = I.XXa(:,:,n)*[beta(1:3)*beta(4);beta(4)];
                p = w;
                for t = 1:E.NCT
                    rows = (t-1)*E.NAlt+(1:E.NAlt);
                    p = p*exp(v(rows(I.YY(rows,n) == 1)))/sum(exp(v(rows)));
                end
                top = top+p*beta';
                mass = mass+p*in(1:2)';
                bottom = bottom+p;
            end
        end
    end
    assert(max(abs(top/bottom-A.Scores(n,:))) < 1e-9 && max(abs(mass/bottom-A.SpikeScores(n,:))) < 1e-9)
end
end

%% a mass that is not there

function testBoundary(outDir)
quiet = onlySpikeWarnings();
restore = onCleanup(@() warning(quiet));
[I,E] = simulate(23,300,12,[0 0 0]);
[I,R,E,O] = prepare(I,E,outDir);
E.NRep = 100;
E.Scores = 1;
R.MXL_d = run(I,R,E,O);
E.Spike = [1 0 0 0];
[A,text] = run(I,R,E,O);
assert(contains(text,'went to zero'))
assert(A.Spike.Share < .001 && isnan(A.std(9)) && isnan(A.Spike.SE) && contains(text,'no standard error'))
assert(abs(A.LL-R.MXL_d.LL) < 1e-3 && max(abs(A.bhat(1:8)-R.MXL_d.bhat)) < 1e-2)
assert(all(isfinite(A.std(1:8))) && max(abs(A.std(1:8)./R.MXL_d.std-1)) < 1e-2)
assert(A.Spike.Test.p > .49 && A.EstimOpt.params == 9)
assert(max(abs(A.Scores-R.MXL_d.Scores),[],'all') < 1e-2 && all(A.SpikeScores < 1e-3))
fprintf('SPIKE_BOUNDARY_PASS share %.2g, LL %.4f, without the mass %.4f\n',A.Spike.Share,A.LL,R.MXL_d.LL);
end

%% helpers

function [I,E] = simulate(seed,N,T,mass)
% WTP space, three attributes and minus the cost; share mass(k) of the
% respondents has a WTP of exactly zero for attribute k.
stream = RandStream('mt19937ar','Seed',seed);
A = 3; K = 4;
X = zeros(A,T,N,K);
X(1:2,:,:,1:3) = randi(stream,[0 1],2,T,N,3);
X(1:2,:,:,4) = -reshape(1.5*randi(stream,5,2*T*N,1),2,T,N);
wtp = [3;3;2]+[.8;1;1].*randn(stream,3,N);
wtp(rand(stream,3,N) < mass(:)) = 0;
scale = exp(-.2+.5*randn(stream,1,N));
Y = zeros(A,T,N);
for n = 1:N
    v = reshape(X(:,:,n,:),A*T,K)*(scale(n)*[wtp(:,n);1]);
    [~,choice] = max(reshape(v,A,T)-log(-log(rand(stream,A,T))),[],1);
    Y(sub2ind([A,T,N],choice,1:T,repmat(n,1,T))) = 1;
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K));
E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'ProjectName','spike', ...
    'NamesA',{{'x1';'x2';'x3';'-cost'}});
end

function [I,R,E,O] = prepare(I,E,outDir)
E.OutputDir = outDir;
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
E.WTP_space = 1; E.FullCov = 0; E.Dist = [0 0 0 1]; E.GPU = 'cpu';
E.RobustStd = 0; E.HessEstFix = 5; E.EffectiveMoments = 0; E.Drawskeep = 1; E.Scores = 0;
O.Display = 'off';
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function R = startAt(R,model)
R.MXL_d = model;
end

function [A,text] = run(I,R,E,O)
global B_backup
B_backup = [];
E.Display = 1;
[text,A] = evalc('MXL(I,R,E,O)');
end

function fails(id,I,R,E,O,varargin)
for k = 1:2:numel(varargin), E.(varargin{k}) = varargin{k+1}; end
try
    run(I,R,E,O);
catch ME
    assert(strcmp(ME.identifier,id),'%s instead of %s: %s',ME.identifier,id,ME.message)
    return
end
error('test:ExpectedError','Accepted: %s',strjoin(string(varargin(1:2:end))))
end

function state = onlySpikeWarnings()
state = warning;
warning('off','all')
for id = {'AtZero','AtOne','Cost','Patterns','BelowNested'}
    warning('on',['MXL:Spike',id{1}])
end
end

function result = bench_mxl_importance_sampling(model,sets,outDir)
% Coverage of the 95% confidence intervals of MXL in simulated data, with ordinary draws, with importance sampling
% (EstimOpt.ImportanceSampling = 1) and with the method 'diagonal', which 1 was up to version 1.2.0: the table in DRAWS.md.
%
%   bench_mxl_importance_sampling(model,sets)
%   bench_mxl_importance_sampling(model,sets,outDir)   keeps the estimates of every data set in outDir
%                       (mxl<k>_<set>.mat) and skips the data sets that are there already
%   result = ...        true values, estimates and standard errors, one column for a data set, one page for a method
%
%   sets   numbers of the data sets, 1:40 for the table, 1:50 for models 3 and 6; one takes from ten seconds to a minute
%   model  300 respondents, 3 alternatives (the third without attributes), normal coefficients and a lognormal one of the cost
%          1  6 coefficients with standard deviations of 0.6 to 1.4, 8 choice tasks
%          2  the same in WTP space with standard deviations twice as large, 12 choice tasks
%          3  5 correlated coefficients, 8 choice tasks (without 'diagonal', which needs independent ones)
%          4  10 coefficients, 8 choice tasks
%          5  model 1, but two of the standard deviations are zero
%          6  model 3 in WTP space with standard deviations 1.5 times as large, 12 choice tasks (one takes several minutes)
%
% DCE and Tools have to be on the path. The estimation starts from the true values, zero standard deviations from 0.05.
if nargin < 3, outDir = ''; elseif ~isfolder(outDir), mkdir(outDir); end
name = {'ordinary draws','importance sampling','diagonal'}; methods_ = 1:3; correlated = any(model == [3 6]); if correlated, methods_ = 1:2; end
for k = 1:numel(sets)
    [INPUT,E,true_,K,deviations] = data(model,1000+sets(k)); file = fullfile(outDir,sprintf('mxl%d_%03d.mat',model,sets(k)));
    if ~isempty(outDir) && isfile(file)
        one = load(file);
    else
        E.OutputDir = tempname; mkdir(E.OutputDir); remove = onCleanup(@() rmdir(E.OutputDir,'s'));
        [~,I,R,E,O] = evalc('DataCleanDCE(INPUT,E)'); O.Display = 'off'; E.NRep = 1024; E.AlignDraws = 0; E.Dist = [zeros(1,K-1) 1]; E.WTP_space = double(any(model == [2 6]));
        field = 'MXL_d'; start = true_; if correlated, field = 'MXL'; else, start(K+(1:K)) = max(start(K+(1:K)),.05); end, R.(field).b0 = start;
        one = struct('b',nan(numel(true_),3),'se',nan(numel(true_),3),'sd',nan(K,3),'seSD',nan(K,3),'below',nan(1,3),'seconds',nan(1,3),'draws',NaN);
        E.ImportanceSampling = 1; t = tic; [~,r] = evalc('MXL(I,R,E,O)'); s = r.IS; assert(s.success && s.Settled,'Data set %d: the estimates with importance sampling are not final.',sets(k));
        one.seconds(1:2) = [toc(t)-s.EstimationSeconds,s.EstimationSeconds]; one.draws = mean(s.NDraws); one = keep(one,1,r); one = keep(one,2,s);
        if ~correlated
            E.ImportanceSampling = 'diagonal'; R.(field).b0 = r.bhat; t = tic; [~,q] = evalc('MXL(I,R,E,O)'); if q.IS.success, one = keep(one,3,q.IS); one.seconds(3) = toc(t); end
        end
        clear remove, if ~isempty(outDir), save(file,'-struct','one'); end
    end
    fprintf('model %d, data set %d: mean of the first coefficient %s, its standard deviation %s\n',model,sets(k),strjoin(compose('%.2f (%.2f)',[one.b(1,methods_)',one.se(1,methods_)']),', '), ...
        strjoin(compose('%.2f (%.2f)',[one.sd(1,methods_)',one.seSD(1,methods_)']),', '));
    result.b(:,k,:) = [one.b(1:K,:);abs(one.sd)]; result.se(:,k,:) = [one.se(1:K,:);one.seSD]; result.below(k,:) = one.below > 0; result.seconds(k,:) = one.seconds; result.draws(k,1) = one.draws;
end
result.true = [true_(1:K);deviations]; zero = result.true == 0 & (1:2*K)' > K;
inside = double(abs(result.b-result.true) < norminv(.975)*result.se); inside(isnan(result.se)) = NaN; inside(zero,:,:) = NaN; % the interval of a standard deviation is not valid at zero
for m = methods_
    x = inside(:,:,m); spread = std(result.b(1:K,:,m),0,2,'omitnan'); se = median(result.se(1:K,:,m),2,'omitnan');
    fprintf('%-20s intervals with the true value: means %.1f%%, standard deviations %.1f%%; standard error of a mean / its standard deviation over the data sets: median %.2f, lowest %.2f; standard errors smaller than possible in %d, no estimates in %d of %d data sets; %.0f s\n', ...
        name{m},100*mean(x(1:K,:),'all','omitnan'),100*mean(x(K+1:end,:),'all','omitnan'),median(se./spread),min(se./spread),sum(result.below(:,m)),nnz(isnan(result.b(1,:,m))),numel(sets),mean(result.seconds(:,m),'omitnan'));
end
end

function one = keep(one,m,r)
one.b(:,m) = r.bhat; one.se(:,m) = r.std; one.sd(:,m) = r.DetailsV(:,1); one.seSD(:,m) = r.DetailsV(:,3);
if isfield(r.diagnostics,'SEBound'), one.below(m) = r.diagnostics.SEBound.NBelow; end
end

function [INPUT,E,b,K,deviations] = data(model,seed)
stream = RandStream('mt19937ar','Seed',seed); A = 3; N = 300; T = 8; J = 5; size_ = 1; costs = [.25 .5 .75 1 1.5 2]; wtp = any(model == [2 6]); correlated = any(model == [3 6]);
switch model, case 2, T = 12; size_ = 2; case 3, J = 4; case 4, J = 9; case 6, J = 4; T = 12; size_ = 1.5; end
K = J+1; mu = [.4+.6*mod((1:J)'*.37,1);.1]; mu(2:4:J) = -mu(2:4:J); sd = [size_*(.6+.8*mod((1:J)'*.61,1));.6*size_]; if model == 5, sd([2 4]) = 0; end
G = diag(sd); if correlated, C = eye(K); for i = 1:K, for j = 1:i-1, C(i,j) = (.5-.15*(i-j))*(-1)^(i+j); C(j,i) = C(i,j); end, end, G = G*chol(C,'lower'); end
X = zeros(A*T,K,N); Y = zeros(A*T,N);
for n = 1:N
    beta = mu+G*randn(stream,K,1); c = exp(beta(K));
    for t = 1:T
        x = zeros(A,K); for k = 1:J, if mod(k,2), x(1:2,k) = randi(stream,[0 1],2,1); else, x(1:2,k) = randi(stream,[0 2],2,1)/2; end, end, x(1:2,K) = -costs(randi(stream,6,2,1));
        if wtp, u = c*(x*[beta(1:J);1]); else, u = x*[beta(1:J);c]; end
        [~,choice] = max(u-log(-log(rand(stream,A,1)))); rows = (t-1)*A+(1:A); Y(rows(choice),n) = 1; X(rows,:,n) = x;
    end
end
deviations = sqrt(diag(G*G')); b = [mu;sd]; if correlated, b = [mu;G(tril(true(K)))]; end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),A*T*N,K));
E = struct('NP',N,'NCT',T,'NAlt',A,'FullCov',double(correlated),'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'ProjectName','coverage');
end

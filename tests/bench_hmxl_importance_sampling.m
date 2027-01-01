function result = bench_hmxl_importance_sampling(model,sets,outDir)
% Coverage of the 95% confidence intervals of HMXL in simulated data, with ordinary draws and with
% importance sampling (EstimOpt.ImportanceSampling = 1): the table in DRAWS.md.
%
%   bench_hmxl_importance_sampling(model,sets)
%   bench_hmxl_importance_sampling(model,sets,outDir)   keeps the estimates of every data set in
%                       outDir (model<k>_<set>.mat) and skips the data sets that are there already
%   result = ...        true values, estimates and standard errors of both, one column for a data set
%
%   sets   numbers of the data sets, 1:40 for the table; one takes one to three minutes
%   model  WTP space, lognormal scale, 200 respondents with 8 choice tasks; the standard deviations of
%          the status quo coefficient and of the logarithm of the scale are
%          1  2 and 1.2
%          2  4 and 2
%          3  2 and 1.2, correlated coefficients
%          4  3 and 1.5, two latent variables
%          5  3 and 1.5, two of the other three standard deviations are zero
%
% DCE and Tools have to be on the path. The estimation starts from the true values.
if nargin < 3, outDir = ''; elseif ~isfolder(outDir), mkdir(outDir); end
for k = 1:numel(sets)
    [INPUT,E,true_,field,K,deviations] = data(model,1000+sets(k)); file = fullfile(outDir,sprintf('model%d_%03d.mat',model,sets(k)));
    if ~isempty(outDir) && isfile(file)
        one = load(file);
    else
        E.OutputDir = tempname; mkdir(E.OutputDir); remove = onCleanup(@() rmdir(E.OutputDir,'s')); E.ImportanceSampling = 1;
        [~,I,R,E,O] = evalc('DataCleanDCE(INPUT,E)'); O.Display = 'off';
        E.WTP_space = 1; E.Dist = [zeros(1,K-1) 1]; start = true_;
        if model == 5, start(K+(1:K)) = max(start(K+(1:K)),.05); end % the likelihood has a stationary point where a standard deviation is zero
        R.(field).b0 = start;
        [~,r] = evalc('HMXL(I,R,E,O)'); clear remove
        assert(r.IS.success && r.IS.Settled,'Data set %d: the estimates with importance sampling are not final.',sets(k));
        one = struct('b',[r.bhat,r.IS.bhat],'se',[r.std,r.IS.std],'sd',[r.DetailsV(:,1),r.IS.DetailsV(:,1)],'seSD',[r.DetailsV(:,3),r.IS.DetailsV(:,3)], ...
            'below',[r.diagnostics.SEBound.NBelow,r.IS.diagnostics.SEBound.NBelow],'draws',mean(r.IS.NDraws));
        if ~isempty(outDir), save(file,'-struct','one'); end
    end
    fprintf('model %d, data set %d: mean of the status quo coefficient %.2f (%.2f) with ordinary draws, %.2f (%.2f) with importance sampling, %.0f draws\n', ...
        model,sets(k),one.b(1,1),one.se(1,1),one.b(1,2),one.se(1,2),one.draws);
    % means, standard deviations (also of correlated coefficients), then the others
    random = K; if model == 3, random = K*(K+1)/2; end, rest = K+random+1:numel(true_);
    result.b(:,k,:) = [one.b(1:K,:);one.sd;one.b(rest,:)]; result.se(:,k,:) = [one.se(1:K,:);one.seSD;one.se(rest,:)]; result.below(k,:) = one.below > 0;
end
result.true = [true_(1:K);deviations;true_(rest)];
inside = double(abs(result.b-result.true) < norminv(.975)*result.se); inside(isnan(result.se)) = NaN;
use = mean(isnan(result.se(:,:,2)),2) < .5; % not the standard deviations that have no standard error in most of the data sets, because the data do not tell them from zero
name = {'ordinary draws','importance sampling'}; coefficients = use & (1:numel(use))' <= 2*K;
for m = 1:2
    x = inside(:,:,m); fprintf('%-20s intervals with the true value: mean of the status quo coefficient %.1f%%, means and standard deviations %.1f%%, all parameters %.1f%%; standard errors smaller than possible in %d of %d data sets\n', ...
        name{m},100*mean(x(1,:),'omitnan'),100*mean(x(coefficients,:),'all','omitnan'),100*mean(x(use,:),'all','omitnan'),nnz(result.below(:,m)),numel(sets));
end
end

function [INPUT,E,b,field,K,deviations] = data(model,seed)
N = 200; T = 8; A = 3; costs = [.25 .5 1 1.5 2 3]; stream = RandStream('mt19937ar','Seed',seed);
mu = [-1;.6;.9;1.5]; sd = [2;.8;.15;1.2]; L = 1; levels = {[0 1],[0 .5 1]}; type = [2 0 2 0]; % indicators: 2 ordered, 0 continuous
onLV = [-.8 .3;.3 0;.1 .2;0 0];
switch model
    case 2, sd([1 4]) = [4;2];
    case 4, sd([1 4]) = [3;1.5]; L = 2;
    case 5, mu = [-.5;.6;.9;1.2;1.5]; sd = [3;0;0;.5;1.5]; onLV = [-1;.2;.3;.3;.3]; levels = {[0 1],[0 1],[0 1]}; type = [2 0 0];
end
K = numel(mu); onLV = onLV(:,1:L); factor = diag(sd); onX = [.5 -.3;-.4 .2]; onX = onX(:,1:L);
if model == 3, factor(2:4,1) = [.3;-.2;.4]; factor(3,2) = .1; end
Xstr = randn(stream,N,2); LV = ((Xstr-mean(Xstr))./std(Xstr)*onX+randn(stream,N,L))./sqrt(1+sum(onX.^2,1));
beta = mu+onLV*LV'+factor*randn(stream,K,N); X = zeros(A*T,K,N); Y = zeros(A*T,N);
for n = 1:N
    for t = 1:T
        rows = (t-1)*A+(1:A); x = zeros(A,K); x(1,1) = 1; % the status quo: no attributes, no cost
        for k = 2:K-1, x(2:3,k) = levels{k-1}(randi(stream,numel(levels{k-1}),2,1)); end
        x(2:3,K) = -costs(randi(stream,numel(costs),2,1));
        utility = exp(beta(K,n))*(x*[beta(1:K-1,n);1])-log(-log(rand(stream,A,1)));
        [~,chosen] = max(utility); Y(rows(chosen),n) = 1; X(rows,:,n) = x;
    end
end
J = numel(type); Xmea = zeros(N,J*L); measurement = [];
for l = 1:L, for i = 1:J
    q = (l-1)*J+i; loading = .9-.1*i;
    if type(i) == 2
        Xmea(:,q) = 1+sum(loading*LV(:,l)+randn(stream,N,1) > [-.8 0 .9],2); measurement = [measurement;loading;-.8;log(.8);log(.9)]; %#ok<AGROW>
    else
        Xmea(:,q) = .3+loading*LV(:,l)+.7*randn(stream,N,1); measurement = [measurement;.3;loading;log(.7)]; %#ok<AGROW>
    end
end, end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),A*T*N,K),'Xstr',repelem(Xstr,A*T,1),'Xmea',repelem(Xmea,A*T,1));
E = struct('NP',N,'NCT',T,'NAlt',A,'NLatent',L,'MeaSpecMatrix',repmat(type,1,L),'MeaMatrix',kron(eye(L),ones(1,J)),'NRep',1024,'Display',0, ...
    'SaveTxtOutput',0,'CheckSeparation',0,'ProjectName','coverage','FullCov',double(model == 3));
random = sd; field = 'HMXL_d'; if model == 3, random = factor(tril(true(K))); field = 'HMXL'; end
b = [mu;random;onLV(:);onX(:);measurement]; deviations = sqrt(diag(factor*factor'));
end

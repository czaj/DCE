function F = hybrid_public_fixture(model,varargin)
% Small simulated data set for tests of MIMIC, HMNL and HMXL through DataCleanDCE
% and the entry functions (hybrid_fixture.m builds likelihood arguments instead).
%
%   F = hybrid_public_fixture(model,'Name',value,...), model 'MIMIC', 'HMNL' or 'HMXL'
%
% Options (default): NP (60), NCT (4), NAlt (3), FullCov (0), mea ([0 2], type of each
% indicator: 0 OLS, 1 MNL with three categories, 2 ordered probit with four, 3 Poisson,
% 4 negative binomial), codes ([1 2 3], codes of the categories of an MNL indicator),
% missFirst (0, number of respondents whose first choice task is missing), missAlt (0,
% number of respondents whose last alternative is missing in the second task),
% weights (0), M (0, covariates of the means), mCT (0, 1: they vary between tasks),
% NS (0, covariates of scale), ScaleLV (0), D (2, structural covariates), Q (0,
% covariates of all measurement equations), seed (1).
%
% There are three attributes (the last one is minus cost) and one latent variable.
% F.INPUT is in the long format DataCleanDCE expects, F.EstimOpt holds NP, NCT, NAlt,
% the model options and quiet settings (Display = 0, no log file, 20 draws, CPU),
% F.b0 the data-generating parameters in the order of the model, F.field the name of
% the Results field for starting values (Results.(F.field).b0 = F.b0), F.index the
% positions in b0 of the structural parameters (bstr), the measurement parameters
% (bmea) and the interactions of the attributes with the latent variable (bl), F.raw the
% respondent-level data (Y with NaN for missing rows, X, Xm, Xs, Xstr, Ymea, Xexp, W).
o = struct('NP',60,'NCT',4,'NAlt',3,'FullCov',0,'mea',[0 2],'codes',[1 2 3],'missFirst',0,...
    'missAlt',0,'weights',0,'M',0,'mCT',0,'NS',0,'ScaleLV',0,'D',2,'Q',0,'seed',1);
for k = 1:2:numel(varargin)
    assert(isfield(o,varargin{k}),'hybrid_public_fixture: unknown option %s.',varargin{k});
    o.(varargin{k}) = varargin{k+1};
end
N = o.NP; T = o.NCT; A = o.NAlt; K = 3; D = o.D; M = o.M; Q = o.Q; I = numel(o.mea); rows = A*T;
rs = RandStream('mt19937ar','Seed',o.seed);
ba = [0.8;-0.6;1]; bl = [0.5;-0.4;0.3]; sd = [0.6;0.5;0.4]*strcmp(model,'HMXL');
bm = [0.3;-0.25;0.2]*(1-0.3*(0:M-1)); bs = 0.3*ones(o.NS,1); bsLV = 0.25*o.ScaleLV;
bstr = [0.6;-0.4;0.3]; bstr = bstr(1:D);
Xstr = randn(rs,N,D);
X = cat(2,randi(rs,[0 2],rows,2,N)-1,-randi(rs,[1 4],rows,1,N)/2);
Xm = repmat(randn(rs,1,M,N),rows,1,1);
if o.mCT, Xm = Xm+repelem(0.7*randn(rs,T,M,N),A,1,1); end
Xs = repelem(double(rand(rs,T,o.NS,N) > 0.5),A,1,1);
Xz = (Xstr-mean(Xstr,1))./std(Xstr,0,1);
e = randn(rs,K+1,N);
LV = (Xz*bstr+e(K+1,:)')/sqrt(var(Xz*bstr,1)+1);
Y = zeros(rows,N);
for n = 1:N
    for t = 1:T
        r = (t-1)*A+(1:A); u = zeros(A,1);
        for a = 1:A
            beta = ba+bm*reshape(Xm(r(a),:,n),M,1)+bl*LV(n)+sd.*e(1:K,n);
            scale = exp(reshape(Xs(r(a),:,n),1,o.NS)*bs+bsLV*LV(n));
            u(a) = scale*(X(r(a),:,n)*beta)-log(-log(rand(rs)));
        end
        if t == 2 && n > N-o.missAlt, u(A) = -Inf; Y(r(A),n) = NaN; end
        [~,chosen] = max(u); Y(r(chosen),n) = 1;
    end
end
Y(1:A,1:o.missFirst) = NaN;
Xexp = randn(RandStream('mt19937ar','Seed',o.seed+1000),N,Q)+0.5; % its own stream: the other data do not depend on Q
delta = 0.25*ones(Q,1); xq = ((Xexp-mean(Xexp,1))./std(Xexp,0,1))*delta;
Ymea = zeros(N,I); bmea = [];
for i = 1:I
    lambda = 0.7*(-1)^(i+1);
    switch o.mea(i)
        case 0
            Ymea(:,i) = 0.2+lambda*LV+xq+0.8*randn(rs,N,1);
            bmea = [bmea;0.2;lambda;delta;log(0.8)]; %#ok<AGROW>
        case 1
            u = [zeros(N,1),0.3+lambda*LV+xq,-0.2-0.6*lambda*LV-xq]-log(-log(rand(rs,N,3)));
            [~,category] = max(u,[],2);
            Ymea(:,i) = o.codes(category);
            bmea = [bmea;0.3;lambda;delta;-0.2;-0.6*lambda;-delta]; %#ok<AGROW>
        case 2
            Ymea(:,i) = 1+sum(lambda*LV+xq+randn(rs,N,1) > [-0.8 0.1 0.9],2);
            bmea = [bmea;lambda;delta;-0.8;log(0.9);log(0.8)]; %#ok<AGROW>
        case {3,4}
            mu = exp(0.4+lambda*LV+xq);
            if o.mea(i) == 4, mu = mu.*gaminv(rand(rs,N,1),1.5,1/1.5); end
            Ymea(:,i) = poissinv(rand(rs,N,1),mu);
            bmea = [bmea;0.4;lambda;delta]; %#ok<AGROW>
            if o.mea(i) == 4, bmea = [bmea;log(1.5)]; end %#ok<AGROW>
    end
end
W = ones(N,1);
if o.weights, W = 0.5+rand(rs,N,1); W = W*N/sum(W); end
switch model
    case 'MIMIC', b0 = [bstr;bmea]; field = 'MIMIC'; covariance = [];
    case 'HMNL', b0 = [ba;bm(:);bl;bs;bsLV(1:o.ScaleLV);bstr;bmea]; field = 'HMNL'; covariance = [];
    case 'HMXL'
        fields = {'HMXL_d','HMXL','HMXL_e'}; field = fields{o.FullCov+1};
        if o.FullCov == 0
            covariance = sd;
        elseif o.FullCov == 1
            V = diag(sd); covariance = V(tril(true(K)));
        else
            V = blkdiag(diag(sd),0); V(K+1,1:K) = 0.1;
            mask = tril(true(K+1)); mask(K+1,K+1) = false; covariance = V(mask);
        end
        b0 = [ba;covariance;bm(:);bl;bs;bsLV(1:o.ScaleLV);bstr;bmea];
    otherwise, error('hybrid_public_fixture: model must be MIMIC, HMNL or HMXL.');
end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),rows*N,K),'Xstr',repelem(Xstr,rows,1),'Xmea',repelem(Ymea,rows,1));
if M > 0, INPUT.Xm = reshape(permute(Xm,[1 3 2]),rows*N,M); end
if o.NS > 0, INPUT.Xs = reshape(permute(Xs,[1 3 2]),rows*N,o.NS); end
if Q > 0, INPUT.Xmea_exp = repelem(Xexp,rows,1); end
if any(isnan(Y(:))), INPUT.MissingInd = double(isnan(Y(:))); end
if o.weights, INPUT.W = repelem(W,rows,1); end
EstimOpt = struct('NP',N,'NCT',T,'NAlt',A,'NLatent',1,'MeaSpecMatrix',o.mea,'MeaMatrix',ones(1,I),...
    'NRep',20,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','hybrid_public_fixture');
if Q > 0, EstimOpt.MeaExpMatrix = ones(1,I); end
if ~strcmp(model,'MIMIC')
    EstimOpt.WTP_space = 0; EstimOpt.Dist = zeros(1,K); EstimOpt.ScaleLV = o.ScaleLV;
    if strcmp(model,'HMXL'), EstimOpt.FullCov = o.FullCov; end
end
index = struct('bmea',numel(b0)-numel(bmea)+1:numel(b0),'bstr',numel(b0)-numel(bmea)-D+1:numel(b0)-numel(bmea),'bl',[]);
if ~strcmp(model,'MIMIC'), index.bl = K+numel(covariance)+K*M+(1:K); end
F = struct('INPUT',INPUT,'EstimOpt',EstimOpt,'b0',b0,'field',field,'model',model,'index',index,...
    'raw',struct('Y',Y,'X',X,'Xm',Xm,'Xs',Xs,'Xstr',Xstr,'Ymea',Ymea,'Xexp',Xexp,'W',W));
end

function test_mxl_align_draws
% EstimOpt.AlignDraws = 1 (MXL/mxl_align_draws.m): the Sobol draws of every respondent are turned towards the directions on which his or her choices depend.
%
% 1. The draws are multiplied by an orthogonal matrix of each respondent, also with missing choice tasks and alternatives, constant coefficients, an attribute that does not vary,
%    an attribute that predicts the choices perfectly, and one or two monetary attributes in WTP space. It can be undone. An alternative that only Y marks as missing plays no part.
%    Draws stay as they are when the choices say nothing (a multinomial logit with all coefficients equal to zero), and a cost that is always the same does no harm in WTP space.
% 2. MXL uses them by default with Draws = 6, and they are the same whatever the starting values, distributions and correlations are. With AlignDraws = 0 the draws are those of
%    dceQuasiDraws, as up to version 1.2.0.
% 3. The simulated likelihood is that of the same model, with a smaller error: the scores at the true parameters of a model with 12 random coefficients, over 16 seeds, are closer
%    to those with very many draws.
state = rng; restoreRng = onCleanup(@() rng(state)); warnings = warning; restoreWarnings = onCleanup(@() warning(warnings)); warning('off','all'); %#ok<NASGU>
[I,E,b] = data(12,4,200,1); K = 12; A = E.NAlt; T = E.NCT; N = E.NP; X = permute(reshape(I.Xa,A*T,N,K),[1 3 2]); Y = reshape(I.Y,A*T,N);
o = struct('NVarA',K,'NP',N,'NAlt',A,'NCT',T,'NRep',K,'Dist',zeros(1,K),'WTP_space',0,'WTP_matrix',[]); unit = repmat(eye(K),1,N);
Y2 = Y; X2 = X; Y2(1:A,3) = NaN; r = find(Y(1:A,4) ~= 1,1); X2(r,:,4) = NaN; Y2(r,4) = NaN; X3 = X; X3(:,2,:) = 1; X3(:,5,:) = reshape(Y,A*T,1,N);
cases = {'as it is',Y,X,struct(); 'missing',Y2,X2,struct(); 'constant coefficients',Y,X,struct('Dist',[0 -1 1 0 -1 zeros(1,7)]); 'an attribute that does not vary, and a perfect one',Y,X3,struct(); ...
    'WTP space',Y,X,struct('WTP_space',1,'WTP_matrix',12*ones(1,11)); 'two monetary attributes',Y,X,struct('WTP_space',2,'WTP_matrix',[11*ones(1,5),12*ones(1,5)])};
for c = 1:size(cases,1)
    p = o; for f = fieldnames(cases{c,4})', p.(f{1}) = cases{c,4}.(f{1}); end, random = p.Dist ~= -1; e = unit; e(~random,:) = 0; U = reshape(mxl_align_draws(e,cases{c,2},cases{c,3},p),K,K,N); off = 0;
    for n = 1:N, off = max(off,norm(U(random,random,n)'*U(random,random,n)-eye(nnz(random)))); end
    back = mxl_align_draws(reshape(U,K,[]),cases{c,2},cases{c,3},p,true); assert(max(abs(back-e),[],'all') < 1e-12,'%s: the alignment is not undone.',cases{c,1});
    assert(off < 1e-12 && ~any(U(~random,:,:),'all') && norm(U(random,random,1)-eye(nnz(random))) > .1,'%s: the matrices are not orthogonal (%.2g).',cases{c,1},off);
end

X4 = X; X4(r,:,4) = 100; assert(isequal(mxl_align_draws(unit,Y2,X2,o),mxl_align_draws(unit,Y2,X4,o)),'An alternative that is missing in Y only changes the matrices.');
p = o; p.NVarA = 7; p.NP = 1; p.NCT = 14; p.NAlt = 2; p.NRep = 7; p.Dist = zeros(1,7); p.WTP_space = 1; p.WTP_matrix = 7*ones(1,6); Z = kron(eye(7),[1;0;1;0]); y = repmat([1;0;0;1],7,1); % every attribute is chosen once and not chosen once
assert(isequal(mxl_align_draws(eye(7),y,Z,p),eye(7)),'Draws are turned although the choices say nothing.');
Z(:,7) = 0; y(3:4) = [1;0]; U = mxl_align_draws(eye(7),y,Z,p); assert(all(isfinite(U),'all') && norm(U'*U-eye(7)) < 1e-12,'A cost that does not vary.');

[~,I1,R,E1,O] = evalc('DataCleanDCE(I,E)'); E1.Drawskeep = 1; E1.NRep = 64; O.Display = 'off'; O.MaxIter = 1; O.MaxIterations = 1; runs = {struct('Dist',zeros(1,K)),struct('Dist',[1 zeros(1,K-1)]),struct('Dist',zeros(1,K),'FullCov',1),struct('Dist',zeros(1,K),'AlignDraws',0)}; err = cell(1,4);
for c = 1:4, E2 = E1; for f = fieldnames(runs{c})', E2.(f{1}) = runs{c}.(f{1}); end, if c == 2, R.MXL_d.b0 = [b(1:K)*.5;b(K+1:end)]; end, [~,r] = evalc('MXL(I1,R,E2,O)'); err{c} = r.err; on(c) = r.EstimOpt.AlignDraws; end %#ok<AGROW>
plain = norminv(dceQuasiDraws(struct('NP',N,'NRep',64),K))'; assert(isequal(on,[1 1 1 0]) && isequal(err{1},err{2}) && isequal(err{1},err{3}) && isequal(err{4},plain),'The draws depend on the starting values, the distributions or the correlations, or AlignDraws = 0 changes them.');
o.NRep = 64; assert(max(abs(err{1}-mxl_align_draws(plain,Y,X,o)),[],'all') < 1e-12);

J = r.INPUT; F = r.EstimOpt; F.NRep = 2048; low = inf(N,1); total = zeros(N,1); sums = 0; % the reference: 32 x 2048 draws
for s = 1:32, [f,g] = LL_mxl(J.YY,J.XXa,J.XXm,J.Xs,norminv(dceQuasiDraws(struct('NP',N,'NRep',2048,'Seed1',100+s),K))',F,b); m = min(low,f); old = exp(m-low); old(isinf(low)) = 0; add = exp(m-f); sums = old.*sums+add.*g; total = old.*total+add; low = m; end
g0 = sums./total; root = inv(chol(g0'*g0)); size_ = zeros(1,2); F.NRep = 512; o.NRep = 512;
for s = 1:16
    e = norminv(dceQuasiDraws(struct('NP',N,'NRep',512,'Seed1',s),K))';
    for c = 1:2, if c == 2, e = mxl_align_draws(e,Y,X,o); end, [~,g] = LL_mxl(J.YY,J.XXa,J.XXm,J.Xs,e,F,b); size_(c) = size_(c)+sum(((sum(g,1)-sum(g0,1))*root).^2)/(2*K*16); end
end
size_ = sqrt(size_); fprintf('error of the scores with 512 draws, in standard errors: %.3f, with aligned draws %.3f\n',size_); assert(size_(2) < .9*size_(1),'The aligned draws are no better: %.3f and %.3f.',size_(2),size_(1));
fprintf('test_mxl_align_draws passed\n');
end

function [INPUT,E,b] = data(K,T,N,seed)
% K attributes with normal coefficients, 3 alternatives, the last one without attributes
rs = RandStream('mt19937ar','Seed',seed); A = 3; mu = .4+.6*mod((1:K)'*.37,1); mu(2:2:K) = -mu(2:2:K); sd = .5*(.6+.8*mod((1:K)'*.61,1)); b = [mu;sd]; X = zeros(A*T,K,N); Y = zeros(A*T,N);
for n = 1:N
    beta = mu+sd.*randn(rs,K,1);
    for t = 1:T, r = (t-1)*A+(1:A); x = zeros(A,K); x(1:2,:) = randi(rs,[0 2],2,K)/2; [~,j] = max(x*beta-log(-log(rand(rs,A,1)))); Y(r(j),n) = 1; X(r,:,n) = x; end
end
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),[],K)); E = struct('NP',N,'NCT',T,'NAlt',A,'Display',0,'SaveTxtOutput',0,'CheckSeparation',0,'GPU','cpu','ProjectName','align','OutputDir',tempdir);
end

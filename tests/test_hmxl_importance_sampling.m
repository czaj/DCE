function test_hmxl_importance_sampling(outDir)
% HMXL with EstimOpt.ImportanceSampling = 1, and the check of the smallest possible standard errors.
%
% 1. The likelihood with draws of one's own (hybrid_is_block.m): the same numbers as hybrid_block.m
%    when nothing is reweighted; coefficients that follow their levels partly, coefficients and latent
%    variables that follow the levels of other coefficients, and latent variables that are kept give the
%    likelihood of the same draws written out; scores equal to finite differences.
% 2. Simulated data with a large standard deviation of the status quo (2 random coefficients, one
%    latent variable). The likelihood is computed without simulation, on a grid. With 512 ordinary draws the
%    standard error of the mean of the status quo is below its bound, SD/sqrt(N), and the warning
%    dceSEBound:TooSmall is given; with importance sampling the estimates are at the maximum of the
%    exact likelihood and the standard errors are those of its Hessian.
% 3. The output: a results file of its own, consistent fields, the pilot unchanged.
% 4. Every respondent with weight 2 is the same as twice the information.
% 5. Correlated coefficients, one of them a function of the other in the data: the random part that is left
%    for the second one is close to zero, and the estimates must not fit the draws there. With the parameters of the
%    latent variable held, the standard errors are those that follow from the Hessian of the whole model.
% 6. Correlated coefficients of which one has next to no random part of its own: the directions in the covariance matrix that
%    the data do not determine are found, and the other standard errors do not depend on them, also when an element of the
%    covariance factor is held. In data in which one coefficient is the same for everybody the estimates settle, and the
%    other parameters have standard errors.
% 7. Standard deviations that are zero in the data: the estimation settles, they are kept without standard errors, and
%    the other estimates and standard errors are those of the model with constant coefficients in their place.
% 8. Options that are not available stop before the estimation.
if nargin < 1 || isempty(outDir), outDir = tempname; end
if ~isfolder(outDir), mkdir(outDir); end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
warnings = warning; restoreWarnings = onCleanup(@() warning(warnings)); %#ok<NASGU>
kernel();
weakDirections(); flatDirections();

[I,E] = data(0);
E.OutputDir = outDir;
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
E.WTP_space = 1; E.Dist = [0 -1 1]; O.Display = 'off'; O.OutputFcn = [];
R.HMXL_d.b0 = [-1;.8;1;3;0;1.5;-.8;0;0;.5;.8;-.6;log(1.3);.3;.7;log(.7);.2;.6;log(.8)];
warning('off','all'); warning('on','dceSEBound:TooSmall'); lastwarn('');
[~,plain] = evalc('HMXL(I,R,E,O)');
[~,id] = lastwarn;
assert(strcmp(id,'dceSEBound:TooSmall') && plain.diagnostics.SEBound.NBelow > 0,'No warning about standard errors that are too small with 512 ordinary draws.');
assert(abs(plain.diagnostics.SEBound.Ratio(1)-plain.std(1)/(abs(plain.bhat(4))/sqrt(100))) < 1e-10);

E.ImportanceSampling = 1; E.Display = 1; E.OutputFilePrefix = 'hmxl_is_test';
[text,both] = evalc('HMXL(I,R,E,O)');
is = both.IS;
if ~is.success, error('The second stage failed: %s',is.message); end
assert(max(abs(both.bhat-plain.bhat)) < 1e-8 && max(abs(both.std-plain.std)) < 1e-7 && isequal(isnan(both.std),isnan(plain.std)),'The second stage changed the first one: estimates by up to %.2g, standard errors by up to %.2g.', ...
    max(abs(both.bhat-plain.bhat)),max(abs(both.std-plain.std)));
assert(is.diagnostics.SEBound.NBelow == 0,'Standard errors below their bound with importance sampling: %s.',strjoin(compose('%s %.2f',string(is.diagnostics.SEBound.Name(:)),is.diagnostics.SEBound.Ratio(:)),', '));
assert(contains(text,'HMXL_d IS') && contains(text,'Simulation error') && contains(text,'SE / smallest possible'));
assert(isfile(is.OutputFile) && ~strcmp(is.OutputFile,both.OutputFile) && contains(is.OutputFile,'IS_hmxl_is_test'));
assert(norm(sum(is.jacobian,1)'-is.g) < 1e-8*max(1,norm(is.g)) && abs(is.LL+sum(is.LLdetailed)) < 1e-8 && ~isfield(is,'INPUT'));
free = is.EstimOpt.BActive(:) == 1;
assert(norm(is.hess*is.ihess(free,free)-eye(nnz(free)),'inf') < 1e-6,'The covariance matrix is not the inverse of the Hessian: %.2g.',norm(is.hess*is.ihess(free,free)-eye(nnz(free)),'inf'));
assert(all(is.NDraws >= 512) && min(is.ESS) > 5,'Draws of a respondent: at least %d, effective at least %.1f.',min(is.NDraws),min(is.ESS));
assert(max(is.SimulationSE(free)./is.std(free)) < .3,'Simulation error of up to %.2f standard errors.',max(is.SimulationSE(free)./is.std(free)));
sheet = readcell(is.OutputFile,'Sheet','Results');
assert(any(cellfun(@(x) isnumeric(x) && isscalar(x) && abs(x-is.std(1)) < 1e-9,sheet(:))),'The results file does not hold the standard errors of the second stage.');

% exact likelihood: a grid of values of the two random coefficients and of the disturbance of the latent variable. The values
% stay as they are when the parameters change, so that the derivatives do not depend on where the grid cuts the choice probabilities.
% For the constant coefficient (parameter 2) this grid is still coarse, because the limits between the choices of a respondent with a
% large scale fall between its points: a finer grid moves its maximum by 0.3 standard errors and its standard error by 10% or more.
b = is.bhat; spread = [hypot(b(4),b(7)),1,hypot(b(6),b(9))];
x = {b(1)+spread(1)*linspace(-5,5,61),0,b(3)+spread(3)*linspace(-5,5,31),linspace(-4.5,4.5,13)};
[x{:}] = ndgrid(x{:}); nodes = cell2mat(cellfun(@(z) z(:)',x','UniformOutput',false));
near = ((nodes(1,:)-b(1))/spread(1)).^2+((nodes(3,:)-b(3))/spread(3)).^2+nodes(4,:).^2 < 28; nodes = nodes(:,near);
logWeight = log(spread(1)/6)+log(spread(3)/3)+log(.75)-1.5*log(2*pi);
args = {both.INPUT.YY,both.INPUT.XXa,both.INPUT.Xm,both.INPUT.Xs,both.INPUT.Xstr,both.INPUT.Xmea,both.INPUT.Xmea_exp,evalDraws(both),both.EstimOpt,is.bhat};
[LL,g,H] = exact(args,is.bhat,nodes,logWeight,free);
se = sqrt(diag(inv(H(free,free))));
assert(abs(LL-is.LL) < .5,'Log-likelihood %.3f with importance sampling, %.3f exactly.',is.LL,LL);
distance = abs(H(free,free)\g(free))./se; noise = is.SimulationSE(free)./is.std(free);
fprintf('distance from the exact maximum in standard errors, and the simulation error reported:\n%s\n%s\n',sprintf('%6.3f',distance),sprintf('%6.3f',noise));
constant = find(free) == 2; assert(all(distance < .2+4*noise+.3*constant),'The exact maximum is up to %.2f standard errors from the estimates with importance sampling, more than their simulation error.',max(distance));
ratio = is.std(free)./se; fprintf('standard errors relative to the exact ones:\n%s\n',sprintf('%6.3f',ratio));
assert(all(ratio > .9-.15*constant & ratio < 1.1+.15*constant),'Standard errors between %.2f and %.2f of the exact ones.',min(ratio),max(ratio));
fprintf('HMXL_IS_EXACT_PASS LL %.3f (exact %.3f), distance %.3f SE, SE ratio %.3f to %.3f; ordinary draws: SE of the first mean %.3f of the exact one\n',is.LL,LL,max(distance),min(ratio),max(ratio),plain.std(1)/se(1));

E.Display = 0; Iw = I; Iw.W = 2*I.W;
[~,double_] = evalc('HMXL(Iw,R,E,O)');
ratio = double_.IS.std(free)*sqrt(2)./is.std(free); shift = abs(double_.IS.bhat(free)-is.bhat(free))./is.std(free);
fprintf('weights 2: LL %.3f instead of %.3f, standard errors times %.3f to %.3f, estimates moved by up to %.2f standard errors\n',double_.IS.LL,2*is.LL,min(ratio)/sqrt(2),max(ratio)/sqrt(2),max(shift));
assert(abs(double_.IS.LL-2*is.LL) < 1.5 && min(ratio) > .85 && max(ratio) < 1.15 && max(shift) < .5,'Weights 2 are not twice the information.');

[Ic,Ec] = data(1);
[~,Ic,Rc,Ec,Oc] = evalc('DataCleanDCE(Ic,Ec)');
Ec.WTP_space = 1; Ec.Dist = [0 -1 1]; Ec.FullCov = 1; Ec.ImportanceSampling = 1; Oc.Display = 'off'; Oc.OutputFcn = [];
Rc.HMXL.b0 = [-1;.8;1;3;0;-1.4;0;0;.4;-.8;0;0;.5;.8;-.6;log(1.3);.3;.7;log(.7);.2;.6;log(.8)];
[~,c] = evalc('HMXL(Ic,Rc,Ec,Oc)');
if ~c.IS.success, error('Correlated coefficients: %s',c.IS.message); end
fprintf('correlated coefficients: LL %.3f, with other draws %.3f, %d rounds, last random part %.3f (SE %.3f)\n',c.IS.LL,c.IS.LLnew,numel(c.IS.Rounds),c.IS.bhat(9),c.IS.std(9));
assert(c.IS.LL-c.IS.LLnew < 3 && c.IS.Settled && all(isfinite(c.IS.std(c.IS.EstimOpt.BActive(:) == 1))),'Correlated coefficients: the estimates fit the draws, or have no standard errors.');
mine = [1 3 4 6 9]; Ec.BActive = double(ismember(1:numel(c.IS.bhat),mine)); Rc.HMXL.b0 = c.IS.bhat; [~,e] = evalc('HMXL(Ic,Rc,Ec,Oc)'); if ~e.IS.success, error('Held latent part: %s',e.IS.message); end
[~,at] = ismember(mine,find(c.IS.EstimOpt.BActive(:) == 1)); se = sqrt(diag(inv(c.IS.hess(at,at)))); ratio = e.IS.std(mine)./se; moved = abs(e.IS.bhat(mine)-c.IS.bhat(mine))./se;
fprintf('the same with everything held but the means and the covariance matrix: moved by up to %.2f SE, standard errors %.3f to %.3f of those from the Hessian of the whole model\n',max(moved),min(ratio),max(ratio));
assert(contains(e.IS.HessianMethod,'differences') && max(moved) < .3 && all(abs(ratio-1) < .1),'With a held latent part the Hessian is not that of the model.');

[If,Ef] = data(0,5);
[~,If,Rf,Ef,Of] = evalc('DataCleanDCE(If,Ef)');
Ef.WTP_space = 1; Ef.Dist = [0 0 1]; Ef.FullCov = 1; Ef.ImportanceSampling = 1; Ef.Display = 1; Ef.OutputDir = outDir; Of.Display = 'off'; Of.OutputFcn = [];
Rf.HMXL.b0 = [-1;.8;1;3;0;0;.1;0;1.5;-.8;0;0;.5;.8;-.6;log(1.3);.3;.7;log(.7);.2;.6;log(.8)];
[text,c] = evalc('HMXL(If,Rf,Ef,Of)');
if ~c.IS.success, error('A coefficient that does not vary: %s',c.IS.message); end
fprintf('a coefficient that does not vary: factor%s, standard errors%s\n   standard deviations%s, standard errors%s\n',sprintf(' %.3f',c.IS.bhat(4:9)),sprintf(' %.3f',c.IS.std(4:9)),sprintf(' %.3f',c.IS.DetailsV(:,1)),sprintf(' %.3f',c.IS.DetailsV(:,3)));
fprintf('   %d weak directions: curvatures%s, Settled %d; estimates%s, standard errors%s\n',numel(c.IS.Weak.Curvature),sprintf(' %.2g',c.IS.Weak.Curvature),c.IS.Settled,sprintf(' %.2f',c.IS.bhat),sprintf(' %.2f',c.IS.std));
others = c.IS.EstimOpt.BActive(:) == 1; others(5:9) = false; % without the elements of the second and third coefficient
assert(c.IS.Settled && c.IS.DetailsV(2,1) < .3 && contains(text,'Weakly determined') == ~isempty(c.IS.Weak.Curvature) && all(isfinite(c.IS.DetailsV([1 3],3))) && all(isfinite(c.IS.std(others))), ...
    'A coefficient that does not vary: the estimates do not settle, or other parameters have no standard errors.');

[Iz,Ez] = data(0,3,2);
[~,Iz,Rz,Ez,Oz] = evalc('DataCleanDCE(Iz,Ez)');
Ez.WTP_space = 1; Ez.Dist = [0 0 0 1]; Ez.ImportanceSampling = 1; Ez.Display = 1; Ez.OutputDir = outDir; Oz.Display = 'off'; Oz.OutputFcn = [];
Rz.HMXL_d.b0 = [-1;.8;.5;1;3;.1;.1;1.5;-.8;0;0;0;.5;.8;-.6;log(1.3);.3;.7;log(.7);.2;.6;log(.8)];
[text,z] = evalc('HMXL(Iz,Rz,Ez,Oz)');
Ez.Dist = [0 -1 -1 1]; Rz.HMXL_d.b0([6 7]) = 0;
[~,c] = evalc('HMXL(Iz,Rz,Ez,Oz)');
if ~z.IS.success || ~c.IS.success, error('Standard deviations of zero: %s%s',z.IS.message,c.IS.message); end
free = c.IS.EstimOpt.BActive(:) == 1; shift = abs(z.IS.bhat(free)-c.IS.bhat(free))./c.IS.std(free); ratio = z.IS.std(free)./c.IS.std(free);
fprintf('standard deviations of zero: %.3f and %.3f (SE %.3f, %.3f); the others against constant coefficients: LL %.3f and %.3f, moved by up to %.2f standard errors, SE ratio %.3f to %.3f; %.0f and %.0f draws\n', ...
    z.IS.bhat([6 7]),z.IS.std([6 7]),z.IS.LL,c.IS.LL,max(shift),min(ratio),max(ratio),mean(z.IS.NDraws),mean(c.IS.NDraws));
assert(z.IS.Settled && c.IS.Settled && contains(text,'Random part at zero') && all(isnan(z.IS.std([6 7]))) && all(isfinite(z.IS.std(free))),'Standard deviations of zero: the estimates do not settle, or parameters have no standard errors.');
assert(abs(z.IS.LL-c.IS.LL) < 2 && max(shift) < .5 && min(ratio) > .85 && max(ratio) < 1.2,'Standard deviations of zero: the other results are not those of constant coefficients.');

expect(I,R,setfield(E,'ImportanceSampling','fixed'),O); %#ok<SFLD>
expect(I,R,setfield(E,'ISNRep',1001),O); %#ok<SFLD>
expect(I,R,setfield(E,'HybridFitOnly',1),O); %#ok<SFLD>
R.HMXL_e.b0 = [R.HMXL_d.b0(1:3);3;0;0;0;0;0;0;1.5;0;R.HMXL_d.b0(7:end)];
expect(I,R,setfield(E,'FullCov',2),O); %#ok<SFLD>
expect(I,R,setfield(E,'Dist',[2 -1 1]),O); %#ok<SFLD>
fprintf('ALL_HMXL_IS_TESTS_PASS\n');
end

function expect(I,R,E,O)
id = '';
try, evalc('HMXL(I,R,E,O)'); catch ME, id = ME.identifier; end
assert(strcmp(id,'HMXL:ISSpecification'),'Expected the error HMXL:ISSpecification, got "%s".',id);
end

function kernel
% p0: the parameters of the draws, p1: others
worst = [0 0 0];
for form = 1:3, for cov = 0:1, for wtp = 0:2, for means = 0:2, for scaleLV = 0:1
    L = 1+(form < 3); D = 2*(form == 1); % latent variables, and variables that explain them: also none (and no covariates of the scale)
    C = hybrid_fixture('HMXL',wtp,cov,means,2*(form == 1),2,scaleLV,[L 2 4 8 D]);
    d = hybrid_prepare('HMXL',C.Args); b0 = C.Args{end}(:); n = numel(b0); rng(100*cov+10*wtp+means); b1 = b0.*(.9+.2*rand(n,1))+.05*(rand(n,1)-.5);
    p0 = hybrid_parameters(d,b0); p1 = hybrid_parameters(d,b1); K = 3; N = 4; R = 8; e = d.E; eta = e(1:K,:,:); noise = e(K+1:end,:,:);
    q = struct('R',R,'owner',(1:N)','p0',p0,'F',eta,'w',ones(K,1,N),'Z',noise,'lw',.5*sum(e.^2,1),'cL',false(L,1,N));
    [f1,g1] = hybrid_block(d,p1,1:N,true); [f,g] = hybrid_is_block(d,p1,q,1:N,true);
    worst(1) = max([worst(1);abs(f-f1);abs(g(:)-g1(:))]);
    % coefficients that follow their levels partly, latent variables kept or not
    q.w = rand(K,1,N); q.w(1,1,1) = 0; q.w(2,1,2) = 1; q.cL = rand(L,1,N) > .5;
    z0 = (pagemtimes(p0.bstr',reshape(d.Xstr',[],1,N))+noise-p0.mean)./p0.s; q.Z = q.cL.*z0+~q.cL.*noise; q.lw = .5*sum(e.^2,1)-sum(q.cL.*log(p0.s),1);
    % the same draws written out at the other parameters: variates, and the change of the density
    index = pagemtimes(p1.bstr',reshape(d.Xstr',[],1,N))-p1.mean; z1 = q.cL.*z0+~q.cL.*(index+noise)./p1.s; new = zeros(K,R,N); change = sum(q.cL.*log(p1.s./p0.s),1);
    for k = 1:K
        m0 = p0.mu(k)+pagemtimes(p0.bl(k,:),z0)+pagemtimes(p0.V(k,1:k-1),eta(1:k-1,:,:)); m1 = p1.mu(k)+pagemtimes(p1.bl(k,:),z1)+pagemtimes(p1.V(k,1:k-1),new(1:k-1,:,:));
        if means == 1, m0 = m0+pagemtimes(p0.bm(k,:),d.M); m1 = m1+pagemtimes(p1.bm(k,:),d.M); end
        w = q.w(k,1,:); ratio = p1.V(k,k)/p0.V(k,k);
        new(k,:,:) = (m0+w.*(m1-m0)+ratio.^w*p0.V(k,k).*eta(k,:,:)-m1)/p1.V(k,k); change = change-(1-w)*log(ratio);
    end
    same = struct('R',R,'owner',(1:N)','p0',p1,'F',new,'w',ones(K,1,N),'Z',p1.s.*z1-index,'lw',.5*sum(e.^2,1)+change,'cL',false(L,1,N));
    [f,g] = hybrid_is_block(d,p1,q,1:N,true);
    worst(2) = max([worst(2);abs(f-hybrid_is_block(d,p1,same,1:N,false))]);
    numeric = zeros(N,n);
    for j = 1:n
        h = zeros(n,1); h(j) = 1e-5;
        numeric(:,j) = (hybrid_is_block(d,hybrid_parameters(d,b1+h),q,1:N,false)-hybrid_is_block(d,hybrid_parameters(d,b1-h),q,1:N,false))/2e-5;
    end
    worst(3) = max(worst(3),max(abs(g-numeric),[],'all'));
    % other coefficients and the latent variables follow the levels of the coefficients, too: all of them when they are independent, else
    % those of a constant one (2). The value of coefficient 2, with a random part close to zero or none, stays the one it has
    lead = 2; others = [1 3]; held = false(n,1); if cov == 1, [row,column] = find(tril(true(K))); held(K+find(row == lead | column == lead)) = true; end
    b0(held) = 0; b1(held) = 0; p0 = hybrid_parameters(d,b0); p1 = hybrid_parameters(d,b1); q.p0 = p0; q.lead = (1:K)' == lead; q.w(lead,1,:) = 1; q.mid = randn(L,1,N);
    q.follow = zeros(K+L,K,N); q.follow(others,lead,:) = randn(2,1,N); q.follow(K+(1:L),lead,:) = randn(L,1,N); if cov == 0, q.follow(1,3,:) = randn(1,1,N); q.follow(3,1,:) = randn(1,1,N); q.follow(K+(1:L),others,:) = randn(L,2,N); end
    z0 = (pagemtimes(p0.bstr',reshape(d.Xstr',[],1,N))+noise-p0.mean)./p0.s; q.Z = q.cL.*z0+~q.cL.*noise; q.lw = .5*sum(e.^2,1)-sum(q.cL.*log(p0.s),1);
    m0 = 0; m1 = 0; if means == 1, m0 = pagemtimes(p0.bm,d.M); m1 = pagemtimes(p1.bm,d.M); end, own = q.lead.*diag(p1.V(:,1:K)).*eta;
    index = pagemtimes(p1.bstr',reshape(d.Xstr',[],1,N))-p1.mean; z1 = q.cL.*z0+~q.cL.*(index+noise)./p1.s+pagemtimes(q.follow(K+1:end,:,:),p1.mu-p0.mu+pagemtimes(p1.bl-p0.bl,q.mid)+m1-m0+own);
    l0 = p0.mu+pagemtimes(p0.bl,z0)+m0; l1 = p1.mu+pagemtimes(p1.bl,z1)+m1; extra = pagemtimes(q.follow(1:K,:,:),l1-l0+own); new = eta; change = sum(q.cL.*log(p1.s./p0.s),1);
    for k = others
        before = l0(k,:,:)+pagemtimes(p0.V(k,1:k-1),eta(1:k-1,:,:)); after = l1(k,:,:)+pagemtimes(p1.V(k,1:k-1),new(1:k-1,:,:)); w = q.w(k,1,:); ratio = p1.V(k,k)/p0.V(k,k);
        new(k,:,:) = (before+w.*(after-before)+ratio.^w*p0.V(k,k).*eta(k,:,:)+extra(k,:,:)-after)/p1.V(k,k); change = change-(1-w)*log(ratio);
    end
    same = struct('R',R,'owner',(1:N)','p0',p1,'F',new,'w',ones(K,1,N),'Z',p1.s.*z1-index,'lw',.5*sum(e.^2,1)+change,'cL',false(L,1,N));
    [f,g] = hybrid_is_block(d,p1,q,1:N,true);
    worst(2) = max([worst(2);abs(f-hybrid_is_block(d,p1,same,1:N,false))]);
    for j = find(~held)'
        h = zeros(n,1); h(j) = 1e-5;
        numeric(:,j) = (hybrid_is_block(d,hybrid_parameters(d,b1+h),q,1:N,false)-hybrid_is_block(d,hybrid_parameters(d,b1-h),q,1:N,false))/2e-5;
    end
    worst(3) = max(worst(3),max(abs(g(:,~held)-numeric(:,~held)),[],'all'));
end, end, end, end, end
assert(worst(1) < 1e-11 && worst(2) < 1e-11 && worst(3) < 1e-6,'Likelihood with draws of one''s own: %.2g, %.2g, %.2g.',worst);
fprintf('HMXL_IS_KERNEL_PASS %.1g %.1g %.1g\n',worst);
end

function weakDirections
% Information on the means, on the covariance matrix and on two other parameters; the factor follows from the covariance matrix.
rng(3); K = 3; A = randn(200,K+6+2); W = A'*A; b = [-1;.8;1;2;-.3;.8;0;.9;1.1;.4;-.2]; free = true(11,1);
for small = [0 .001 .4]
    b(7) = small; J = numericJacobian(@(x) moments(x,K),b); H = J'*W*J; [raised,weak] = hybrid_weak_directions(b,H,free,true(K,1));
    if small > .1, assert(isempty(weak.Curvature) && isequal(raised,H),'A direction that the data determine was taken for a weak one.'); continue, end
    turn = zeros(11,1); turn([8 9]) = [-b(9);b(8)]; % the second coefficient is a multiple of the first: the columns 2 and 3 can be turned
    inside = weak.Directions*(weak.Directions\turn); assert(numel(weak.Curvature) <= 2 && norm(inside-turn) < .02*norm(turn),'The weak direction was not found.');
    C = inv(raised); keep = [1:7 9:11]; D = zeros(11); D(keep,keep) = inv(H(keep,keep)); % the same with one of the elements held
    S = numericJacobian(@(x) [x(1:3);sqrt(sum(factor(x,K).^2,2));x(10:11)],b); ratio = sqrt(diag(S*C*S')./diag(S*D*S'));
    assert(max(abs(ratio-1)) < .1,'Standard errors that depend on elements that are not determined: ratio %.4f to %.4f.',min(ratio),max(ratio));
end
J(10,[10 11]) = [1 1]; J(11,[10 11]) = [1e-3 -1e-3]; H = J'*W*J; % two other parameters of which the data give little more than the sum
[raised,weak] = hybrid_weak_directions(b,H,free,true(K,1)); scaled = H./sqrt(diag(H)*diag(H)'); assert(min(eig((scaled+scaled')/2)) < .01);
assert(isempty(weak.Curvature) && isequal(raised,H),'A weak direction outside the covariance matrix must be left to the check of the Hessian.');
H(8,8) = H(8,8)-500; [raised,weak] = hybrid_weak_directions(b,H,free,true(K,1)); assert(isempty(weak.Curvature) && isequal(raised,H),'A point that is no maximum was taken for a weak direction.');
held = free; held(7) = false; b(7) = .001; J = numericJacobian(@(x) moments(x,K),b); H = J'*W*J; H(7,:) = 0; H(:,7) = 0; [raised,weak] = hybrid_weak_directions(b,H,held,true(K,1)); [~,bad] = chol(raised(held,held));
assert(bad == 0 && ~any(raised(7,:)) && ~any(weak.Directions(7,:)),'A held element of the factor must play no part.');
b = [0;0;1;0;1]; H = diag([20 10 5 -.1 3]); [raised,weak] = hybrid_weak_directions(b,H,true(5,1),true(2,1)); % next to no curvature in the covariance: the other elements stay as they are
assert(isscalar(weak.Curvature) && abs(weak.Curvature+.055) < 1e-9 && norm(raised([1:3 5],:)-H([1:3 5],:)) < 1e-12 && norm(weak.Directions([1:3 5])) < 1e-12,'A direction with next to no curvature: the other parameters must not change.');
H(4,4) = -.4; [raised,weak] = hybrid_weak_directions(b,H,true(5,1),true(2,1)); assert(isempty(weak.Curvature) && isequal(raised,H),'A curvature below zero that the simulation error does not explain was raised.');
[raised,weak] = hybrid_weak_directions(b,H,true(5,1),true(2,1),{},[],true); [~,bad] = chol(raised); assert(isscalar(weak.Curvature) && weak.Curvature < 0 && ~bad && isequal(raised(1:2,1:2),H(1:2,1:2)),'A direction in which the likelihood hardly changes does not count as undetermined when its curvature is below zero.');
fprintf('HMXL_IS_WEAK_PASS\n');
end

function flatDirections
% The same for a Hessian from differences of the scores: turns of the covariance factor that leave the matrix as it is are found and taken apart.
rng(3); K = 3; A = randn(200,K+6+2); W = A'*A; b = [-1;.8;1;2;-.3;.8;0;.9;1.1;.4;-.2]; all_ = true(11,1); random = true(K,1); none = zeros(11);
for small = [0 .001 .4]
    b(7) = small; J = numericJacobian(@(x) moments(x,K),b); H = J'*W*J;
    if small > .1, [apart,weak] = hybrid_flat_directions(b,H,all_,random,{},H,none); assert(isempty(weak.Curvature) && isequal(apart,H),'A direction with curvature was taken for a flat one.'); continue, end
    turn = zeros(11,1); turn([8 9]) = [-b(9);b(8)]; S = numericJacobian(@(x) [x(1:3);sqrt(sum(factor(x,K).^2,2));x(10:11)],b); % turns columns 2 and 3
    for held = [0 7] % the small random part itself may be held
        free = all_; free(held(held > 0)) = false; keep = setdiff(1:11,[held 8]); D = zeros(11); D(keep,keep) = inv(H(keep,keep)); % the same with one of the two elements held
        in = 3+find(free(4:9)); T = hybrid_relative_factor([b(4) 0 0;b(5) b(7) 0;b(6) b(8) b(9)],free(4:9)); x = T\turn(in); angle = zeros(11,1); angle(in) = T'\x/(x'*x); % how the angle depends on the elements
        for noise = {none,5*(angle*angle')} % in the second case the simulation seems to determine the angle
            X = H+noise{1}; X(~free,:) = 0; X(:,~free) = 0; [apart,weak,errors] = hybrid_flat_directions(b,X,free,random,noise,X,noise{1}); C = zeros(11); C(free,free) = inv(apart(free,free)); ratio = sqrt(diag(S*C*S')./diag(S*D*S'));
            assert(isscalar(weak.Curvature) && abs(weak.Directions'*turn) > .999*norm(weak.Directions)*norm(turn) && ~any(apart(~free,:),'all'),'The flat direction was not found.');
            assert(norm(errors{1}) <= .05*norm(noise{1}),'The simulation error of the angle must not count: %.3g of %.3g is left.',norm(errors{1}),norm(noise{1}));
            assert(max(abs(ratio-1)) < .01,'Standard errors that depend on elements that are not determined: ratio %.4f to %.4f.',min(ratio),max(ratio));
        end
    end
end
[~,weak] = hybrid_flat_directions(b,H,all_,false(K,1),{},H,none); assert(isempty(weak.Curvature));
fprintf('HMXL_IS_FLAT_PASS\n');
end

function G = factor(x,K)
G = zeros(K); G(tril(true(K))) = x(K+(1:K*(K+1)/2));
end

function m = moments(x,K)
G = factor(x,K); C = G*G'; m = [x(1:K);C(tril(true(K)));x(K+K*(K+1)/2+1:end)];
end

function J = numericJacobian(fun,x)
J = zeros(numel(fun(x)),numel(x));
for j = 1:numel(x), h = zeros(size(x)); h(j) = 1e-5; J(:,j) = (fun(x+h)-fun(x-h))/2e-5; end
end

function [LL,g,H] = exact(args,b,nodes,logWeight,free)
d = hybrid_prepare('HMXL',args); d.E = zeros(4,1); N = d.opt.NP; W = ones(N,1); kept = d.opt.Dist(:) ~= -1;
p0 = hybrid_parameters(d,b); t0 = abs(diag(p0.V)); t0(~kept) = 1; index0 = pagemtimes(p0.bstr',reshape(d.Xstr',[],1,N))-p0.mean; % the values stay (w = 0), written with their variates at b
[f,G] = value(b); LL = -sum(W.*f); g = sum(G,1)'; H = zeros(numel(b));
for j = find(free)'
    e = zeros(numel(b),1); e(j) = 1e-4;
    [~,g1] = value(b+e); [~,g2] = value(b-e); H(:,j) = sum(g1-g2,1)'/2e-4;
end
H = (H+H')/2;
    function [f,g] = value(b)
        p = hybrid_parameters(d,b); part = 4096; m = ceil(size(nodes,2)/part); fk = zeros(N,m); gk = zeros(N,numel(b),m);
        for k = 1:m
            x = nodes(:,(k-1)*part+1:min(k*part,end)); r = size(x,2);
            q = struct('R',r,'owner',(1:N)','p0',p0,'F',kept.*(x(1:3,:)-p0.mu-pagemtimes(p0.bl,(index0+x(4,:))./p0.s))./t0,'w',repmat(double(~kept),1,1,N),'Z',repmat(x(4,:),1,1,N),'lw',repmat(logWeight-sum(log(t0(kept)))+log(r),1,r,N),'cL',false(1,1,N));
            [fk(:,k),gk(:,:,k)] = hybrid_is_block(d,p,q,1:N,true);
        end
        low = min(fk,[],2); w = exp(low-fk); total = sum(w,2); f = low-log(total);
        g = sum(gk.*reshape(w./total,N,1,m),3,'omitnan');
    end
end

function err = evalDraws(r)
% the moments with which the latent variable is normalised are those of the draws of the first stage
E = r.EstimOpt; stream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(stream)); %#ok<NASGU>
rng(E.Seed1); err = norminv(dceQuasiDraws(E,E.NVarA+E.NLatent))'; err(E.Dist == -1,:) = 0;
end

function [INPUT,E] = data(dependent,seed,attributes)
% attributes: number of attributes with the same value for everybody
if nargin < 2, seed = 1; end, if nargin < 3, attributes = 1; end
rs = RandStream('mt19937ar','Seed',seed); N = 100; T = 8; A = 3; K = 2+attributes; rows = A*T; if attributes > 1, N = 150; end
Xstr = randn(rs,N,1); z = ((Xstr-mean(Xstr))/std(Xstr)*.5+randn(rs,N,1))/sqrt(1.25);
e = randn(rs,K,N); if dependent, e(3,:) = -e(1,:); end
same = [.8;.5;.3]; same = same(1:attributes); none = zeros(attributes,1);
B = [-1;same;1]+[-.8;none;0]*z'+[3;none;1.5].*e; X = zeros(rows,K,N); Y = zeros(rows,N); costs = [.25 .5 1 1.5 2 3];
for n = 1:N
    for t = 1:T
        r = (t-1)*A+(1:A); x = zeros(A,K); x(1,1) = 1; x(2:3,2:K-1) = randi(rs,[0 2],2,attributes)/2; x(2:3,K) = -costs(randi(rs,6,2,1))';
        u = exp(B(K,n))*(x*[B(1:K-1,n);1])-log(-log(rand(rs,A,1))); [~,j] = max(u); Y(r(j),n) = 1; X(r,:,n) = x;
    end
end
mea = [1+sum(.8*z+randn(rs,N,1) > [-.6 .7],2),.3+.7*z+.7*randn(rs,N,1),.2+.6*z+.8*randn(rs,N,1)];
INPUT = struct('Y',Y(:),'Xa',reshape(permute(X,[1 3 2]),rows*N,K),'Xstr',repelem(Xstr,rows,1),'Xmea',repelem(mea,rows,1));
E = struct('NP',N,'NCT',T,'NAlt',A,'NLatent',1,'MeaSpecMatrix',[2 0 0],'MeaMatrix',[1 1 1],'NRep',512,'Display',0,'SaveTxtOutput',0,...
    'CheckSeparation',0,'GPU','cpu','ProjectName','hmxl_is','WTP_space',1,'Dist',[0 -ones(1,attributes) 1],'FullCov',0,'LVMatrix',[1;none;0]);
end

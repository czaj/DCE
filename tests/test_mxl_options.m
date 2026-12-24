function test_mxl_options(parts)
% Options of MXL on small simulated data (CPU), against finite differences, the delta method or
% the same model estimated in another way.
% 'hessian'     the analytical Hessian (HessEstFix = 4, ApproxHess = 0) equals the differences of
%               the gradient with FullCov 0 and 1, and parameters with BActive = 0 stay with
%               trust-region and this Hessian. Before, FullCov = 0 had the derivatives of another
%               model (mean + sd^2*draw): SE of the standard deviations divided by 2*sd.
if nargin < 1, parts = {'hessian'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts), feval(['part_' p{1}]); end
end

function part_hessian()
D = choices(1,80);
for full = 0:1
    b = [.9;.7;-.4;1.2;.3;.6]; if full, b = [.9;.7;-.4;1.2;.2;-.1;.3;.15;.6]; end
    F = struct('Dist',[0 0 0],'FullCov',full,'MaxIter',0); F.HessEstFix = 5; a = estimate(D,F,b); F.HessEstFix = 4; c = estimate(D,F,b); F.ApproxHess = 0; d = estimate(D,F,b);
    gap = [max(abs(c.hess-a.hess),[],'all')/max(abs(a.hess),[],'all'),max(abs(d.g-a.g))/max(abs(a.g))];
    assert(gap(1) < 1e-6 && gap(2) < 1e-10,'FullCov %d: analytical Hessian differs from the differences of the gradient by %.2g, gradient with ApproxHess = 0 by %.2g.',full,gap(1),gap(2));
    F = struct('Dist',[0 0 0],'FullCov',full,'ApproxHess',0,'Algorithm','trust-region','Hessian','user-supplied'); F.BActive = ones(1,numel(b)); F.BActive(end) = 0;
    r = estimate(D,F,b);
    assert(r.bhat(end) == b(end) && r.exitf > 0,'FullCov %d, trust-region with the analytical Hessian: the parameter held at %.4f moved to %.4f.',full,b(end),r.bhat(end));
    fprintf('MXL_ANALYTICAL_HESSIAN_PASS FullCov %d: Hessian %.1e, gradient %.1e\n',full,gap);
end
end

function D = choices(seed,N)
% Two normal and one lognormal coefficient (of minus the cost); 6 choice tasks, 3 alternatives.
s = RandStream('mt19937ar','Seed',seed); D.Xa = [randn(s,18*N,2),-randi(s,4,18*N,1)/2]; a = [.9 .7 -.4]+[.8 .6 .5].*randn(s,N,3); a(:,3) = exp(a(:,3));
v = reshape(sum(D.Xa.*a(repelem((1:N)',18),:),2),3,[]); [~,k] = max(v-log(-log(rand(s,3,6*N))),[],1); Y = zeros(3,6*N); Y(sub2ind(size(Y),k,1:6*N)) = 1; D.Y = Y(:);
end

function [r,text,R] = estimate(I,F,start)
% DataCleanDCE, MNL and MXL, quietly. F: fields of EstimOpt, and Algorithm, Hessian and MaxIter of the
% optimizer. start: starting values, a structure of earlier results, or [] to call MXL without any.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
E = struct('NP',numel(I.Y)/18,'NCT',6,'NAlt',3,'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName','mxl_options','CheckSeparation',0,'NRep',50,'GPU','cpu'); %#ok<NASGU>
if isfield(F,'Draws'), E.Draws = F.Draws; end, if isfield(F,'ConstVarActive') && F.ConstVarActive == 1, E.ConstVarActive = 1; end
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); O.Display = 'off'; M = E; M.ConstVarActive = 0; P = optimoptions('fminunc','Algorithm','quasi-newton','Display','off'); P.GradObj = 'on'; %#ok<NASGU>
backup = []; if isfield(F,'B_backup'), backup = F.B_backup; F = rmfield(F,'B_backup'); end
for f = fieldnames(F)'
    if any(strcmp(f{1},{'Algorithm','Hessian','HessianApproximation','MaxIter'})), O.(f{1}) = F.(f{1}); else, E.(f{1}) = F.(f{1}); end
    if any(strcmp(f{1},{'NLTVariables','NLTType','WTP_space','WTP_matrix'})), M.(f{1}) = F.(f{1}); end
end
if nargin < 3 || isnumeric(start) && ~isempty(start), B_backup = []; [~,R.MNL] = evalc('MNL(I,R,M,P)'); end
if nargin > 2 && (isstruct(start) || isempty(start)), R = start; elseif nargin > 2, name = 'MXL_d'; if isfield(F,'FullCov') && F.FullCov, name = 'MXL'; end, R.(name).b0 = start; end
B_backup = backup; if isfield(E,'Arguments'), E = rmfield(E,'Arguments'); [text,r] = evalc('MXL(I,E,O)'); else, [text,r] = evalc('MXL(I,R,E,O)'); end
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

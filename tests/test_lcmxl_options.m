function test_lcmxl_options(parts)
% LCMXL: options that stopped the model, were ignored or gave another model than the one
% asked for (synthetic data, a few seconds each part).
% 'constvaractive'  EstimOpt.ConstVarActive = 1 (fmincon with equality constraints): LCMXL
%          stopped before the estimation (the fmincon options have no HessUpdate property),
%          and the constraints held the parameters with BActive = 0 at zero instead of their
%          starting values. The result equals the one of fminunc with the same BActive.
if nargin < 1, parts = {'constvaractive'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Equality constraints (fmincon)
function part_constvaractive()
[I,E,b] = choices(); b(1) = .9; active = ones(1,numel(b)); active(1) = 0;
[J,R,F,O] = prepare(I,E); F.BActive = active;
held = estimate(b,J,R,F,O,[]);
E.ConstVarActive = 1; [J,R1,F,O] = prepare(I,E); R1.MNL = R.MNL; F.BActive = active;
assert(isa(O,'optim.options.Fmincon'),'DataCleanDCE should return fmincon options for ConstVarActive = 1.');
r = estimate(held.bhat,J,R1,F,O,[]); % from the solution of fminunc: the two optimizers need not reach the same local maximum
assert(abs(r.bhat(1)-b(1)) < 1e-8 && isnan(r.std(1)),'LCMXL, ConstVarActive = 1: the held parameter is %.6f, its starting value %.6f.',r.bhat(1),b(1));
assert(abs(r.LL-held.LL) < 1e-4 && max(abs(r.bhat-held.bhat)) < 1e-2,'LCMXL, ConstVarActive = 1: LL %.6f, with fminunc and the same BActive %.6f; estimates differ by %.2g.',r.LL,held.LL,max(abs(r.bhat-held.bhat)));
assert(all(isfinite(r.std(2:end))) && r.stats(9) == numel(b)-1,'LCMXL, ConstVarActive = 1: standard errors of the free parameters or the number of parameters.');
fprintf('LCMXL_CONSTVARACTIVE_PASS LL %.6f (fminunc %.6f), held parameter %.6f\n',r.LL,held.LL,r.bhat(1));
end

%% Helpers
function [I,E,b] = choices()
% Synthetic choices of two latent classes with three normally distributed coefficients in
% each (the third one, of minus the cost, is lognormal in the model). b is the parameter
% vector of the model without correlations: [means by class; st. deviations by class;
% class membership], used as starting values.
rng(6,'twister'); N = 100; T = 5; A = 3; K = 3;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; S = [.5 .4;.4 .5;.3 .3]; theta = .3; Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); a = B(:,c)+S(:,c).*randn(K,1); a(3) = B(3,c)*exp(S(3,c)*randn);
    u = reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K));
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',2,'WTP_space',0,'FullCov',0,'Dist',[0 0 1],'NRep',20,'Drawskeep',1);
M = B; M(3,:) = log(M(3,:));
b = [M(:);S(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lcmxl_options'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
if E.ConstVarActive == 0, [~,R.MNL] = evalc('MNL(I,R,E,O)'); end % with constraints MNL would ask for its own BActive
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LCMXL from the starting values b ([] = the model's own); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; name = 'LCMXL_d'; if E.FullCov == 1, name = 'LCMXL'; end
if ~isempty(b), R.(name).b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LCMXL(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

function test_lc_options(parts)
% LC: options that stopped the model, were ignored or were mixed up (synthetic data, seconds).
% 'start'  starting values from MNL with scale covariates (INPUT.Xs): the MNL estimates
%          [attributes; scale] were repeated by class, while LC takes the attributes of all
%          classes first and the scale parameters of all classes after them, so attribute
%          coefficients started from scale estimates and the other way round.
if nargin < 1, parts = {'start'}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
for p = cellstr(parts)
    feval(['part_' p{1}]);
end
end

%% Starting values from MNL with scale covariates
function part_start()
[I,E] = choices(1); K = 3; C = 2;
[I,R,E,O] = prepare(I,E);
mnl = R.MNL.bhat(:);
assert(all(mnl(1:K) > 0) && mnl(K+1) < 0,'The example needs positive attribute coefficients and a negative scale coefficient in MNL.');
rng(7,'twister'); r = estimate([],I,R,E,O,0);
start = r.b0_old(:); jitter = r.EstimOpt.jitter1;
attributes = reshape(start(1:K*C),K,C)./mnl(1:K); scale = start(K*C+(1:C))/mnl(K+1);
assert(all(attributes(:) >= 0 & attributes(:) <= jitter) && all(scale >= 0 & scale <= jitter),...
    'LC, starting values from MNL with Xs: start/MNL should lie in [0,%.1f]; attributes %s, scale %s.',jitter,mat2str(attributes,3),mat2str(scale',3));
fprintf('LC_START_SCALE_PASS start/MNL: attributes %s, scale %s\n',mat2str(attributes,3),mat2str(scale',3));
end

%% Helpers
function [I,E,b] = choices(S)
% Synthetic choices of two latent classes with three attributes and S respondent-specific
% scale covariates (0/1) that lower the scale in both classes. b is the full parameter
% vector [attributes by class; scale by class; class membership].
rng(5,'twister'); N = 100; T = 5; A = 3; K = 3; C = 2;
X = zeros(A,T,N,K); X(1:2,:,:,1) = randi([0 1],2,T,N); X(1:2,:,:,2) = randn(2,T,N); X(:,:,:,3) = -abs(randn(A,T,N));
B = [1.1 -.4;.7 .3;.6 1.3]; bs = repmat(-.8,S,C); theta = .3;
xs = double(rand(N,S) > .5); Y = zeros(A,T,N);
for n = 1:N
    c = 1+(rand > 1/(1+exp(-theta))); scale = 1; if S > 0, scale = exp(xs(n,:)*bs(:,c)); end
    u = reshape(reshape(X(:,:,n,:),A*T,K)*B(:,c)*scale,A,T)-log(-log(rand(A,T)));
    [~,j] = max(u,[],1); Y(:,:,n) = double((1:A)' == j);
end
I = struct('Y',Y(:),'Xa',reshape(X,[],K)); if S > 0, I.Xs = repelem(xs,A*T,1); end
E = struct('NP',N,'NCT',T,'NAlt',A,'NClass',C,'WTP_space',0);
b = [B(:);bs(:);theta];
end

function [I,R,E,O] = prepare(I,E)
E.Display = 0; E.SaveTxtOutput = 0; E.OutputDir = tempdir; E.ProjectName = 'test_lc_options'; %#ok<STRNU>
[~,I,R,E,O] = evalc('DataCleanDCE(I,E)');
O.Display = 'off'; E.HessEstFix = 1; E.RobustStd = 0;
[~,R.MNL] = evalc('MNL(I,R,E,O)');
end

function [r,text] = estimate(b,I,R,E,O,maxIter) %#ok<INUSL>
% LC from the starting values b ([] = the model's own, from MNL); maxIter = 0 evaluates at the start.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; if ~isempty(b), R.LC.b0 = b(:); end
if ~isempty(maxIter), O.MaxIter = maxIter; end %#ok<NASGU>
[text,r] = evalc('LC(I,R,E,O)'); r.bhat = r.bhat(:);
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

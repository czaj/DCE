function test_all_models_common(parts,models,complete)
% Rules that all models follow, checked for every model they apply to: MNL, MXL, GMXL, LML,
% GWMNL, LC, LCMXL, HLC, HMNL, HMXL, MIMIC, MDCEV and MMDCEV. Small simulated data, 10 draws, CPU.
%
%   test_all_models_common                     everything
%   test_all_models_common('held',{'LC','HLC'})   one part, two models
%   test_all_models_common([],[],true)         without the shortcuts (several minutes)
%
% To stay within about two minutes, MXL, GMXL, LCMXL, HLC, HMNL, HMXL, MIMIC and MMDCEV skip most options
% that need a numerical Hessian or many iterations (the same lines are in the other models);
% complete = true runs these as well.
%
% 'default'   Without a value of the user HessEstFix is 5, the observed Hessian from central differences at the solution:
%             of the analytical gradient, or of the log-likelihood in HLC and with NumGrad = 1 (GWMNL then takes 1).
% 'weights'   An observation with the weight 2 counts as two: the BHHH matrix of HessEstFix = 1 is the sum of
%             w*g*g', the middle of the robust covariance matrix that of w^2*g*g', with the scores g of a run
%             without weights. HessEstFix = 0 is changed where the optimizer gets the BHHH matrix with squared weights.
% 'backup'    The global B_backup: values of the user are starting values; those that an estimation has left
%             only for a second run of the same model on the same data, or with EstimOpt.UseBackup = 1. A run that stops
%             before its first iteration leaves nothing, and an auxiliary model (MXL, HMNL, HLC) is not the previous run.
% 'retained'  EstimOpt.HessEstFix = 0 takes the Hessian of the optimizer. Where the
%             optimizer has none of the likelihood - numerical gradient (NumGrad = 1), L-BFGS,
%             fmincon (ConstVarActive = 1), an OutputFcn that stops the search - the option is changed
%             to 5, or 3 without an analytical gradient, with a message (HLC repeats the differences
%             of fminunc instead when the search was stopped). The estimates stay as they are, and
%             the standard errors are those of second differences of the log-likelihood.
% 'linesearch' After a failed last line search (exit flag 5) fminunc can return the gradient of another trial point,
%             and a Hessian made with it (MXL/hessian_at_solution.m). A function in front of fminunc on the path does
%             so here in every model: the standard errors must still be those of HessEstFix = 5, with a message that
%             the option is changed (GWMNL calculates the Hessian of the location again). Not HLC, where fminunc
%             differences the likelihood itself.
% 'noeffect'  Parameters without effect on the likelihood (an attribute that is always 0) have no
%             standard error and leave those of the other parameters alone, with every HessEstFix:
%             also when they are exactly 0, where fminunc returns NaN, and when another parameter is
%             held at 0. GWMNL finds its bandwidth, too.
% 'held'      A parameter with BActive = 0 keeps its starting value with every algorithm and gradient.
% 'stream'    The caller's random stream is the global stream again after the call, the same object;
%             the models that seed their draws with Seed1 leave its state as it was.
% 'start'     A matrix in the global B_backup (GWMNL leaves one) is not taken for starting values, and
%             starting values that are not finite are an error with every RealMin.
% 'tools'     A version of Tools that is too old, without a function that a model needs after the estimation (dceSEBound),
%             stops the model before the estimation, with the error DCE:ToolsVersion.
% 'calls'     MODEL(INPUT,EstimOpt,OptimOpt), without earlier results and so without the constants-only
%             model, with string arrays for all names; tables and results file included.
%
% "Second differences": with C the covariance matrix and v any vector, the second derivative of minus the
% log-likelihood along C*v is v'*C*v if C is the inverse of the Hessian; checked for two v, with the
% log-likelihood that the model returns at the point.
known = {'MNL','MXL','GMXL','LML','GWMNL','LC','LCMXL','HLC','HMNL','HMXL','MIMIC','MDCEV','MMDCEV'};
if nargin < 1 || isempty(parts), parts = {'default','weights','backup','retained','linesearch','noeffect','held','stream','start','tools','calls'}; end
if nargin < 2 || isempty(models), models = known; end
if nargin < 3, complete = false; end
slow = {'MXL','GMXL','LCMXL','HLC','HMNL','HMXL','MIMIC','MMDCEV'};
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
failed = {};
for m = cellstr(models)
    S = setup(m{1}); S.short = ~complete && any(strcmp(m{1},slow));
    for p = cellstr(parts)
        timer = tic; problems = feval(['part_' p{1}],S);
        for i = 1:numel(problems), fprintf('  %s, %s: %s\n',m{1},p{1},problems{i}); end
        if isempty(problems), fprintf('%s_%s_PASS %.1f s\n',m{1},upper(p{1}),toc(timer)); else, fprintf('%s_%s_FAIL %.1f s\n',m{1},upper(p{1}),toc(timer)); end
        failed = [failed,strcat(m{1},[', ' p{1} ': '],problems)]; %#ok<AGROW>
    end
end
assert(isempty(failed),'%d common rule(s) broken: %s',numel(failed),strjoin(failed,' | '));
fprintf('test_all_models_common passed\n');
end

%% The default of HessEstFix
function problems = part_default(S)
problems = {}; V = {S};
if any(strcmp(S.name,{'GWMNL','MDCEV','MMDCEV'})), V{2} = S; V{2}.E = rmfield(S.E,'HessEstFix'); end % without the DataClean functions
for i = 1:numel(V)
    [r,text] = estimate(V{i},S.b,{},{}); problems = check(problems,'no HessEstFix given',S,r,1:S.n);
    if ~isfield(r,'error') && (r.EstimOpt.HessEstFix ~= 5 || contains(text,'EstimOpt.HessEstFix from')), problems{end+1} = sprintf('no HessEstFix given: %d used, 5 expected',r.EstimOpt.HessEstFix); end %#ok<AGROW>
end
if S.short, return, end
other = 5-4*strcmp(S.name,'GWMNL'); [r,text] = estimate(S,S.b,{'NumGrad',1},{}); problems = check(problems,'no HessEstFix given, NumGrad = 1',S,r,1:S.n);
if ~isfield(r,'error') && (r.EstimOpt.HessEstFix ~= other || contains(text,'EstimOpt.HessEstFix from 5 to 1') ~= (other == 1)), problems{end+1} = sprintf('no HessEstFix given, NumGrad = 1: %d used, %d expected',r.EstimOpt.HessEstFix,other); end
end

%% Weights in the BHHH and in the robust covariance matrix
function problems = part_weights(S)
problems = {}; if strcmp(S.name,'GWMNL'), return, end % weighted by the kernel only
w = .4+.6*mod((1:S.E.NP)',3); w = w/mean(w); V = S; V.I.W = w; start = {'MaxIter',0}; n = 1:S.n; used = 3+2*S.analytical;
r = estimate(V,S.b,{'HessEstFix',1},{}); if isfield(r,'error'), problems{1} = ['stopped (' r.error ')']; return, end
S.b = r.bhat; r = estimate(S,S.b,{'HessEstFix',1},start); G = r.jacobian(:,n); t = size(G,1)/S.E.NP; w = repelem(w,t); % scores without weights, with the same draws
once = G'*(w.*G); expected = sqrt(diag(inv(once))); if max(abs(sqrt(diag(inv(G'*(w.^2.*G))))./expected-1)) < .05, problems{end+1} = 'the data do not tell the weights from their squares'; end
R = squeeze(sum(reshape(w.*G,t,[],S.n),1)); twice = R'*R; % respondents: MNL has a row of scores for each choice task
q = estimate(V,S.b,{'HessEstFix',1},start); problems = same(problems,'HessEstFix = 1',q,expected);
if ~any(strcmp(S.name,{'LML','MDCEV','MMDCEV'})) && (S.analytical || ~S.short) % those three have no robust standard errors
    h = estimate(V,S.b,{'HessEstFix',used},start); q = estimate(V,S.b,{'HessEstFix',used,'RobustStd',1},start); C = inv(h.hess(n,n));
    problems = same(problems,'RobustStd = 1',q,sqrt(diag(C*twice*C)));
end
if ~S.analytical && S.short, return, end
supplied = {'Algorithm','trust-region','Hessian','user-supplied','MaxIter',3}; % the matrix for the optimizer has the weights squared: not used for standard errors
h = estimate(V,S.b,{'HessEstFix',used},supplied); [q,text] = estimate(V,S.b,{'HessEstFix',0},supplied); problems = same(problems,'HessEstFix = 0, user-supplied Hessian',q,h.std(n));
if isfield(q,'error'), return, end
if ~isequal(q.bhat,h.bhat) || q.EstimOpt.HessEstFix ~= used || ~(contains(text,sprintf('EstimOpt.HessEstFix from 0 to %d',used)) || strcmp(S.name,'MNL')), problems{end+1} = sprintf('HessEstFix = 0 with weights and a user-supplied Hessian: %d used, %d expected',q.EstimOpt.HessEstFix,used); end
q = estimate(S,S.b,{'HessEstFix',0},supplied); if isfield(q,'error') || q.EstimOpt.HessEstFix ~= 0, problems{end+1} = 'HessEstFix = 0 with a user-supplied Hessian was changed without weights'; end
end

function problems = same(problems,label,r,expected)
if isfield(r,'error'), problems{end+1} = sprintf('%s: stopped (%s)',label,r.error); return, end
gap = max(abs(r.std(1:numel(expected))./expected-1),[],'includenan'); if ~(gap < 1e-6), problems{end+1} = sprintf('%s: standard errors [%s], expected [%s]',label,num2str(r.std',4),num2str(expected',4)); end
end

%% A version of Tools that is too old
function problems = part_tools(S)
problems = {}; if ~contains(fileread(which(S.name)),'dceSEBound('), return, end
old = path; restore = onCleanup(@() path(old)); %#ok<NASGU>
while ~isempty(which('dceSEBound')), rmpath(fileparts(which('dceSEBound'))); end
id = 'none'; try, evalc('feval(S.name,S.I,S.R,S.E,S.O);'); catch e, id = e.identifier; end
if ~strcmp(id,'DCE:ToolsVersion'), problems{1} = sprintf('without dceSEBound the error is %s, DCE:ToolsVersion expected',id); end
end

%% Starting values from B_backup
function problems = part_backup(S)
global B_backup B_backup_auto B_backup_run %#ok<GVMIS>
problems = {}; kept = {B_backup,B_backup_auto,B_backup_run}; putBack = onCleanup(@() setBackup(kept{:})); %#ok<NASGU>
if strcmp(S.name,'GWMNL'), S.E.StartMatFull = 1; S.b = S.b*ones(1,S.E.NP); end
f = S.field; O = S.O; O.MaxIter = 2; O.OutputFcn = @outputf; E = S.E; E.HessEstFix = 1; R = S.R; R.(f).b0 = [S.b*.8;S.last]; name = S.name; I = S.I; %#ok<NASGU>
evalc('r = feval(name,I,R,E,O)'); left = {B_backup,B_backup_auto,B_backup_run}; b = left{2}; % two iterations: the parameters stay in B_backup
if ~isequal(b(:),reshape(r.bhat(1:numel(b)),[],1)) || isequal(left{1},b) || max(abs(left{1}(:)-b(:))) > 2*eps(max(abs(b(:)))), problems{end+1} = 'B_backup is not the marked copy of the estimates'; return, end
if isfield(r,'b0'), problems{end+1} = 'the results have a field b0, which a second run would take for starting values of the user'; end
chain = S.R; chain.(f) = r; otherData = S; otherOptions = S; moreIterations = S; moreIterations.O.FunctionTolerance = 1e-9;
if any(strcmp(name,{'MDCEV','MMDCEV'})), otherData.I.Xa(end) = .5; elseif strcmp(name,'MIMIC'), otherData.I.Xmea = otherData.I.Xmea([end-S.E.NAlt*S.E.NCT+1:end,1:end-S.E.NAlt*S.E.NCT],:); else, otherData.I.Xa(1) = 9; end
if S.analytical, moreIterations.O.Algorithm = 'trust-region'; moreIterations.O.Hessian = 'user-supplied'; end
if isfield(S.E,'Dist'), otherOptions.E.Dist(1) = 1; else, otherOptions.E.WTP_space = 1; otherOptions.E.WTP_matrix = size(S.I.Xa,2)*ones(1,size(S.I.Xa,2)-1); end
request = {'UseBackup',1}; never = {'UseBackup',0}; typed = S.b*1.1+.01;
cases = {'results not passed on',S,S.R,{},[];'results not passed on, UseBackup = 1',S,S.R,request,b;'results not passed on, UseBackup = 0',S,S.R,never,[]; ...
    'second run of the same model',S,chain,{},b;'second run, other algorithm and tolerance',moreIterations,chain,{},b;'second run, UseBackup = 0',S,chain,never,[]; ...
    'other data',otherData,chain,{},[];'other data, again after a run without iterations',otherData,chain,{},[];'second run after other data without iterations',S,chain,{},b; ...
    'other data, UseBackup = 1',otherData,chain,request,b;'other options',otherOptions,chain,{},[]};
if any(strcmp(name,{'GWMNL','MDCEV','MIMIC','HLC'})), cases(end,:) = []; end % no distributions, and WTP-space needs other starting values
if strcmp(name,'GWMNL'), cases(contains(cases(:,1),'after'),:) = []; end % leaves its parameters in B_backup without iterations, too
for c = cases'
    if ~contains(c{1},'after'), [B_backup,B_backup_auto,B_backup_run] = left{:}; end % as the first run has left them
    problems = started(problems,c{1},c{2},c{3},c{4},c{5},b);
end
for c = {'values typed in',typed;'the estimates (B_backup = Results.x.bhat)',b}' % with whatever data and options, also right after the estimation
    for V = {S,otherData}
        [~,B_backup_auto,B_backup_run] = left{:}; B_backup = c{2}; problems = started(problems,c{1},V{1},chain,never,c{2},[]);
    end
end
if any(strcmp(name,{'MXL','HMNL','HLC'})) % these estimate an auxiliary model for their own starting values (MXL without MNL results)
    R = S.R; B_backup = []; if ~strcmp(name,'MXL'), F = E; F.BActive = []; [~,R.MIMIC] = evalc('MIMIC(I,R,F,O)'); end %#ok<NASGU>
    [text,r] = evalc('feval(name,I,R,E,O)'); R.(f) = r; if ~contains(text,{'Estimating additional MNL','Using MNL results'}), problems{end+1} = 'no auxiliary model'; end
    problems = started(problems,'second run after one with an auxiliary model',S,R,{},r.bhat,[]);
end
end

function problems = started(problems,label,S,R,E,expected,avoid)
% The starting values are what the model returns without an iteration. expected = []: not the values avoid.
global B_backup B_backup_auto %#ok<GVMIS>
before = {B_backup,B_backup_auto}; opt = S.E; opt.HessEstFix = 1; for i = 1:2:numel(E), opt.(E{i}) = E{i+1}; end
O = S.O; O.MaxIter = 0; name = S.name; I = S.I; b = []; %#ok<NASGU>
try, [~,r] = evalc('feval(name,I,R,opt,O)'); b = reshape(r.bhat(1:numel(S.b)),size(S.b));
catch ex, if ~contains(ex.message,{'No starting values','estimate MNL with'}), problems{end+1} = sprintf('%s: stopped (%s)',label,ex.message); return, end
end
if ~isempty(expected) && ~isequal(b,expected), problems{end+1} = sprintf('%s: started from [%s], expected [%s]',label,num2str(b(1:min(end,4)),6),num2str(expected(1:min(end,4)),6)); end
if ~isempty(avoid) && isempty(expected) && isequal(b,avoid), problems{end+1} = sprintf('%s: started from what the estimation before it left in B_backup',label); end
if ~strcmp(name,'GWMNL') && ~isequal(before,{B_backup,B_backup_auto}), problems{end+1} = sprintf('%s: B_backup was changed without an iteration',label); end
end

%% HessEstFix = 0 where the optimizer keeps no usable Hessian
function problems = part_retained(S)
problems = {}; if strcmp(S.name,'GWMNL'), problems = localHessian(S); return, end
all = 1:S.n; used = 3+2*S.analytical;
r = estimate(S,S.b,{'HessEstFix',used*(S.analytical || ~S.short)},{}); problems = check(problems,'reference',S,r,all); % HLC, short: the differences of fminunc
if ~isempty(problems), return, end
cases = {'the default',{},{},0; 'NumGrad = 1',{'NumGrad',1},{},3; 'L-BFGS',{},{'HessianApproximation','lbfgs'},used; ...
    'OutputFcn stops',{},{'OutputFcn',@(varargin) true},used*~strcmp(S.name,'HLC')};
if S.short || ~S.analytical, cases(2,:) = []; end % HLC: its gradient is numerical anyway
for c = cases'
    [q,text] = estimate(S,S.b,[{'HessEstFix',0},c{2}],c{3});
    problems = compare(problems,S.name,c{1},q,text,r,c{4},all);
end
if S.constrained && ~(S.short && ~S.analytical)
    E = {'BActive',[0 ones(1,S.n-1)]}; r = estimate(S,S.b,[{'HessEstFix',used},E],{});
    [q,text] = estimate(S,S.b,[{'HessEstFix',0,'ConstVarActive',1},E],{'Algorithm','interior-point'});
    problems = compare(problems,S.name,'fmincon',q,text,r,used,2:S.n);
end
end

function problems = localHessian(S)
% GWMNL: 1 = formula of Dekker (2014), otherwise the Hessian of the optimizer, for every location.
problems = {}; r = estimate(S,S.b,{'HessEstFix',1},{}); problems = check(problems,'HessEstFix = 1',S,r,1:S.n);
cases = {'the default',{},{},0; 'NumGrad = 1',{'NumGrad',1},{},1; 'L-BFGS',{},{'HessianApproximation','lbfgs'},1};
for c = cases'
    [q,text] = estimate(S,S.b,[{'HessEstFix',0},c{2}],c{3}); problems = compare(problems,S.name,c{1},q,text,r,c{4},1:S.n);
end
end

function problems = compare(problems,model,label,q,text,r,used,expected)
% Result q of HessEstFix = 0 against the reference r: option used, message (MNL prints it with Display = 1 only), estimates, standard errors.
if isfield(q,'error'), problems{end+1} = sprintf('%s: stopped (%s)',label,q.error); return, end
said = contains(text,sprintf('Changing EstimOpt.HessEstFix from 0 to %d',used));
if q.EstimOpt.HessEstFix ~= used || ((used > 0) ~= said && ~strcmp(model,'MNL')), problems{end+1} = sprintf('%s: HessEstFix used %d, %d expected; message %d',label,q.EstimOpt.HessEstFix,used,said); end
gap = max(abs(q.std(expected)./r.std(expected)-1)); others = setdiff(1:numel(q.std),expected);
if ~(gap < .02) || any(isfinite(q.std(others))) || max(abs(q.bhat-r.bhat)./max(r.std,1e-3)) > .02
    problems{end+1} = sprintf('%s: standard errors [%s], expected [%s]',label,num2str(q.std',3),num2str(r.std',3));
end
end

function problems = check(problems,label,S,r,expected)
% Standard errors of the parameters expected, and of no other, against second differences.
if isfield(r,'error'), problems{end+1} = sprintf('%s: stopped (%s)',label,r.error); return, end
if ~isequal(find(isfinite(r.std'))',expected(:)), problems{end+1} = sprintf('%s: standard errors of %s, expected of %s',label,mat2str(find(isfinite(r.std'))),mat2str(expected)); return, end
f0 = minusLL(S,r.bhat); h = .02; curvature = zeros(1,2); C = r.ihess; v = zeros(S.n,1); v(expected) = 1./r.std(expected);
for i = 1:2
    if i == 2, v(expected(1:2:end)) = -v(expected(1:2:end)); end
    c = h*C*v/sqrt(v'*C*v); curvature(i) = (minusLL(S,r.bhat+c)+minusLL(S,r.bhat-c)-2*f0)/h^2;
end
if max(abs(curvature-1)) > .02, problems{end+1} = sprintf('%s: second differences along the covariance matrix [%s], 1 expected',label,num2str(curvature,4)); end
end

%% HessEstFix = 0 after a failed line search
function problems = part_linesearch(S)
problems = {}; if ~S.analytical, return, end % HLC
local = strcmp(S.name,'GWMNL'); r = estimate(S,S.b,{'HessEstFix',1+4*~local},{}); problems = check(problems,'reference',S,r,1:S.n); if ~isempty(problems), return, end
cases = {'',{}}; if any(strcmp(S.name,{'HMNL','HMXL','MIMIC'})), cases = [cases; {', HybridOptimize = 1',{'HybridOptimize',1}; ', HybridStartHessian',{'HybridOptimize',1,'HybridStartHessian',r.hess}}]; end
folder = frontOfFminunc(); remove = onCleanup(@() frontOfFminunc(folder)); %#ok<NASGU>
for c = cases'
    [q,text] = estimate(S,S.b,[{'HessEstFix',0},c{2}],{}); problems = compare(problems,S.name,['gradient of another point' c{1}],q,text,r,5*~local,1:S.n);
end
end

function folder = frontOfFminunc(folder)
% Put a function fminunc in front of the one of MATLAB on the path; with its folder as the argument: take it away.
if nargin > 0, rmpath(folder); rmdir(folder,'s'); rmappdata(groot,'DCE_test_fminunc'); return, end
setappdata(groot,'DCE_test_fminunc',@fminunc) % the handle keeps the function of MATLAB
folder = tempname; mkdir(folder); file = fopen(fullfile(folder,'fminunc.m'),'w');
fprintf(file,'%s\n','function [x,f,e,o,g,H] = fminunc(fun,x0,options)', ...
    'matlabs = getappdata(groot,''DCE_test_fminunc'');', ...
    'if nargout < 6, [x,f,e,o,g] = matlabs(fun,x0,options); return, end', ...
    '[x,f,e,o,g,H] = matlabs(fun,x0,options);', ...
    '[~,other] = fun(x+1e-8*max(abs(x),1)); d = g(:)-other(:); w = 1./(sqrt(eps)*sign(x+eps).*max(abs(x),1)); % its steps', ...
    'H = H+(d*w''+w*d'')/2; g = other(:); e = 5; % column j: (gradient at the step - other)/step, made symmetric', ...
    'end');
fclose(file); addpath(folder);
end

%% Parameters without effect on the likelihood
function problems = part_noeffect(S)
problems = {}; F = S; flat = S.flat; k = S.hold; rest = setdiff(1:S.n,[flat k]); start = S.b;
if strcmp(S.name,'MIMIC'), F.I.Xstr(:,2) = 1; elseif strcmp(S.name,'LML'), F.E.StepFun = @(b) zeros(1,size(b,2)); F.n = S.n+1; S.n = F.n; S.b(end+1) = 0; flat = F.n; rest = setdiff(1:F.n,[flat k]); start = S.b; else, F.I.Xa(:,2) = 0; end
start([flat k]) = 0; E = {}; if ~strcmp(S.name,'GWMNL'), E = {'BActive',double((1:S.n) ~= k)}; else, rest = setdiff(1:S.n,flat); start(k) = S.b(k); end
r = estimate(F,start,[{'HessEstFix',1},E],{}); if isfield(r,'error'), problems{1} = ['HessEstFix = 1: stopped (' r.error ')']; return, end
best = r.bhat; used = 3+2*S.analytical; if strcmp(S.name,'GWMNL'), used = 1; end
r = estimate(F,best,[{'HessEstFix',used},E],{}); problems = check(problems,sprintf('HessEstFix = %d',used),F,r,rest);
if ~isempty(problems), return, end
bhhh = []; settings = 0:3; if strcmp(S.name,'GWMNL') || S.short, settings = 0:1; elseif any(strcmp(S.name,{'MNL','MXL'})), settings = 0:4; end % the other models have no analytical Hessian: 4 is 3
if S.short && ~S.analytical, settings = 1; end % HLC with a held parameter: 0 is 3, the reference
for value = [0 .3]
    b = best; b(flat) = value;
    for h = settings
        if value == 0 && (h > 0 || (S.short && ~S.analytical)), continue, end
        q = estimate(F,b,[{'HessEstFix',h},E],{}); label = sprintf('HessEstFix = %d, start %g',h,value);
        if isfield(q,'error'), problems{end+1} = sprintf('%s: stopped (%s)',label,q.error); continue, end %#ok<AGROW>
        reference = r.std(rest); if any(h == [1 2]) && ~strcmp(S.name,'GWMNL'), if isempty(bhhh), bhhh = q.std(rest); end, reference = bhhh; end
        gap = max(abs(q.std(rest)./reference-1));
        if ~isequal(find(isfinite(q.std'))',rest(:)) || ~(gap < .03), problems{end+1} = sprintf('%s: standard errors [%s], expected [%s] of %s',label,num2str(q.std',3),num2str(reference',3),mat2str(rest)); end %#ok<AGROW>
    end
end
if ~strcmp(S.name,'GWMNL') % nothing held: the only parameters at 0 are those without effect
    b = S.b; b(flat) = 0; q = estimate(F,b,{'HessEstFix',0},{});
    if isfield(q,'error'), problems{end+1} = ['no BActive: stopped (' q.error ')'];
    elseif any(isfinite(q.std(flat))) || ~all(isfinite(q.std(setdiff(1:S.n,flat)))), problems{end+1} = sprintf('no BActive, start 0: standard errors [%s]',num2str(q.std',3)); end
else
    q = estimate(F,best,{'HessEstFix',1,'BandSearch',1,'BandLower',.2,'BandUpper',3},{});
    if isfield(q,'error') || ~isfinite(q.CV), problems{end+1} = 'bandwidth search: the criterion is not finite'; end
end
end

%% Held parameters
function problems = part_held(S)
problems = {}; if strcmp(S.name,'GWMNL'), return, end % no constraints
r = estimate(S,S.b,{'HessEstFix',1},{}); step = .3*r.std.*(-1).^(1:S.n)'; b = S.b+step; held = [1 S.n]; active = ones(1,S.n); active(held) = 0;
settings = {'quasi-newton','on','off',0; 'quasi-newton','off','off',0; 'quasi-newton','on','off',1; ...
    'trust-region','on','off',0; 'trust-region','on','user-supplied',0; 'trust-region','off','off',0; 'trust-region','on','off',1; ...
    'interior-point','on','off',0; 'sqp','on','off',0; 'trust-region-reflective','on','off',0};
if S.short, settings([3 7 9 10],:) = []; end
for c = settings'
    constrained = contains(c{1},{'interior','sqp','reflective'}); if constrained && ~S.constrained, continue, end
    label = sprintf('%s, GradObj = %s, Hessian = %s, NumGrad = %d',c{:});
    [q,~] = estimate(S,b,{'HessEstFix',1,'BActive',active,'NumGrad',max(c{4},S.E.NumGrad),'ConstVarActive',double(constrained)}, ...
        {'Algorithm',c{1},'GradObj',c{2},'Hessian',c{3},'MaxIter',3+4*contains(c{1},'trust')});
    if isfield(q,'error'), problems{end+1} = sprintf('%s: stopped (%s)',label,q.error); continue, end %#ok<AGROW>
    moved = max(abs(q.bhat(held)-b(held))); free = max(abs(q.bhat-b));
    if moved > 1e-12*constrained || ~(free > 1e-4) || any(isfinite(q.std(held))), problems{end+1} = sprintf('%s: held parameters moved by %.2g, the others by %.2g; standard errors [%s]',label,moved,free,num2str(q.std',3)); end %#ok<AGROW>
end
end

%% The caller's random stream
function problems = part_stream(S)
problems = {}; own = RandStream('mrg32k3a','Seed',5); own.Substream = 3; before = RandStream.setGlobalStream(own);
putBack = onCleanup(@() RandStream.setGlobalStream(before)); rand; at = own.State;
r = estimate(S,S.b,{'HessEstFix',1},{'MaxIter',1}); now = RandStream.getGlobalStream;
if isfield(r,'error'), problems{end+1} = ['stopped (' r.error ')']; end
if ~(now == own), problems{end+1} = 'another random stream is the global one after the call'; end
if S.seeds && ~isequal(own.State,at), problems{end+1} = 'the state of the caller''s random stream was changed'; end
end

%% Starting values
function problems = part_start(S)
problems = {}; V = {S};
if ~strcmp(S.name,'GWMNL'), V{2} = setup(S.name,true); remove = onCleanup(@() removeFolder(V{2}.E.OutputDir)); end %#ok<NASGU>
for i = 1:numel(V)
    b = V{i}.b; matrices = {repmat(b,1,2)}; p = find(mod(numel(b),2:numel(b)-1) == 0,1)+1;
    if ~isempty(p) && ~strcmp(S.name,'GWMNL'), matrices{2} = reshape(b,p,[]); end % as many elements as the model has parameters
    for M = matrices
        [r,text] = estimate(V{i},M{1},{'HessEstFix',1},{'MaxIter',1},'backup'); if ~isfield(r,'error'), r.error = 'finished'; end
        used = contains(text,'from Backup') || (isfield(r,'b0_old') && isequal(r.b0_old(:),M{1}(:))); % LC says it with Display = 1 only
        if used || ~(strcmp(r.error,'finished') || contains(r.error,{'No starting values','estimate MNL with'})), problems{end+1} = sprintf('B_backup of size %s: used %d, %s',mat2str(size(M{1})),used,r.error); end %#ok<AGROW>
    end
end
floors = 0:1; if any(strcmp(S.name,{'HMNL','HMXL','MIMIC'})), floors = 0:3; end
for value = [NaN Inf]
    for floorValue = floors
        for gradient = {'on','off'}
            if isinf(value) && ~(floorValue == 1 && strcmp(gradient{1},'off')), continue, end
            b = S.b; b(end) = value; r = estimate(S,b,{'HessEstFix',1,'RealMin',floorValue},{'MaxIter',2,'GradObj',gradient{1}});
            if ~isfield(r,'error') || ~contains(r.identifier,{'NonFiniteStart','VCE:Parameters'})
                if ~isfield(r,'error'), r.error = sprintf('LL = %g returned',r.LL); r.identifier = ''; end
                problems{end+1} = sprintf('%g in the starting values, RealMin = %d, GradObj = %s: %s %s',value,floorValue,gradient{1},r.identifier,r.error); %#ok<AGROW>
            end
        end
    end
end
end

%% Three arguments, names as string arrays
function problems = part_calls(S)
global B_backup %#ok<GVMIS>
problems = {}; S = setup(S.name,true); E = S.E; E.Display = 1; E.HessEstFix = 1; O = S.O; O.MaxIter = 2; kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
remove = onCleanup(@() removeFolder(E.OutputDir)); %#ok<NASGU>
for f = fieldnames(S.names)', E.(f{1}) = S.names.(f{1}); end
B_backup = S.b; name = S.name; I = S.I; %#ok<NASGU>
try
    [text,r] = evalc('feval(name,I,E,O)');
catch ex
    problems{1} = sprintf('stopped (%s, %s line %d)',strtrim(ex.message),ex.stack(1).name,ex.stack(1).line); return
end
if ~all(isfinite(r.bhat(:))), problems{end+1} = 'no estimates'; end
if strcmp(S.name,'GWMNL'), return, end % prints no table
if ~strcmp(r.OutputFile,fullfile(E.OutputDir,[strrep(S.field,'MMDCEV','Mixed MDCEV') '_results_common.xlsx'])), problems{end+1} = sprintf('results file %s',r.OutputFile); end
for f = fieldnames(S.names)'
    for x = S.names.(f{1})(:)', if ~contains(text,x) && ~contains(text,strtrim(extractBefore(x+"         ",9))), problems{end+1} = sprintf('%s "%s" is not in the output',f{1},x); end, end %#ok<AGROW>
end
end

%% Data, options and starting values
function S = setup(name,covariates)
% S: name, I (INPUT), E (EstimOpt), O (OptimOpt), R (results the model starts from without own starting
% values), field (of Results with its starting values), b (estimates, to which the search has converged),
% n, flat (parameters of the second attribute; MIMIC: structural covariate), hold (a parameter that has an
% effect), analytical (gradient), constrained (fmincon available), seeds (draws seeded with Seed1).
% covariates = true: with all kinds of covariates, names as string arrays (S.names) and b = small values.
if nargin < 2, covariates = false; end
c = double(covariates); names = struct;
S = struct('name',name,'field',name,'flat',2,'hold',3,'analytical',true,'constrained',true,'seeds',true,'last',[]);
hybrid = any(strcmp(name,{'HMNL','HMXL','MIMIC'})); goodsModel = any(strcmp(name,{'MDCEV','MMDCEV'}));
if hybrid
    m = c*~strcmp(name,'MIMIC'); F = hybrid_public_fixture(name,'NP',80,'NCT',4,'mea',zeros(1,1+strcmp(name,'MIMIC')),'D',2,'Q',c,'M',m,'NS',m,'ScaleLV',m,'seed',3);
    I = F.INPUT; E = F.EstimOpt; b = F.b0; S.field = F.field; names.NamesStr = ["strOne" "strTwo"]; names.NamesMea = "indicator"; if strcmp(name,'MIMIC'), names.NamesMea = ["indicator" "second"]; end % MIMIC is not identified with one indicator
    if covariates, names.NamesMeaExp = "meaExp"; names.NamesLV = "latent"; end
    switch name
        case 'HMNL', S.flat = [2 5];
        case 'HMXL', S.flat = [2 5 8];
        case 'MIMIC', S.hold = 1;
    end
elseif goodsModel
    [I,E,b] = goods(name,c); S.constrained = false; names.NamesAlt = ["goodA" "goodB" "goodC"];
    if strcmp(name,'MMDCEV'), S.field = 'MMDCEV_d'; S.flat = [2 5]; else, S.seeds = false; end
    if covariates, names.NamesM = "meanCov"; names.NamesU = "profileCov"; end
else
    K = 3-any(strcmp(name,{'LCMXL','HLC'})); [I,E,x] = choices(K,strcmp(name,'GMXL')); w = [1.1;.7;.6]; T = E.NAlt*E.NCT; rs = RandStream('mt19937ar','Seed',2);
    if covariates
        I.Xs = repelem(double(rand(rs,E.NP*E.NCT,1) > .5),E.NAlt,1);
        if any(strcmp(name,{'LC','LCMXL','HLC'})), I.Xc = x; names.NamesC = "member"; elseif ~any(strcmp(name,{'LML','GWMNL'})), I.Xm = x; names.NamesM = "meanCov"; end
        if strcmp(name,'GMXL'), I.Xt = x; names.NamesT = "tauCov"; end
        if any(strcmp(name,{'LML','GWMNL','HLC'})), I = rmfield(I,'Xs'); else, names.NamesS = "scaleCov"; end
    end
    switch name
        case 'MNL',  b = w; S.seeds = false;
        case 'MXL',  S.field = 'MXL_d'; b = [w;.5;.5;.4]; S.flat = [2 5]; E.FullCov = 0; E.Dist = zeros(1,K);
        case 'GMXL', S.field = 'GMXL_d'; b = [w;.5;.5;.4;log(.6)]; S.flat = [2 5]; E.FullCov = 0; E.Dist = zeros(1,K); E.Gamma0 = 0; S.last = 0;
        case 'LML',  S.field = 'LML_d'; b = zeros(6,1); S.flat = [2 5]; E.FullCov = 0; E.Dist = zeros(1,K); E.NOrder = 2; E.NGrid = 50; E.Bounds = [-3 4;-3 4;-2 4];
        case 'GWMNL', b = w; S.seeds = false; S.constrained = false; I.Crds = [zeros(E.NP/2,2);ones(E.NP/2,2)]; E.BandVal = 1; E.Clustered = 0;
        case 'LC',   E.NClass = 2; b = [1.4;.9;.8;-.8;-.2;1.2;.2]; S.flat = [2 5]; S.seeds = false;
        case 'LCMXL', S.field = 'LCMXL_d'; E.NClass = 2; E.FullCov = 0; E.Dist = zeros(2,K); b = [1.6;.6;-.9;1.6;.4*ones(4,1);.2]; S.flat = [2 4 6 8]; S.hold = 9;
        case 'HLC',  E.NClass = 2; b = [1.6;.6;-.9;1.6;.2;.8;.6;.5;.9;log(.6)]; S.flat = [2 4]; S.hold = 5; S.analytical = false; I.Xstr = x; I.Xmea = I.LV; I.Xmea_exp = repmat(x,1,c); E.NLatent = 1; E.MeaSpecMatrix = 0; E.MeaMatrix = 1; E.MeaExpMatrix = c; names.NamesStr = "strOne"; names.NamesMea = "indicator"; if covariates, names.NamesMeaExp = "meaExp"; end
    end
    extra = struct('MNL',4,'MXL',4,'GMXL',5,'LC',3,'LCMXL',3,'HLC',2,'LML',0,'GWMNL',0); if covariates, b = .1*ones(numel(b)+extra.(name),1); end
    I = rmfield(I,'LV');
end
E.Display = 0; E.SaveTxtOutput = 0; E.CheckSeparation = 0; E.NRep = 10; E.Draws = 6; E.SobolLayout = 'global'; E.GPU = 'cpu'; E.ProjectName = 'common'; E.OutputDir = tempname; if ~covariates, E.OutputDir = tempdir; end
if goodsModel, [~,I,R,E,O] = evalc('DataCleanDCE_MDCEV(I,E)'); else, [~,I,R,E,O] = evalc('DataCleanDCE(I,E)'); end
O.Display = 'off'; O.OutputFcn = []; E.RobustStd = 0; if ~strcmp(name,'MIMIC'), n = ["attrOne" "attrTwo" "minusCost"]; names.NamesA = n(end-size(I.Xa,2)+1:end); end
S.I = I; S.E = E; S.O = O; S.R = R; S.n = numel(b); S.b = b; S.names = names;
if covariates, return, end
r = estimate(S,b,{'HessEstFix',1},{}); if isfield(r,'error'), error('%s stopped with ordinary settings: %s',name,r.error); end, S.b = r.bhat;
end

function [I,E,x] = choices(K,scale)
% Two latent classes with normally distributed coefficients in each; the last of the K attributes is minus the
% cost. Membership depends on a latent variable that is driven by x and measured by the indicator I.LV.
% scale = 1 (GMXL): one class, the scale of utility differs between the respondents.
rng(6,'twister'); N = 40; T = 10; A = 3; X = zeros(A,T,N,K); X(1:2,:,:,1:K-1) = randn(2,T,N,K-1); X(:,:,:,K) = -abs(randn(A,T,N));
B = [1.6 -.9;1.1 -.3;.6 1.6]; B = B([1:K-1 3],:); x = randn(N,1); LV = .6*x+randn(N,1); LV = (LV-mean(LV))/std(LV); Y = zeros(A,T,N);
for n = 1:N
    a = B(:,1+(rand > 1/(1+exp(-.2-.8*LV(n)))))+.4*randn(K,1); if scale, a = B(:,1)*exp(randn)+.3*randn(K,1); end
    [~,j] = max(reshape(reshape(X(:,:,n,:),A*T,K)*a,A,T)-log(-log(rand(A,T))),[],1); Y(:,:,n) = double((1:A)' == j);
end
x = repelem(x,A*T,1); I = struct('Y',Y(:),'Xa',reshape(X,[],K),'LV',repelem(.5+.9*LV+.6*randn(N,1),A*T,1)); E = struct('NP',N,'NCT',T,'NAlt',A,'WTP_space',0);
end

function [I,E,b] = goods(name,c)
% Demand for three goods from the gamma profile of MDCEV: a dummy of good 1 and two attributes.
rng(7,'twister'); NP = 40; T = 6; A = 3; N = NP*T; beta = [.6;1;-.7]; gamma = [.6;1.5;2.5]; sigma = .7; sd = [.6;.5;.5]*strcmp(name,'MMDCEV');
Xa = zeros(A,N,3); Xa(1,:,1) = 1; Xa(:,:,2:3) = rand(A,N,2); budget = 4+exp(1+.5*randn(1,N)); price = exp(.5*randn(A,N));
bn = repelem(beta+sd.*randn(3,NP),1,T); Y = zeros(A,N);
for t = 1:N
    mu = exp(reshape(Xa(:,t,:),A,3)*bn(:,t)-sigma*log(-log(rand(A,1))))./price(:,t); [~,order] = sort(mu,'descend');
    for M = 1:A
        i = order(1:M); lambda = sum(gamma(i).*price(i,t).*mu(i))/(budget(t)+sum(price(i,t).*gamma(i)));
        if M == A || mu(order(M+1)) <= lambda, Y(i,t) = max(gamma(i).*(mu(i)/lambda-1),0); break, end
    end
end
I = struct('Y',Y(:),'Xa',reshape(Xa,A*N,3),'priceMat',price(:),'I',repelem(budget(:),A,1)); E = struct('NP',NP,'NCT',T,'NAlt',A,'Profile',2);
b = [beta;sd(sd > 0);zeros(3*c,1);log(gamma);log(sigma)];
if c, x = repelem(randn(NP,1),A*T,1); I.Xm = x; I.Xu = x; b = [b(1:end-4);reshape([log(gamma)';zeros(1,3)],[],1);log(sigma)]; end
if strcmp(name,'MMDCEV'), E.FullCov = 0; E.Dist = zeros(1,3); end
end

function [r,text] = estimate(S,b,E,O,backup)
% Model S.name from the starting values b, given in Results or (backup) in the global B_backup.
% E and O: names and values of the options to change. r.error, r.identifier: the model stopped.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
B_backup = []; R = S.R; if nargin > 4, B_backup = b; else, R.(S.field).b0 = [b;S.last]; end
opt = S.E; for i = 1:2:numel(E), opt.(E{i}) = E{i+1}; end
o = S.O; if isfield(opt,'ConstVarActive') && opt.ConstVarActive == 1
    o = optimoptions('fmincon','Display','off'); o.GradObj = 'on'; for f = {'FunctionTolerance','StepTolerance','OptimalityTolerance','MaxIter','MaxFunEvals'}, o.(f{1}) = S.O.(f{1}); end
end
for i = 1:2:numel(O), o.(O{i}) = O{i+1}; end
name = S.name; I = S.I; text = ''; %#ok<NASGU>
try
    [text,r] = evalc('feval(name,I,R,opt,o)');
catch ex
    r = struct('error',strrep(strtrim(ex.message),newline,' '),'identifier',ex.identifier); return
end
if strcmp(name,'GWMNL'), r.LL = r.LL3(1); r.ihess = r.ihess(:,:,1); r.std = r.std(:,1); r.bhat = r.bhat(:,1); end
r.bhat = r.bhat(:); r.bhat = r.bhat(1:min(end,S.n)); if isfield(r,'std'), r.std = r.std(1:min(end,S.n)); end % GMXL adds gamma
end

function f = minusLL(S,b)
% Minus the log-likelihood the model returns at b.
r = estimate(S,b,{'HessEstFix',1},{'MaxIter',0}); assert(~isfield(r,'error') && isequal(r.bhat,b),'%s, no iterations: the model did not return its starting values.',S.name); f = -r.LL;
end

function removeFolder(folder)
if isfolder(folder), rmdir(folder,'s'); end
end

function setBackup(b,auto,run)
global B_backup B_backup_auto B_backup_run %#ok<GVMIS>
B_backup = b; if nargin > 1, B_backup_auto = auto; B_backup_run = run; end
end

function Results = MDCEV(INPUT,Results_old,EstimOpt,OptimOpt)
% MDCEV creates Multiple Discrete-Continuous Extreme Value model.
%
% Inputs:
%    INPUT - clean, updated INPUT data from DataCleanDCE_MDCEV (Y - quantities, priceMat, I, Xa; optional Xu, Xm, W)
%    Results_old - previous results or explicit b0/b0_old starting values
%    EstimOpt - Estimation Options (check below)
%    OptimOpt - optimizer options
%
% The model, the data, the options that are not listed here (Profile, SpecProfile, BActive, names) and the order of
% the parameters are described in VCE/README.md.
%
% EstimOpt Options:
% Set them by e.g. EstimOpt.ProjectName = 'Project'
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	NCT - Number of choice tasks per person 
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
% 
% 
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% 
% 
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; no other value has an effect: a Hessian supplied to the optimizer (OptimOpt.Hessian = 'user-supplied') is always BHHH
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical
%    gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options: 
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed, with a message, to 3 with
%   NumGrad = 1 and to 5 (3 without an analytical gradient) with L-BFGS, after a stop by OutputFcn, when a free parameter is exactly 0, when a failed
%   line search left the Hessian of another point, and with weights and a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once, 
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian, 
% o	4 - use analytical Hessian (not available for MDCEV: changed to 3),
% o	5 - use central differences of the analytical gradient
%
% After estimation Results.diagnostics holds the quality checks of the
% covariance matrix: the median SE(BHHH)/SE(H), the smallest eigenvalue of
% the observed Hessian, max |gradient|, the largest Newton step expressed in
% standard errors and the number of free parameters without a finite standard
% error. They are printed next to the 'Hessian' row and saved in the output
% file; a median ratio outside [0.8, 1.25] raises a warning, because the
% information matrix equality then fails and the standard errors are not fit
% for a table (Tools/hessianDiagnostics.m).
%
% Results.OutputFile and Results.OutputLog are the full paths of the results file and of the
% log of the screen output. Rules common to all models (standard errors of parameters
% without effect, held parameters, starting values, random numbers): README.md.
%
% Example: 
%    Results.MDCEV = MDCEV(INPUT,Results,EstimOpt,OptimOpt);
% The legacy MDCEV(INPUT,EstimOpt,OptimOpt) call is retained.

% save tmp_MDCEV
% return


tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];


%% Check data and inputs

if nargin == 3
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct;
elseif nargin < 4
    error('MDCEV:Arguments','Too few input arguments for MDCEV(INPUT,Results_old,EstimOpt,OptimOpt)')
end
if isobject(OptimOpt) && isprop(OptimOpt,'HessianFcn') && isequal(OptimOpt.HessianFcn,'objective')
    OptimOpt.Hessian = 'user-supplied'; % the earlier name of the same setting, which is read below and in LL_mdcev_MATlike
end

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if isfield(EstimOpt,'Display') == 0
    EstimOpt.Display = 1;
end
if isfield(EstimOpt,'RealMin') == 0
    EstimOpt.RealMin = 0;
end

NTasks = EstimOpt.NP*EstimOpt.NCT;
if ~isfield(INPUT,'W') || isempty(INPUT.W)
    INPUT.W = ones(NTasks,1);
elseif isscalar(INPUT.W)
    INPUT.W = repmat(INPUT.W,NTasks,1);
elseif numel(INPUT.W) == EstimOpt.NP
    INPUT.W = repelem(INPUT.W(:),EstimOpt.NCT);
elseif numel(INPUT.W) == EstimOpt.NAlt*NTasks
    INPUT.W = INPUT.W(1:EstimOpt.NAlt:end);
elseif numel(INPUT.W) ~= NTasks
    error('MDCEV:Weights','INPUT.W must contain 1, NP, NP*NCT, or NP*NCT*NAlt values.')
else
    INPUT.W = INPUT.W(:);
end
if isfield(INPUT,'I') && ~isempty(INPUT.I)
    if numel(INPUT.I) == EstimOpt.NP
        INPUT.I = repelem(INPUT.I(:),EstimOpt.NCT);
    elseif numel(INPUT.I) == EstimOpt.NAlt*NTasks
        INPUT.I = INPUT.I(1:EstimOpt.NAlt:end);
    elseif numel(INPUT.I) ~= NTasks
        error('MDCEV:Income','INPUT.I must contain NP, NP*NCT, or NP*NCT*NAlt values.')
    else
        INPUT.I = INPUT.I(:);
    end
end

% if isfield(EstimOpt,'WTP_space') == 0
%     EstimOpt.WTP_space = 0;
%     EstimOpt.WTP_matrix = [];
% elseif EstimOpt.WTP_space == 0
%     EstimOpt.WTP_matrix = [];
% end

if EstimOpt.Display ~= 0
    disp(' ');
    disp('__________________________________________________________________________________________________________________');
    disp(' ');
    
    if isfield(INPUT,"W") && any(INPUT.W ~= 1)
        cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','MDCEV model...\n');
    else
        disp('Estimating MDCEV model ...')
    end
    %disp('Estimating MDCEV model ...')
    
    disp('in preference-space ...')
end
EstimOpt.NVarA = size(INPUT.Xa,2);

if isfield(EstimOpt,'SpecProfile') == 0 || isempty(EstimOpt.SpecProfile) || size(EstimOpt.SpecProfile,1) ~= 2 || size(EstimOpt.SpecProfile,2) ~= EstimOpt.NAlt
    if isfield(EstimOpt,'SpecProfile') && ~isempty(EstimOpt.SpecProfile)
        cprintf(rgb('DarkOrange'), 'WARNING: EstimOpt.SpecProfile is not a 2 x NAlt matrix - it is ignored and EstimOpt.Profile is used \n')
    end
    if isfield(EstimOpt,'Profile') == 0 || isempty(EstimOpt.Profile) || ~ismember(EstimOpt.Profile, [1, 2])
        if EstimOpt.Display ~= 0
            cprintf(rgb('DarkOrange'), 'WARNING: Assuming alpha-profile. For gamma-profile specify EstimOpt.Profile = 2 or use EstimOpt.SpecProfile.\n')
        end
        EstimOpt.Profile = 1;
        EstimOpt.SpecProfile = [1:EstimOpt.NAlt; zeros(1,EstimOpt.NAlt)]; % Alpha profile
    else
        if EstimOpt.Profile == 1
            EstimOpt.SpecProfile = [1:EstimOpt.NAlt; zeros(1,EstimOpt.NAlt)];
        else
            EstimOpt.SpecProfile = [zeros(1,EstimOpt.NAlt); 1:EstimOpt.NAlt];
        end
    end
else
    if EstimOpt.Display ~= 0
        disp('Using profile specification from EstimOpt.SpecProfile')
    end
    if sum(EstimOpt.SpecProfile(1,:)) ~= 0 && sum(EstimOpt.SpecProfile(2,:)) ~= 0 % Both
        EstimOpt.Profile = 3; 
    elseif sum(EstimOpt.SpecProfile(1,:)) ~= 0 % Alpha
        EstimOpt.Profile = 1; 
    elseif sum(EstimOpt.SpecProfile(2,:)) ~= 0 % Gamma
        EstimOpt.Profile = 2; 
    elseif isfield(EstimOpt,'Profile') == 0 || isempty(EstimOpt.Profile) % no alphas and no gammas to estimate
        EstimOpt.Profile = 1;
    end
end

if isfield(INPUT,'Xu') == 0
    INPUT.Xu = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarU = size(INPUT.Xu,2); % Number of covariates explaining utility profile

if isfield(INPUT,'Xm') == 0
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters

if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= EstimOpt.NVarA
    EstimOpt.NamesA = (1:EstimOpt.NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= EstimOpt.NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end

if isfield(EstimOpt,'NamesM') == 0 || isempty(EstimOpt.NamesM) || length(EstimOpt.NamesM) ~= EstimOpt.NVarM
    EstimOpt.NamesM = (1:EstimOpt.NVarM)';
    EstimOpt.NamesM = cellstr(num2str(EstimOpt.NamesM));
elseif size(EstimOpt.NamesM,1) ~= EstimOpt.NVarM
    EstimOpt.NamesM = EstimOpt.NamesM';
end

if isfield(EstimOpt,'NamesU') == 0 || isempty(EstimOpt.NamesU) || length(EstimOpt.NamesU) ~= EstimOpt.NVarU
    EstimOpt.NamesU = (1:EstimOpt.NVarU)';
    EstimOpt.NamesU = cellstr(num2str(EstimOpt.NamesU));
elseif size(EstimOpt.NamesU,1) ~= EstimOpt.NVarU
    EstimOpt.NamesU = EstimOpt.NamesU';
end

% Alpha and gamma parameters
EstimOpt.NVarP = length(unique(EstimOpt.SpecProfile(1,EstimOpt.SpecProfile(1,:) ~= 0))) + length(unique(EstimOpt.SpecProfile(2,EstimOpt.SpecProfile(2,:) ~= 0)));

if isfield(EstimOpt,'NamesAlt') == 0 || isempty(EstimOpt.NamesAlt) || length(EstimOpt.NamesAlt) ~= EstimOpt.NVarP
    EstimOpt.NamesAlt = (1:EstimOpt.NVarP)';
    EstimOpt.NamesAlt = cellstr(num2str(EstimOpt.NamesAlt));
elseif size(EstimOpt.NamesAlt,1) ~= EstimOpt.NVarP
    EstimOpt.NamesAlt = EstimOpt.NamesAlt';
end

%% Starting values
expectedN = EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarP*(1+EstimOpt.NVarU) + 1;
[bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,expectedN,'MDCEV',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
if isfield(Results_old,'MDCEV')
    if isfield(Results_old.MDCEV,'b0')
        start = Results_old.MDCEV.b0;
    elseif isfield(Results_old.MDCEV,'b0_old') && isempty(bBackup)
        start = Results_old.MDCEV.b0_old;
    else
        start = [];
    end
    if numel(start) == expectedN
        b0 = start(:);
        if EstimOpt.Display ~= 0
            disp('Using provided MDCEV starting values')
        end
    elseif ~isempty(start) && EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
    end
end
if ~exist('b0','var') && ~isempty(bBackup)
    b0 = bBackup;
end

if ~exist('b0','var')
    if EstimOpt.Display ~= 0
        disp('Using default starting values: zero coefficients of the attributes')
    end
    % [attribute parameters; mean shifters; profile; scale]
    % The coefficients are on the scale of the logarithm of marginal utility. A regression of the quantities gives them in the
    % units of the quantities: with quantities in the tens the optimizer stopped far from the maximum with a positive exit flag.
    b0 = [zeros(EstimOpt.NVarA*(1+EstimOpt.NVarM),1); ...
          repmat([0.5; zeros(EstimOpt.NVarU,1)],EstimOpt.NVarP,1); 0]; % per profile parameter: constant, then its covariates
    
%     % Maybe add a transformation for alpha or gamma profile
%     if EstimOpt.Profile == 1 % alpha profile (alpha = 1 - exp(-alpha))
%         b0(EstimOpt.NVarA+1:EstimOpt.NVarA+EstimOpt.NAlt) = ...
%             -log(1 - b0(EstimOpt.NVarA+1:EstimOpt.NVarA+EstimOpt.NAlt));
%     else % gamma profile (gamma = exp(gamma))
%         b0(EstimOpt.NVarA+1:EstimOpt.NVarA+EstimOpt.NAlt) = ...
%             log(b0(EstimOpt.NVarA+1:EstimOpt.NVarA+EstimOpt.NAlt));
%     end
end


%% Optimization Options

if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive(:) == 0) == 0
    EstimOpt.BActive = ones(1,length(b0));
else
    EstimOpt.BActive = EstimOpt.BActive(:)';
    if length(EstimOpt.BActive) ~= length(b0)
        error('MDCEV:BActive','EstimOpt.BActive has %d elements, the model has %d parameters.',length(EstimOpt.BActive),length(b0))
    end
end
if isfield(EstimOpt,'ConstVarActive') == 0 || isempty(EstimOpt.ConstVarActive)
    EstimOpt.ConstVarActive = 0;
end    
if EstimOpt.ConstVarActive ~= 0 % stop before the lines that read fminunc options: DataCleanDCE_MDCEV has prepared fmincon ones
    error('MDCEV:ConstraintsUnsupported','Constrained MDCEV optimization is not supported; use BActive with a user-supplied gradient.')
end
if isfield(EstimOpt,'HessEstFix') == 0 || isempty(EstimOpt.HessEstFix)
    EstimOpt.HessEstFix = 5; % as in the DataClean functions
end 
if isfield(EstimOpt,'RobustStd') && ~isempty(EstimOpt.RobustStd) && EstimOpt.RobustStd ~= 0
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Robust standard errors (EstimOpt.RobustStd) are not available in MDCEV - the standard errors come from the Hessian chosen with EstimOpt.HessEstFix \n')
    end
    EstimOpt.RobustStd = 0;
end
if isfield(EstimOpt,'ClusterSE') && ~isempty(EstimOpt.ClusterSE) && any(EstimOpt.ClusterSE(:) ~= 0)
    error('MDCEV:ClusterSE','Clustered standard errors (EstimOpt.ClusterSE) are not available in MDCEV - remove the option.')
end
%INPUT.W = ones(EstimOpt.NP,1); % Weights not supported for now

if ~isfield(EstimOpt,'NumGrad') || isempty(EstimOpt.NumGrad)
    EstimOpt.NumGrad = 0;
end
if any(EstimOpt.BActive == 0) && isequal(OptimOpt.Algorithm,'trust-region') && ~isequal(OptimOpt.GradObj,'on') % MATLAB stops: "Options Algorithm = 'trust-region' and SpecifyObjectiveGradient = false conflict"
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - the trust-region algorithm needs it \n')
    OptimOpt.GradObj = 'on';
end
hessUpdate = ''; if ~isstruct(OptimOpt) || isfield(OptimOpt,'HessUpdate'), hessUpdate = OptimOpt.HessUpdate; end
if iscell(hessUpdate), hessUpdate = hessUpdate{1}; end % {'lbfgs',memory}
if EstimOpt.HessEstFix == 0 && ((EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on') && ~(isequal(OptimOpt.Algorithm,'trust-region') && isequal(OptimOpt.Hessian,'user-supplied'))) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strcmpi(hessUpdate,'lbfgs')) || (any(INPUT.W(:) ~= 1) && ~isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fminunc differences a gradient that is itself a finite
    % difference (with trust-region and the user-supplied Hessian it returns the BHHH matrix, as with the analytical gradient),
    % and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
if EstimOpt.Display ~= 0
    fprintf('\n')
    cprintf('Optimization algorithm: '); cprintf('*Black',[OptimOpt.Algorithm '\n'])
    if strcmp(OptimOpt.GradObj,'on')
        if EstimOpt.NumGrad == 0
            cprintf('Gradient: '); cprintf('*Black','user-supplied, analytical \n')
        else
            cprintf('Gradient: '); cprintf('*Black',['user-supplied, numerical, ' OptimOpt.FinDiffType '\n'])
        end
    else
        cprintf('Gradient: '); cprintf('*Black',['built-in, ' OptimOpt.FinDiffType '\n'])
    end
    
    if isequal(OptimOpt.Algorithm,'quasi-newton')
        cprintf('Hessian: '); cprintf('*Black','off, ')
        switch EstimOpt.HessEstFix
            case 0
                cprintf('*Black','retained from optimization \n')
            case 1
                cprintf('*Black','ex-post calculated using BHHH \n')
            case 2
                cprintf('*Black','ex-post calculated using high-precision BHHH \n')
            case 3
                cprintf('*Black','ex-post calculated numerically \n')
            case 4
                cprintf('*Black','ex-post calculated analytically \n')
            case 5
                cprintf('*Black','central differences of analytical gradient \n')
        end
    else
        if strcmp(OptimOpt.Hessian,'user-supplied')
            if ~isfield(EstimOpt,'ApproxHess') || EstimOpt.ApproxHess == 1
                cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ')
            else
                cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ') % LL_mdcev_MATlike supplies BHHH whatever ApproxHess says
            end
        else
            cprintf('Hessian: '); cprintf('*Black',['built-in, ' OptimOpt.HessUpdate ', '])
        end
        switch EstimOpt.HessEstFix
            case 0
                cprintf('*Black','retained from optimization \n')
            case 1
                cprintf('*Black','ex-post calculated using BHHH \n')
            case 2
                cprintf('*Black','ex-post calculated using high-precision BHHH \n')
            case 3
                cprintf('*Black','ex-post calculated numerically \n')
            case 4
                cprintf('*Black','ex-post calculated analytically \n')
            case 5
                cprintf('*Black','central differences of analytical gradient \n')
        end
    end
    fprintf('\n')
end


%% Restucturing Data 

INPUT.Y = reshape(INPUT.Y, [EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP]);
INPUT.priceMat = reshape(INPUT.priceMat, [EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP]);
if any(~isfinite(INPUT.Y(:))) || any(INPUT.Y(:) < 0) || any(sum(INPUT.Y > 0,1) == 0)
    error('MDCEV:Quantities','INPUT.Y must be finite, non-negative, and contain at least one consumed good per task.')
end
if any(~isfinite(INPUT.priceMat(:))) || any(INPUT.priceMat(:) <= 0)
    error('MDCEV:Prices','INPUT.priceMat must contain finite, strictly positive prices.')
end
if EstimOpt.NVarU > 0
    if size(INPUT.Xu,1) == EstimOpt.NAlt*NTasks && ~isequaln(INPUT.Xu,repelem(INPUT.Xu(1:EstimOpt.NAlt:end,:),EstimOpt.NAlt,1))
        cprintf(rgb('DarkOrange'), 'WARNING: INPUT.Xu varies between the alternatives of a choice task - the values of the first alternative of each task are used \n')
    end
    INPUT.Xu = INPUT.Xu(1:EstimOpt.NAlt:end,:);
    INPUT.Xu = [ones(size(INPUT.Xu,1),1), INPUT.Xu];
end
if EstimOpt.NVarM > 0
    if size(INPUT.Xm,1) == EstimOpt.NAlt*NTasks && ~isequaln(INPUT.Xm,repelem(INPUT.Xm(1:EstimOpt.NAlt:end,:),EstimOpt.NAlt,1))
        cprintf(rgb('DarkOrange'), 'WARNING: INPUT.Xm varies between the alternatives of a choice task - the values of the first alternative of each task are used \n')
    end
    INPUT.Xm = INPUT.Xm(1:EstimOpt.NAlt:end,:);
end
% idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP])) == EstimOpt.NAlt;
% idx = reshape(idx(ones(EstimOpt.NAlt,1),:),[EstimOpt.NAlt*EstimOpt.NCT*EstimOpt.NP,1]);
% INPUT.Y = INPUT.Y(idx == 0);
% INPUT.Xa(INPUT.MissingInd == 1,:) = NaN;
% 
% %Xa has NaNs where there is missing alternative
% 
% INPUT.Xa = INPUT.Xa(idx == 0,:);

% WZ - to be done later: adjust weights in situation where some cs are missing

%% Estimation

% =========================================================================
% INPUT must contain Xa, priceMat, y (dependent variable; demands) ========
% =========================================================================

LLfun = @(B) LL_mdcev_MATlike(INPUT, EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them, none has to be changed
    LLfun = @(B) LL_mdcev_MATlike(INPUT, EstimOpt,OptimOpt,B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','MDCEV',OptimOpt); % the optimizer rejects trial points without a finite likelihood

if EstimOpt.ConstVarActive == 0
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end
else
    error('MDCEV:ConstraintsUnsupported','Constrained MDCEV optimization is not supported; use BActive with a user-supplied gradient.')
end


%% Output


% save tmp_MNL_output

Results = trial_points('finish','MDCEV',Results,LL);
Results.LL = -LL;
Results.b0_old = b0;

if isfield(EstimOpt,'R2type') == 0
    EstimOpt.R2type = 0;
end

W_task = INPUT.W(:);

Results.LLdetailed = probs_mdcev(INPUT, EstimOpt, Results.bhat);
Results.LLdetailed = Results.LLdetailed.*W_task;

if EstimOpt.HessEstFix == 0 && (isempty(Results.hess) || any(~isfinite(Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1)),'all'))
    % The step with which fminunc differences is zero for a parameter that is exactly 0 (one without effect on the
    % likelihood that started there): NaN. No Hessian at all if an output function of the user stopped the optimizer.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization is missing or not finite, as happens when a parameter has no effect and stays at 0 \n',EstimOpt.HessEstFix)
end
if EstimOpt.HessEstFix == 0 && isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Algorithm,'quasi-newton')
    [~,g] = LLfun(Results.bhat);
    if ~hessian_at_solution(Results,g,EstimOpt.BActive == 1)
        EstimOpt.HessEstFix = 5;
        cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to 5 - the last line search failed and the Hessian retained from the optimization is not that of the solution \n')
    end
end

if EstimOpt.HessEstFix == 1
    if EstimOpt.NumGrad == 0
        [~,Results.jacobian] = probs_mdcev(INPUT,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*W_task;
        Results.jacobian(:,EstimOpt.BActive == 0) = 0;
    else
        f = probs_mdcev(INPUT, EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) W_task.*probs_mdcev(INPUT, EstimOpt,B),W_task.*f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) W_task.*probs_mdcev(INPUT, EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(W_task.*probs_mdcev(INPUT,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for MDCEV \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(W_task.*probs_mdcev(INPUT,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    score = @(B) probs_mdcev(INPUT,EstimOpt,B);
    Results.hess = hessianFromGradient(@(B) vceGradient(score,W_task,B),Results.bhat,EstimOpt.BActive);
end


if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,W_task);
end
% Results.ihess = inv(Results.hess);
EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MDCEV',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,W_task,'MDCEV', ...
    @(B) probs_mdcev(INPUT,EstimOpt,B));
if EstimOpt.Display ~= 0 && Results.diagnostics.MaxNewtonStepSE > .1 % as in MNL
    warning('MDCEV:NotAtMaximum',['The optimizer stopped before the maximum (exit flag %d): a Newton step would still move an estimate by %.2g standard errors. ' ...
        'Do not treat these results as converged; rescale attributes with values in the hundreds or thousands, or use other starting values.'], ...
        Results.exitf,Results.diagnostics.MaxNewtonStepSE)
end
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end


Results.std = sqrt(diag(Results.ihess));

if sum(EstimOpt.BActive == 0) > 0
    Results.std(EstimOpt.BActive == 0) = NaN;
end

Results.std(imag(Results.std) ~= 0) = NaN;
Results.R = [Results.bhat,Results.std,pv(Results.bhat,Results.std)];

EstimOpt.Params = length(b0)-sum(EstimOpt.BActive == 0)+sum(EstimOpt.BLimit == 1);
Results.CrossEntropy = mean(Results.LLdetailed,'all');
R2 = mean(exp(-Results.LLdetailed),'all');

Results.INPUT = INPUT;
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;

Results.DetailsA(1:EstimOpt.NVarA,1) = Results.bhat(1:EstimOpt.NVarA);
Results.DetailsA(1:EstimOpt.NVarA,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];

% mean shifters and alpha/gamma profile
l = EstimOpt.NVarA;
if EstimOpt.NVarM > 0
    Results.DetailsM = [];
    for i=1:EstimOpt.NVarM
        idx = l+EstimOpt.NVarA*(i-1)+1:l+EstimOpt.NVarA*i;
        Results.DetailsM(1:EstimOpt.NVarA,4*i-3) = Results.bhat(idx);
        Results.DetailsM(1:EstimOpt.NVarA,4*i-1:4*i) = ...
            [Results.std(idx),pv(Results.bhat(idx),Results.std(idx))];
    end
    l = l+EstimOpt.NVarM*EstimOpt.NVarA;
end

if EstimOpt.NVarU == 0
    if EstimOpt.Profile == 1 % alpha profile (alphas = 1 - exp(-alphas))
        idx = l+1:l+EstimOpt.NVarP;
        Results.DetailsProfile(1:EstimOpt.NVarP, 1) = 1 - exp(-Results.bhat(idx));
        Tmp = exp(-Results.bhat(idx));
        Results.DetailsProfile(1:EstimOpt.NVarP,3:4) = ...
            [Results.std(idx).*Tmp,pv(1-exp(-Results.bhat(idx)),Results.std(idx).*Tmp)];
    elseif EstimOpt.Profile == 2 % gamma profile (gammas = exp(gammas))
        idx = l+1:l+EstimOpt.NVarP;
        Results.DetailsProfile(1:EstimOpt.NVarP, 1) = exp(Results.bhat(idx));
        Tmp = exp(Results.bhat(idx));
        Results.DetailsProfile(1:EstimOpt.NVarP,3:4) = ...
            [Results.std(idx).*Tmp,pv(exp(Results.bhat(idx)),Results.std(idx).*Tmp)];
    elseif EstimOpt.Profile == 3
        indx = length(unique(EstimOpt.SpecProfile(1,EstimOpt.SpecProfile(1,:) ~= 0)));
        b1 = Results.bhat(l+1:l+EstimOpt.NVarP);
        b2 = b1(indx+1:end);
        b1 = b1(1:indx);
        std1 = Results.std(l+1:l+EstimOpt.NVarP);
        std2 = std1(indx+1:end);
        std1 = std1(1:indx);
    
        Results.DetailsProfile(1:indx, 1) = 1 - exp(-b1);
        Tmp = exp(-b1);
        Results.DetailsProfile(1:indx,3:4) = [std1.*Tmp, pv(1 - exp(-b1), std1.*Tmp)];
        Results.DetailsProfile(indx+1:EstimOpt.NVarP, 1) = exp(b2);
        Tmp = exp(b2);
        Results.DetailsProfile(indx+1:EstimOpt.NVarP, 3:4) = [std2.*Tmp, pv(exp(b2),std2.*Tmp)];
    end
else
    Results.DetailsProfile = [];
    for i=1:EstimOpt.NVarP
        idx = l+(EstimOpt.NVarU+1)*(i-1)+1:l+(EstimOpt.NVarU+1)*i;
        Results.DetailsProfile(1:(EstimOpt.NVarU+1),4*i-3) = Results.bhat(idx);
        Results.DetailsProfile(1:(EstimOpt.NVarU+1),4*i-1:4*i) = ...
            [Results.std(idx),pv(Results.bhat(idx),Results.std(idx))];
    end
end
Results.DetailsScale(1, 1) = exp(Results.bhat(end));
Results.DetailsScale(1, 3:4) = ...
    [Results.std(end)*exp(Results.bhat(end)), ...
     pv(exp(Results.bhat(end)),...
     Results.std(end)*exp(Results.bhat(end)))];

%% Template filling

Template1 = {'DetailsA'};
Template2 = {'DetailsA'};
Names.DetailsA = EstimOpt.NamesA;
Heads.DetailsA = {'';'tb'};
ST = {'DetailsA'};

if EstimOpt.NVarM > 0
    Template1 = [Template1;'DetailsM'];
    Template2 = [Template2;'DetailsM'];
    Names.DetailsM = EstimOpt.NamesA;
    Heads.DetailsM(:,2) = [EstimOpt.NamesM;{'lb'}];
    Heads.DetailsM(1:2,1) = {'Interactions of means';'lc'};
end

Template1 = [Template1;'DetailsProfile'];
Template2 = [Template2;'DetailsProfile'];
if EstimOpt.NVarU == 0
    Names.DetailsProfile = EstimOpt.NamesAlt;
    if EstimOpt.Profile == 1
        Heads.DetailsProfile = {'Coefficients of Alpha-profile'};
    elseif EstimOpt.Profile == 3 % EstimOpt.SpecProfile with both: the alphas come first, then the gammas
        Heads.DetailsProfile = {'Coefficients of Alpha- and Gamma-profile'};
    else
        Heads.DetailsProfile = {'Coefficients of Gamma-profile'};
    end
    Heads.DetailsProfile(2,:) = {'tb'};
    ST = [ST,'DetailsProfile'];
else
    Heads.DetailsProfile(:,2) = [EstimOpt.NamesAlt;{'lb'}];
    Heads.DetailsProfile(1:2,1) = {'Alpha/Gamma profile coef.';'lc'};
    Names.DetailsProfile = [{'Const.'}; EstimOpt.NamesU];
    ST = [ST,'DetailsProfile'];
end
if EstimOpt.NVarP == 0 % no alphas and no gammas to estimate (EstimOpt.SpecProfile of zeros): the table has no such block
    Template1(end,:) = []; Template2(end,:) = []; ST(end) = [];
end


Template1 = [Template1;'DetailsScale'];
Template2 = [Template2;'DetailsScale'];
Names.DetailsScale = {'Scale'};
Heads.DetailsScale = {'Coefficients of scale'};
Heads.DetailsScale(2,:) = {'tb'};
ST = [ST,'DetailsScale'];

%% Header

Head = cell(1,2);
Head(1,1) = {'MDCEV'};
Head(1,2) = {'in preference-space'}; % Probably not needed

%% Footer
EstimOpt.NObs = EstimOpt.NP*EstimOpt.NCT; % May need to be changed if there are missing obs.

Results.stats = [Results.LL; NaN; NaN; R2; ((2*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.Params];
Tail = cell(16,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:16,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Optimization method';'Gradient';'Hessian'};
Tail(3:11,2) = num2cell(Results.stats);

if any(INPUT.W ~= 1)
    Tail(13,2) = {'weighted maximum likelihood'};
else
    Tail(13,2) = {'maximum likelihood'};
end

Tail(14,2) = {OptimOpt.Algorithm;};

if strcmp(OptimOpt.GradObj,'on')
    if EstimOpt.NumGrad == 0
        Tail(15,2) = {'user-supplied, analytical'};
    else
        Tail(15,2) = {['user-supplied, numerical ',num2str(OptimOpt.FinDiffType)]};
    end
else
    Tail(15,2) = {['built-in, ',num2str(OptimOpt.FinDiffType)]};
end

if isequal(OptimOpt.Algorithm,'quasi-newton')
    outHessian='off, ';
    switch EstimOpt.HessEstFix
        case 0
            outHessian = [outHessian,'retained from optimization'];
        case 1
            outHessian = [outHessian,'ex-post calculated using BHHH'];
        case 2
            outHessian = [outHessian,'ex-post calculated using high-precision BHHH'];
        case 3
            outHessian = [outHessian,'ex-post calculated numerically'];
        case 4
            outHessian = [outHessian,'ex-post calculated analytically'];
        case 5
            outHessian = [outHessian,'central differences of analytical gradient'];
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        if ~isfield(EstimOpt,'ApproxHess') || EstimOpt.ApproxHess == 1
            outHessian = 'user-supplied, BHHH, ';
        else
            outHessian = 'user-supplied, BHHH, '; % LL_mdcev_MATlike supplies BHHH whatever ApproxHess says
        end
    else
        outHessian = ['built-in, ',num2str(OptimOpt.HessUpdate),', '];
    end
    switch EstimOpt.HessEstFix
        case 0
            outHessian = [outHessian,'retained from optimization'];
        case 1
            outHessian = [outHessian,'ex-post calculated using BHHH'];
        case 2
            outHessian = [outHessian,'ex-post calculated using high-precision BHHH'];
        case 3
            outHessian = [outHessian,'ex-post calculated numerically'];
        case 4
            outHessian = [outHessian,'ex-post calculated analytically'];
        case 5
            outHessian = [outHessian,'central differences of analytical gradient'];
    end
end

Tail(16,2) = {outHessian};

% Hessian quality diagnostics printed next to the 'Hessian' row and saved in
% the .xlsx output; the same numbers are in Results.diagnostics
if exist('DiagnosticsTail','var') && ~isempty(DiagnosticsTail)
    Tail = [Tail; DiagnosticsTail];
end


%%  Print to screen and .xlsx

if EstimOpt.Display ~= 0
    Results.Dist = -ones(EstimOpt.NVarA,1);
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    else % older Tools
        Results.R_out = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    end
end
end

function g = vceGradient(fun,W,b)
[~,j] = fun(b);
g = sum(j.*W,1)';
end

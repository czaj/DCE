function Results = MMDCEV(INPUT,Results_old, EstimOpt,OptimOpt)
% MMDCEV creates Mixed Multiple Discrete-Continuous Extreme Value model.
%
% Syntax:   MMDCEV(INPUT,Results_old,EstimOpt,OptimOpt)
%           Results_old.MDCEV gives the starting values with FullCov = 0, Results_old.MMDCEV_d with FullCov = 1
%
% Inputs:
%    INPUT - clean, updated INPUT data from DataCleanDCE_MDCEV (Y - quantities, priceMat, I, Xa; optional Xu, Xm, W)
%    EstimOpt - Estimation Options (check below)
%    OptimOpt - Optimizer Options define how algorithms converges to the final result. They are set by default based on provided EstimOpt in DataCleanDCE, however, they are subject to change.
%    Results_old - here one can provide old results to use as starting
%    values
%
% The model, the data, the options that are not listed here (Dist, FullCov, Profile, SpecProfile, BActive, draws, names) and
% the order of the parameters are described in VCE/README.md.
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
% o	4 - use analytical Hessian (not available for MMDCEV: changed to 3),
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
%    EstimOpt.FullCov = 0; Results.MMDCEV_d = MMDCEV(INPUT,Results,EstimOpt,OptimOpt);
%    EstimOpt.FullCov = 1; Results.MMDCEV = MMDCEV(INPUT,Results,EstimOpt,OptimOpt);
%


% save tmp_MNL
% return

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];

if nargin == 3
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct;
elseif nargin < 4
    error('MMDCEV:Arguments','Too few input arguments for MMDCEV(INPUT,Results_old,EstimOpt,OptimOpt)')
end
if isobject(OptimOpt) && isprop(OptimOpt,'HessianFcn') && isequal(OptimOpt.HessianFcn,'objective')
    OptimOpt.Hessian = 'user-supplied'; % the earlier name of the same setting, which is read below and in LL_mmdcev_MATlike
end

EstimOpt.NVarA = size(INPUT.Xa,2);
NVarA = EstimOpt.NVarA;


%% Check data and inputs

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if isfield(EstimOpt,'Display') == 0
    EstimOpt.Display = 1;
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
    error('MMDCEV:Weights','INPUT.W must contain 1, NP, NP*NCT, or NP*NCT*NAlt values.')
else
    INPUT.W = INPUT.W(:);
end
if isfield(INPUT,'I') && ~isempty(INPUT.I)
    if numel(INPUT.I) == EstimOpt.NP
        INPUT.I = repelem(INPUT.I(:),EstimOpt.NCT);
    elseif numel(INPUT.I) == EstimOpt.NAlt*NTasks
        INPUT.I = INPUT.I(1:EstimOpt.NAlt:end);
    elseif numel(INPUT.I) ~= NTasks
        error('MMDCEV:Income','INPUT.I must contain NP, NP*NCT, or NP*NCT*NAlt values.')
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
    
    if any(INPUT.W ~= 1)
        cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','Mixed MDCEV model...\n');
    else
        disp('Estimating Mixed MDCEV model ...')
    end
    
    disp('in preference-space ...')
end
if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if EstimOpt.FullCov ~= 0 && isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    error('MMDCEV:Correlated','Correlations of some of the coefficients only (EstimOpt.Correlated) are possible in MXL and HMXL with EstimOpt.FullCov = 1.')
end

EstimOpt = dceSimulationDefaults(EstimOpt);
if isfield(EstimOpt,'Seed1') == 0
    EstimOpt.Seed1 = 179424673;
end
if isfield(EstimOpt,'RealMin') == 0
    EstimOpt.RealMin = 0;
end
if ~isfield(EstimOpt,'NumGrad') || isempty(EstimOpt.NumGrad)
    EstimOpt.NumGrad = 0;
end
if ~isfield(EstimOpt,'ApproxHess') || isempty(EstimOpt.ApproxHess)
    EstimOpt.ApproxHess = 1;
end
if isfield(EstimOpt,'NSdSim') == 0
    EstimOpt.NSdSim = 10000;
end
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

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,EstimOpt.NVarA);
    cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality \n')
else
    if isscalar(EstimOpt.Dist)
        EstimOpt.Dist = EstimOpt.Dist.*ones(1,EstimOpt.NVarA); % needed?
    elseif length(EstimOpt.Dist) == EstimOpt.NVarA
        EstimOpt.Dist = EstimOpt.Dist(:)';
    else
        error('MMDCEV:Dist','Incorrect no. of random parameters'' distributions provided')
    end
end
if EstimOpt.Display ~= 0
    disp(['Random parameters distributions: ',num2str(EstimOpt.Dist),' (-1 - constant, 0 - normal, 1 - lognormal)'])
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

if isfield(EstimOpt,'NamesU') == 0 || isempty(EstimOpt.NamesU) || length(EstimOpt.NamesU) ~= EstimOpt.NVarU
    EstimOpt.NamesU = (1:EstimOpt.NVarU)';
    EstimOpt.NamesU = cellstr(num2str(EstimOpt.NamesU));
elseif size(EstimOpt.NamesU,1) ~= EstimOpt.NVarU
    EstimOpt.NamesU = EstimOpt.NamesU';
end

if isfield(EstimOpt,'NamesM') == 0 || isempty(EstimOpt.NamesM) || length(EstimOpt.NamesM) ~= EstimOpt.NVarM
    EstimOpt.NamesM = (1:EstimOpt.NVarM)';
    EstimOpt.NamesM = cellstr(num2str(EstimOpt.NamesM));
elseif size(EstimOpt.NamesM,1) ~= EstimOpt.NVarM
    EstimOpt.NamesM = EstimOpt.NamesM';
end


% Alpha and gamma parameters
EstimOpt.NVarP = length(unique(EstimOpt.SpecProfile(1,EstimOpt.SpecProfile(1,:) ~= 0))) + length(unique(EstimOpt.SpecProfile(2,EstimOpt.SpecProfile(2,:) ~= 0)));

if isfield(EstimOpt,'NamesAlt') == 0 || isempty(EstimOpt.NamesAlt) || length(EstimOpt.NamesAlt) ~= EstimOpt.NVarP
    EstimOpt.NamesAlt = (1:EstimOpt.NVarP)';
    EstimOpt.NamesAlt = cellstr(num2str(EstimOpt.NamesAlt));
elseif size(EstimOpt.NamesAlt,1) ~= EstimOpt.NVarP
    EstimOpt.NamesAlt = EstimOpt.NamesAlt';
end

EstimOpt.indx1 = [];
EstimOpt.indx2 = [];
if EstimOpt.NumGrad == 0 && EstimOpt.FullCov == 1
    for i = 1:NVarA
        EstimOpt.indx1 = [EstimOpt.indx1,i:NVarA];
        EstimOpt.indx2 = [EstimOpt.indx2,i*ones(1,NVarA+1-i)];
    end
end

%% Starting values
if EstimOpt.FullCov == 0
    expectedN = (2+EstimOpt.NVarM)*EstimOpt.NVarA + EstimOpt.NVarP*(1+EstimOpt.NVarU) + 1;
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,expectedN,'MMDCEV_d',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'MMDCEV_d')
        if isfield(Results_old.MMDCEV_d,'b0')
            start = Results_old.MMDCEV_d.b0;
        elseif isfield(Results_old.MMDCEV_d,'b0_old') && isempty(bBackup)
            start = Results_old.MMDCEV_d.b0_old;
        else
            start = [];
        end
        if numel(start) == expectedN
            b0 = start(:);
            if EstimOpt.Display ~= 0
                disp('Using provided MMDCEV_d starting values')
            end
        elseif ~isempty(start) && EstimOpt.Display ~= 0
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if (isfield(Results_old,'MDCEV') && isfield(Results_old.MDCEV,'bhat') && length(Results_old.MDCEV.bhat) == (EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarP*(1+EstimOpt.NVarU) + 1))
            if EstimOpt.Display ~= 0
                disp('Using MDCEV for starting values')
            end
            b0 = [Results_old.MDCEV.bhat(1:EstimOpt.NVarA); 0.1*ones(EstimOpt.NVarA,1); Results_old.MDCEV.bhat(EstimOpt.NVarA+1:end)];
            if sum(EstimOpt.Dist == 1) > 0 % lognormal: the parameter is the mean of the logarithm of the coefficient (as MXL does with the MNL estimates)
                if any(b0(EstimOpt.Dist == 1) <= 0)
                    cprintf(rgb('DarkOrange'),'WARNING: MDCEV estimates of log-normally distributed parameters are not positive - using arbitrary starting values (the sign of the attribute may need to be reversed) \n')
                    b0(b0(1:size(EstimOpt.Dist,2)) <= 0 & EstimOpt.Dist' == 1) = 1.01;
                end
                b0(EstimOpt.Dist == 1) = log(b0(EstimOpt.Dist == 1));
            end
        else
            error('MMDCEV:StartingValues','No starting values - Estimate MDCEV first')
        end   
    end

    if sum(EstimOpt.Dist == -1) > 0 % Fixed
        indx = find(EstimOpt.Dist == -1);
        b0(indx+EstimOpt.NVarA) = 0;   % second parameters equal to 0 (variances as default)
    end

else
    expectedN = EstimOpt.NVarA*(1+EstimOpt.NVarM) + sum(1:EstimOpt.NVarA) + EstimOpt.NVarP*(1+EstimOpt.NVarU) + 1;
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,expectedN,'MMDCEV',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'MMDCEV')
        if isfield(Results_old.MMDCEV,'b0')
            start = Results_old.MMDCEV.b0;
        elseif isfield(Results_old.MMDCEV,'b0_old') && isempty(bBackup)
            start = Results_old.MMDCEV.b0_old;
        else
            start = [];
        end
        if numel(start) == expectedN
            b0 = start(:);
            if EstimOpt.Display ~= 0
                disp('Using provided MMDCEV starting values')
            end
        elseif ~isempty(start) && EstimOpt.Display ~= 0
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if (isfield(Results_old,'MMDCEV_d') && isfield(Results_old.MMDCEV_d,'bhat') && length(Results_old.MMDCEV_d.bhat) == ((2+EstimOpt.NVarM)*EstimOpt.NVarA + EstimOpt.NVarP*(1+EstimOpt.NVarU) + 1))
            if EstimOpt.Display ~= 0
                disp('Using MMDCEV_d for starting values')
            end
            vc_tmp = abs(diag(Results_old.MMDCEV_d.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2)));
            b0 = [Results_old.MMDCEV_d.bhat(1:EstimOpt.NVarA); vc_tmp(tril(ones(size(vc_tmp))) == 1); Results_old.MMDCEV_d.bhat(2*EstimOpt.NVarA+1:end)];
        else
            error('MMDCEV:StartingValues','No starting values - Estimate MMDCEV_d first')
        end   
    end
end


%% Optimization Options

if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive(:) == 0) == 0
    EstimOpt.BActive = ones(1,length(b0));
else
    EstimOpt.BActive = EstimOpt.BActive(:)';
    if length(EstimOpt.BActive) ~= length(b0) % before the entries of fixed coefficients are set below
        error('MMDCEV:BActive','EstimOpt.BActive has %d elements, the model has %d parameters.',length(EstimOpt.BActive),length(b0))
    end
end

if sum(EstimOpt.Dist == -1) > 0
    if EstimOpt.FullCov == 0
        EstimOpt.BActive(NVarA+find(EstimOpt.Dist == -1)) = 0;
    elseif EstimOpt.FullCov == 1
        Vt = tril(ones(NVarA));
        Vt(EstimOpt.Dist == -1,:) = 0;
        Vt(:,EstimOpt.Dist == -1) = 0;
        EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA)) = EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA)).*(Vt(tril(ones(size(Vt)))~=0)');
        b0(NVarA+find(Vt(tril(ones(size(Vt)))~=0) == 0)) = 0; % loadings of fixed coefficients are zero in the model, whatever the starting values (as their standard deviations with FullCov = 0)
        fixed = EstimOpt.Dist(:) == -1;
        fixedLoadings = tril(fixed | fixed');
        cholActive = EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA));
        assert(all(cholActive(fixedLoadings(tril(true(NVarA)))) == 0), ...
            'Fixed random parameters must have zero Cholesky loadings.')
    end
end

if isfield(EstimOpt,'ConstVarActive') == 0 || isempty(EstimOpt.ConstVarActive)
    EstimOpt.ConstVarActive = 0;
end    

if EstimOpt.ConstVarActive ~= 0 % stop before the lines that read fminunc options: DataCleanDCE_MDCEV has prepared fmincon ones
    error('MMDCEV:ConstraintsUnsupported','Constrained MMDCEV optimization is not supported; use BActive with a user-supplied gradient.')
end

if EstimOpt.ConstVarActive == 1
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        error ('Are there any constraints on model parameters (EstimOpt.ConstVarActive)? Constraints not provided (EstimOpt.BActive).')
    elseif length(b0) ~= length(EstimOpt.BActive)
        error('Check no. of constraints')
    end
    disp(['Initial values: ' mat2str(b0',2)])
    disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
else
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        EstimOpt.BActive = ones(1,length(b0));
        if EstimOpt.Display ~= 0
            disp(['Initial values: ' mat2str(b0',2)])
        end
    else
        if EstimOpt.Display ~= 0
            disp(['Initial values: ' mat2str(b0',2)])
            disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
        end
    end
end

if isfield(EstimOpt,'HessEstFix') == 0 || isempty(EstimOpt.HessEstFix)
    EstimOpt.HessEstFix = 5; % as in the DataClean functions
end 
if isfield(EstimOpt,'RobustStd') && ~isempty(EstimOpt.RobustStd) && EstimOpt.RobustStd ~= 0
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Robust standard errors (EstimOpt.RobustStd) are not available in MMDCEV - the standard errors come from the Hessian chosen with EstimOpt.HessEstFix \n')
    end
    EstimOpt.RobustStd = 0;
end
%INPUT.W = ones(EstimOpt.NP,1); % Weights not supported for now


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
                cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ') % LL_mmdcev_MATlike supplies BHHH whatever ApproxHess says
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

%% Generate pseudo-random draws from standard normal distribution
err_mtx = generateRandomDraws(EstimOpt);

% set column value to 0 for constant parameters
err_mtx(:,EstimOpt.Dist == -1) = 0;
INPUT.err = err_mtx';
%% Restucturing Data 

INPUT.Y = reshape(INPUT.Y, [EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP]);
INPUT.priceMat = reshape(INPUT.priceMat, [EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP]);
if any(~isfinite(INPUT.Y(:))) || any(INPUT.Y(:) < 0) || any(sum(INPUT.Y > 0,1) == 0)
    error('MMDCEV:Quantities','INPUT.Y must be finite, non-negative, and contain at least one consumed good per task.')
end
if any(~isfinite(INPUT.priceMat(:))) || any(INPUT.priceMat(:) <= 0)
    error('MMDCEV:Prices','INPUT.priceMat must contain finite, strictly positive prices.')
end

INPUT.Xa = reshape(INPUT.Xa,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP, EstimOpt.NVarA]);
INPUT.Xa = permute(INPUT.Xa,[1 3 2]);

if EstimOpt.NVarU > 0
    if size(INPUT.Xu,1) == EstimOpt.NAlt*NTasks && ~isequaln(INPUT.Xu,repelem(INPUT.Xu(1:EstimOpt.NAlt:end,:),EstimOpt.NAlt,1))
        cprintf(rgb('DarkOrange'), 'WARNING: INPUT.Xu varies between the alternatives of a choice task - the values of the first alternative of each task are used \n')
    end
    INPUT.Xu = INPUT.Xu(1:EstimOpt.NAlt:end,:);
    INPUT.Xu = [ones(size(INPUT.Xu,1),1), INPUT.Xu];
end

if EstimOpt.NVarM > 0
    if size(INPUT.Xm,1) == EstimOpt.NAlt*NTasks && ~isequaln(INPUT.Xm,repelem(INPUT.Xm(1:EstimOpt.NAlt*EstimOpt.NCT:end,:),EstimOpt.NAlt*EstimOpt.NCT,1))
        cprintf(rgb('DarkOrange'), 'WARNING: INPUT.Xm varies within respondents - the values of the first row of each respondent are used for all of his or her choice tasks \n')
    end
    INPUT.Xm = INPUT.Xm(1:EstimOpt.NAlt*EstimOpt.NCT:end,:)'; % NVarM x NP
end

%% Estimation

% =========================================================================
% INPUT must contain Xa, priceMat, y (dependent variable; demands) ========
% =========================================================================

LLfun = @(B) LL_mmdcev_MATlike(INPUT, EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them, none has to be changed
    LLfun = @(B) LL_mmdcev_MATlike(INPUT, EstimOpt,OptimOpt,B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','MMDCEV',OptimOpt); % the optimizer rejects trial points without a finite likelihood

if EstimOpt.ConstVarActive == 0
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end
else
    error('MMDCEV:ConstraintsUnsupported','Constrained MMDCEV optimization is not supported; use BActive with a user-supplied gradient.')
end


%% Output


% save tmp_MNL_output

Results = trial_points('finish','MMDCEV',Results,LL);
Results.LL = -LL;
Results.b0_old = b0;

if isfield(EstimOpt,'R2type') == 0
    EstimOpt.R2type = 0;
end

Results.LLdetailed = probs_mmdcev(INPUT, EstimOpt, Results.bhat);
W_NP = reshape(INPUT.W,EstimOpt.NCT,[])';
W_NP = W_NP(:,1);
Results.LLdetailed = Results.LLdetailed.*W_NP;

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
        [~,Results.jacobian] = probs_mmdcev(INPUT,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*W_NP;
        Results.jacobian(:,EstimOpt.BActive == 0) = 0;
    else
        f = probs_mmdcev(INPUT, EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) -probs_mmdcev(INPUT, EstimOpt,B),-f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        Results.jacobian = Results.jacobian.*W_NP;
    end
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) -W_NP.*probs_mmdcev(INPUT, EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(W_NP.*probs_mmdcev(INPUT,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for MMDCEV \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(W_NP.*probs_mmdcev(INPUT,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    score = @(B) probs_mmdcev(INPUT,EstimOpt,B);
    Results.hess = hessianFromGradient(@(B) vceGradient(score,W_NP,B),Results.bhat,EstimOpt.BActive);
end


if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,W_NP);
end
% Results.ihess = inv(Results.hess);

EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MMDCEV',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,W_NP,'MMDCEV', ...
    @(B) probs_mmdcev(INPUT,EstimOpt,B));
if EstimOpt.Display ~= 0 && Results.diagnostics.MaxNewtonStepSE > .1 % as in MNL
    warning('MMDCEV:NotAtMaximum',['The optimizer stopped before the maximum (exit flag %d): a Newton step would still move an estimate by %.2g standard errors. ' ...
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
Results.CrossEntropy = mean(Results.LLdetailed/EstimOpt.NCT,'all');
R2 = mean(exp(-Results.LLdetailed/EstimOpt.NCT),'all');

Results.INPUT = rmfield(INPUT,'err'); % draws are reproducible from EstimOpt and need not bloat saved results
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;

Results.DetailsA(1:EstimOpt.NVarA,1) = Results.bhat(1:EstimOpt.NVarA);
Results.DetailsA(1:EstimOpt.NVarA,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
if EstimOpt.FullCov == 0
    Results.DetailsV(1:EstimOpt.NVarA,1) = abs(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2));
    Results.DetailsV(1:EstimOpt.NVarA,3:4) = ...
        [Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2), ...
         pv(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2), ...
         Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2))];
    l = 2*EstimOpt.NVarA;
else
    Results.DetailsV = ...
        sdtri(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2), ...
              Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2, ...
                            EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2), ...
              EstimOpt);
    Results.DetailsV = [Results.DetailsV(:,1),zeros(EstimOpt.NVarA,1),Results.DetailsV(:,2:3)];
    cholIdx = EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2;
    Results.chol = [Results.bhat(cholIdx),Results.std(cholIdx), ...
        pv(Results.bhat(cholIdx),Results.std(cholIdx))];
    Results.DetailsVcov = tril(ones(EstimOpt.NVarA));
    Results.DetailsVcov(Results.DetailsVcov == 1) = Results.chol(:,1);
    Results.DetailsVcov = Results.DetailsVcov*Results.DetailsVcov';
    Results.DetailsVcor = corrcov(Results.DetailsVcov);
    l = EstimOpt.NVarA*(EstimOpt.NVarA+3)/2; 
end
% alphas or gammas
if EstimOpt.NVarM > 0
    Results.DetailsM = [];
    for i=1:EstimOpt.NVarM
        Results.DetailsM(1:EstimOpt.NVarA, 4*i-3) = Results.bhat(l+EstimOpt.NVarA*(i-1)+1:l+EstimOpt.NVarA*i);
        Results.DetailsM(1:EstimOpt.NVarA, 4*i-1:4*i) = [Results.std(l+EstimOpt.NVarA*(i-1)+1:l+EstimOpt.NVarA*i), pv(Results.bhat(l+EstimOpt.NVarA*(i-1)+1:l+EstimOpt.NVarA*i), Results.std(l+EstimOpt.NVarA*(i-1)+1:l+EstimOpt.NVarA*i))];
    end
    l = l+EstimOpt.NVarM*EstimOpt.NVarA;
end
if EstimOpt.NVarU == 0
    if EstimOpt.Profile == 1 % alpha profile (alphas = 1 - exp(-alphas))
        idx = l+1:l+EstimOpt.NVarP;
        Results.DetailsProfile(1:EstimOpt.NVarP, 1) = 1-exp(-Results.bhat(idx));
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
        Results.DetailsProfile(1:(EstimOpt.NVarU+1),4*i-3) = Results.bhat(l+(EstimOpt.NVarU+1)*(i-1)+1:l+(EstimOpt.NVarU+1)*(i));
        Results.DetailsProfile(1:(EstimOpt.NVarU+1),4*i-1:4*i) = ...
            [Results.std(l+(EstimOpt.NVarU+1)*(i-1)+1:l+(EstimOpt.NVarU+1)*(i)), ...
             pv(Results.bhat(l+(EstimOpt.NVarU+1)*(i-1)+1:l+(EstimOpt.NVarU+1)*(i)), ...
             Results.std(l+(EstimOpt.NVarU+1)*(i-1)+1:l+(EstimOpt.NVarU+1)*(i)))];
    end
end
Results.DetailsScale(1, 1) = exp(Results.bhat(end));
Results.DetailsScale(1, 3:4) = ...
    [Results.std(end)*exp(Results.bhat(end)), ...
     pv(exp(Results.bhat(end)),...
     Results.std(end)*exp(Results.bhat(end)))];

%% Template filling

% Template1 = {'DetailsA'};
% Template2 = {'DetailsA'};
% Names.DetailsA = EstimOpt.NamesA;
% Heads.DetailsA = {'';'tb'};

Template1 = {'DetailsA','DetailsV'};
Template2 = {'DetailsA','DetailsV'};
Names.DetailsA = EstimOpt.NamesA;
Heads.DetailsA = {'Means';'tc'};
Heads.DetailsV = {'Standard Deviations';'lb'};
if EstimOpt.NVarM > 0
    Template1 = [Template1,'DetailsM'];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'DetailsM'};
    Template2 = [Template2;Temp];
    Heads.DetailsM(:,2) = [EstimOpt.NamesM;{'lb'}];
    Heads.DetailsM(1:2,1) = {'Interactions of means';'lc'};
end

Temp = cell(1,size(Template2,2));
Temp(1,1) = {'DetailsProfile'};
Template2 = [Template2;Temp];
Temp = cell(1,size(Template1,2));
Temp(1,1) = {'DetailsProfile'};
Template1 = [Template1;Temp];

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
%      ST = [ST,'DetailsProfile'];
else
    Heads.DetailsProfile(:,2) = [EstimOpt.NamesAlt;{'lb'}];
    Heads.DetailsProfile(1:2,1) = {'Alpha/Gamma profile coef.';'lc'};
    Names.DetailsProfile = [{'Const.'}; EstimOpt.NamesU];
%      ST = [ST,'DetailsProfile'];
end
ST = {'DetailsProfile'};
if EstimOpt.NVarP == 0 % no alphas and no gammas to estimate (EstimOpt.SpecProfile of zeros): the table has no such block
    Template1(end,:) = []; Template2(end,:) = []; ST = {};
end

Temp = cell(1,size(Template2,2));
Temp(1,1) = {'DetailsScale'};
Template2 = [Template2;Temp];
Temp = cell(1,size(Template1,2));
Temp(1,1) = {'DetailsScale'};
Template1 = [Template1;Temp];

Names.DetailsScale = {'Scale'};
Heads.DetailsScale = {'Coefficients of scale'};
Heads.DetailsScale(2,:) = {'tb'};
ST = [ST;{'DetailsScale'}];

%% Header

Head = cell(1,2);
if EstimOpt.FullCov == 0
    Head(1,1) = {'Mixed MDCEV_d'};
else
    Head(1,1) = {'Mixed MDCEV'};
end
Head(1,2) = {'in preference-space'}; % Probably not needed

%% Footer
EstimOpt.NObs = EstimOpt.NP*EstimOpt.NCT; % May need to be changed if there are missing obs.

Results.stats = [Results.LL; NaN; NaN; R2; ((2*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.Params];
Tail = cell(17,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:17,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Simulation with';'Optimization method';'Gradient';'Hessian'};
Tail(3:11,2) = num2cell(Results.stats);

if any(INPUT.W ~= 1)
    Tail(13,2) = {'weighted simulated maximum likelihood'};
else
    Tail(13,2) = {'simulated maximum likelihood'};
end

switch EstimOpt.Draws
    case 1
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','pseudo-random draws']};
    case 2
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Latin Hypercube Sampling draws']};
    case  3
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Halton draws (skip = ',num2str(EstimOpt.HaltonSkip),'; leap = ',num2str(EstimOpt.HaltonLeap),')']};
    case 4
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Halton draws with reverse radix scrambling (skip = ',num2str(EstimOpt.HaltonSkip),'; leap = ',num2str(EstimOpt.HaltonLeap),')']};
    case 5
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Sobol draws (skip = ',num2str(EstimOpt.HaltonSkip),'; leap = ',num2str(EstimOpt.HaltonLeap),')']};
        Tail{14,2} = [Tail{14,2} '; layout = ' char(EstimOpt.SobolLayout)];
    case 6
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Sobol draws with random linear scramble and random digital shift (skip = ',num2str(EstimOpt.HaltonSkip),'; leap = ',num2str(EstimOpt.HaltonLeap),')']};
        Tail{14,2} = [Tail{14,2} '; layout = ' char(EstimOpt.SobolLayout)];
    case 7
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','modified Latin hypercube (MLHS) draws']};
end

Tail(15,2) = {OptimOpt.Algorithm;};

if strcmp(OptimOpt.GradObj,'on')
    if EstimOpt.NumGrad == 0
        Tail(16,2) = {'user-supplied, analytical'};
    else
        Tail(16,2) = {['user-supplied, numerical ',num2str(OptimOpt.FinDiffType)]};
    end
else
    Tail(16,2) = {['built-in, ',num2str(OptimOpt.FinDiffType)]};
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
            outHessian = 'user-supplied, BHHH, '; % LL_mmdcev_MATlike supplies BHHH whatever ApproxHess says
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

Tail(17,2) = {outHessian};

% Hessian quality diagnostics printed next to the 'Hessian' row and saved in
% the .xlsx output; the same numbers are in Results.diagnostics
if exist('DiagnosticsTail','var') && ~isempty(DiagnosticsTail)
    Tail = [Tail; DiagnosticsTail];
end


%%  Print to screen and .xlsx

if EstimOpt.Display ~= 0
     Results.Dist = EstimOpt.Dist;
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

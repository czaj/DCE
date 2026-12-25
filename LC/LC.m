function Results = LC(INPUT,Results_old,EstimOpt,OptimOpt)
% LC creates Latent Class Model.
%
% Syntax:   LC(INPUT,EstimOpt,OptimOpt)
%           LC(INPUT,Results_old,EstimOpt,OptimOpt)
%
% Inputs:
%    INPUT - clean, updated INPUT data from DataCleanDCE
%    EstimOpt - Estimation Options (check below)
%    OptimOpt - Optimizer Options define how algorithms converges to the final result. They are set by default based on provided EstimOpt in DataCleanDCE, however, they are subject to change.
%    Results_old - here one can provide old results to use as starting
%    values
%
% EstimOpt Options:
% Set them by e.g. EstimOpt.ProjectName = 'Project'
%
% LC model assumes that parameter vectors are distributed among individuals with discrete distribution. The analyst does not know from the data which observation is in which class, hence the name latent classes:
% •	NClass = 2; number of latent classes
% •	NamesC – names of the covariates of class membership (INPUT.Xc)
% •	BActiveClass = vector of 1 (one entry per attribute); set an entry to 0 to make the parameter of that attribute equal in all classes
% •	ClassScores = 0; set to 1 for Results.ClassScores (NP x NClass), the posterior class probabilities of each respondent
% •	EM = 0; set to 1 to run the EM algorithm (at most EMMaxIter = 1000 iterations) before the optimizer; EMPolishMaxIter limits the optimizer afterwards
% INPUT.Xc holds covariates of class membership, INPUT.Xs covariates of scale. Order of the parameters: attributes of all classes (with BActiveClass
% those of class 1, then the free ones of each later class), covariates of scale of all classes, class membership of classes 1 to NClass-1.
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; LC in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
% •	WTP_matrix – with two or more monetary attributes: which of them is used for each of the other attributes
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% •	NamesS – Names of variables of Scale
%
% Numbers of variables are set automatically; you can check them in the following fields:
% o	NVarA - Number of attributes
% o	NVarS - Number of covariates of scale
%
%
% Parameters options:
% •	BActive = vector of 1; set an entry to 0 to fix that parameter at its starting value
% •	ConstVarActive = 0; set to 1 before DataCleanDCE to hold the parameters with BActive = 0 through constrained optimization (fmincon)
%
%
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; no other value has an effect: a Hessian supplied to the optimizer (OptimOpt.Hessian = 'user-supplied') is always BHHH
% •	RobustStd = 0; by default not using robust standard errors, set to 1 to use them
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options:
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed to 5, or to 3 without an analytical gradient, with a message,
%   where the optimizer keeps none that gives valid standard errors: numerical gradient, ConstVarActive = 1, L-BFGS, a stop by OutputFcn, a free parameter that is exactly 0, a Hessian of another point after a failed line search,
%   weights with a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once,
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian: many evaluations of the log-likelihood with extrapolation, slow,
% o	4 - use analytical Hessian (not available; falls back to 3),
% o	5 - use central differences at the solution, of the analytical gradient or, with a numerical gradient, of the log-likelihood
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
%
% LC uses no simulation draws (Draws, NRep and the seeds have no effect). The random multipliers of starting values from MNL and the
% standard errors of the average class probabilities take numbers from MATLAB's random stream: set it (rng) for identical results.
%
% •	RealMin = 0; 1 does not let a probability fall below realmin
% •	NSdSim = 1e4; number of draws for the standard errors of the average class probabilities
%
%
% Precision:
% •	eps = 1.e-6; overall precision level
% •	Otherwise:
% o	FunctionTolerance - df / gradient precision level
% o	StepTolerance - step precision level
% o	OptimalityTolerance - dB precision level
%
%
% Example:
%    Results.LC = LC(INPUT,Results,EstimOpt,OptimOpt);
%


% save tmp_LC
% return

tic


Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];

%% Check data and inputs

if nargin < 3 % check no. of inputs
    error('Too few input arguments for LC(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % LC(INPUT,EstimOpt,OptimOpt), without earlier results
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end
NSdSim = EstimOpt.NSdSim;

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if isfield(EstimOpt,'Display') == 0
    EstimOpt.Display = 1;
end

if isfield(EstimOpt,'NClass') == 0
    cprintf(rgb('DarkOrange'),'WARNING: Number of latent classes not specified - assuming 2 classes. \n')
    EstimOpt.NClass = 2;
end
if ~isscalar(EstimOpt.NClass) || EstimOpt.NClass < 2 || EstimOpt.NClass ~= round(EstimOpt.NClass)
    error('LC:NClass','EstimOpt.NClass must be an integer of at least 2 (it is %s) - a model with one class is MNL',mat2str(EstimOpt.NClass))
end
if ~isscalar(EstimOpt.HessEstFix) || ~ismember(EstimOpt.HessEstFix,0:5)
    error('LC:HessEstFix','EstimOpt.HessEstFix must be 0, 1, 2, 3, 4 or 5 (it is %s)',mat2str(EstimOpt.HessEstFix))
end

if EstimOpt.Display == 1
    disp(' ');
    disp('__________________________________________________________________________________________________________________');
    disp(' ');
end
if EstimOpt.Display == 1
    if any(INPUT.W ~= 1)
        cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','LC model with '); cprintf('Black',num2str(EstimOpt.NClass)); cprintf('Black',' classes ...\n');
    else
        disp(num2str(EstimOpt.NClass,'Estimating LC model with %1.0f classes ...'))
    end
end

if isfield(EstimOpt,'WTP_space') == 0
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0
    EstimOpt.WTP_matrix = [];
end

if EstimOpt.Display == 1
    if EstimOpt.WTP_space > 0
        disp('in WTP-space.')
    else
        disp('in preference-space.')
    end
end

if isfield(INPUT,'Xc') == 0 || numel(INPUT.Xc) == 0
    INPUT.Xc = ones(size(INPUT.Y,1),1);
else
    INPUT.Xc = [ones(size(INPUT.Y,1),1),INPUT.Xc];
end
EstimOpt.NVarC = size(INPUT.Xc,2); % no. of variables explaining class probabilities

if isfield(INPUT,'Xs') == 0 || numel(INPUT.Xs) == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarS = size(INPUT.Xs,2); % no. of variables explaining class probabilities

if isfield(INPUT,'Xm') && size(INPUT.Xm,2) > 0
    cprintf(rgb('DarkOrange'),'WARNING: Covariates of means (INPUT.Xm) are not available in the LC model and are not used \n')
end

if isfield(EstimOpt,'ClassScores') == 0
    EstimOpt.ClassScores = 0;
end

if EstimOpt.WTP_space > 0
    if isfield(EstimOpt,'WTP_matrix') == 0
        WTP_att = (EstimOpt.NVarA - EstimOpt.WTP_space)/EstimOpt.WTP_space;
        if rem(WTP_att,1) ~= 0
            error('EstimOpt.WTP_matrix associating attributes with cost parameters not provided')
        else
            if EstimOpt.WTP_space > 1
                disp(['EstimOpt.WTP_matrix associating attributes with cost parameters not provided - assuming equal shares for each of the ',num2str(EstimOpt.WTP_space),' monetary attributes'])
            end
            EstimOpt.WTP_matrix = EstimOpt.NVarA - EstimOpt.WTP_space + kron(1:EstimOpt.WTP_space,ones(1,WTP_att));
        end
    elseif size(EstimOpt.WTP_matrix,2) ~= EstimOpt.NVarA - EstimOpt.WTP_space
        error('Dimensions of EstimOpt.WTP_matrix not correct - for each non-monetary attribute provide no. of attribute to multiply it with')
    else
        EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(:)';
    end
end
if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= EstimOpt.NVarA
    EstimOpt.NamesA = (1:EstimOpt.NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= EstimOpt.NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end

if EstimOpt.NVarC > 1
    if isfield(EstimOpt,'NamesC') == 0 || isempty(EstimOpt.NamesC)|| length(EstimOpt.NamesC) ~= (EstimOpt.NVarC-1)
        EstimOpt.NamesC = (1:EstimOpt.NVarC-1)';
        EstimOpt.NamesC = cellstr(num2str(EstimOpt.NamesC));
    elseif size(EstimOpt.NamesC,1) ~= EstimOpt.NVarC - 1
        EstimOpt.NamesC = EstimOpt.NamesC';
    end
    EstimOpt.NamesC = [{'Cons'};EstimOpt.NamesC];
else
    EstimOpt.NamesC = {'Cons'};
end
if EstimOpt.NVarS > 0
    if isfield(EstimOpt,'NamesS') == 0 || isempty(EstimOpt.NamesS) || length(EstimOpt.NamesS) ~= EstimOpt.NVarS
        EstimOpt.NamesS = (1:EstimOpt.NVarS)';
        EstimOpt.NamesS = cellstr(num2str(EstimOpt.NamesS));
    elseif size(EstimOpt.NamesS,1) ~= EstimOpt.NVarS
        EstimOpt.NamesS = EstimOpt.NamesS';
    end
end

if ~isfield(EstimOpt,'BActiveClass') || isempty(EstimOpt.BActiveClass) || sum(EstimOpt.BActiveClass == 0) == 0
    EstimOpt.BActiveClass = ones(EstimOpt.NVarA,1);
end

if isfield(EstimOpt,'EM') == 0
    EstimOpt.EM = 0; % Not using EM algorithm
end

% for later:
% - covariates of scale (class-specific?)
% - allow for non-constant scale parameters for classes

%% Starting values

EstimOpt.jitter1 = 1.1; % Jittering parameter (relative) for MNL starting values (attributes)
EstimOpt.jitter2 = 0.1; % Jittering parameter (absolute) for class probabilities starting values

[bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,(EstimOpt.NVarA + EstimOpt.NVarS)*EstimOpt.NClass + (EstimOpt.NClass - 1)*EstimOpt.NVarC,'LC',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
if isfield(Results_old,'LC') && isfield(Results_old.LC,'b0') % starting values provided
    Results_old.LC.b0_old = Results_old.LC.b0(:);
    Results_old.LC = rmfield(Results_old.LC,'b0');
    if length(Results_old.LC.b0_old) ~= (EstimOpt.NVarA + EstimOpt.NVarS)*EstimOpt.NClass + (EstimOpt.NClass - 1)*EstimOpt.NVarC
        cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n') % also with Display = 0: other starting values are used
        Results_old.LC = rmfield(Results_old.LC,'b0_old');
    else
        b0 = Results_old.LC.b0_old(:);
        if EstimOpt.Display == 1
            disp('Using provided LC starting values')
        end
    end
end
if ~exist('b0','var') && ~isempty(bBackup)
    b0 = bBackup;
end
if ~exist('b0','var')
    if isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
        if EstimOpt.Display == 1
            disp('Using MNL results as starting values')
        end
        if length(Results_old.MNL.bhat((1:size(Results_old.MNL.bhat,1))'*ones(1,EstimOpt.NClass),:)) == length((EstimOpt.jitter1.*unifrnd(0,ones((EstimOpt.NVarA+EstimOpt.NVarS).*EstimOpt.NClass,1))))
            b0 = Results_old.MNL.bhat((1:size(Results_old.MNL.bhat,1))'*ones(1,EstimOpt.NClass),:).*(EstimOpt.jitter1.*unifrnd(0,ones((EstimOpt.NVarA+EstimOpt.NVarS).*EstimOpt.NClass,1)));
            b0 = reshape(b0,[EstimOpt.NVarA+EstimOpt.NVarS,EstimOpt.NClass]); % MNL: [attributes; scale]; LC: attributes of all classes, then scale of all classes
            b0 = [reshape(b0(1:EstimOpt.NVarA,:),[],1);reshape(b0(EstimOpt.NVarA+1:end,:),[],1);EstimOpt.jitter2+unifrnd(-1,ones(EstimOpt.NVarC.*(EstimOpt.NClass-1),1))];
        else
            error('LC:StartingValues','The MNL results in Results_old.MNL have %d parameters, the starting values of LC need the %d of the attributes and the covariates of scale - estimate MNL with the same INPUT.Xa and INPUT.Xs and without INPUT.Xm, or provide Results_old.LC.b0',numel(Results_old.MNL.bhat),EstimOpt.NVarA+EstimOpt.NVarS);
        end
    else
        error('No starting values available - run MNL first')
    end
end

%% Optimization Options

if  isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
end

if isfield(EstimOpt,'BActiveClass')
    EstimOpt.BActiveClass = EstimOpt.BActiveClass(:);
end
if ~isfield(EstimOpt,'BActiveClass') || isempty(EstimOpt.BActiveClass) || sum(EstimOpt.BActiveClass == 0) == 0
    EstimOpt.BActiveClass = ones(EstimOpt.NVarA,1);
else
    if length(EstimOpt.BActiveClass) ~= EstimOpt.NVarA
        error('Check no. of constraints (BActiveClass)')
    else
        disp(['Parameters of the attributes with zeros constrained equal between classes: ' mat2str(EstimOpt.BActiveClass)])
    end
end

if EstimOpt.ConstVarActive == 1
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        error('Are there any constraints on model parameters (EstimOpt.ConstVarActive)? Constraints not provided (EstimOpt.BActive).')
    elseif length(b0) ~= length(EstimOpt.BActive)
        error('Check no. of constraints')
    end
    if EstimOpt.Display == 1
        disp(['Initial values: ' mat2str(b0',2)])
        disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
    end
else
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        EstimOpt.BActive = ones(1,length(b0));
        if EstimOpt.Display == 1
            disp(['Initial values: ' mat2str(b0',2)])
        end
    else
        if length(b0) ~= length(EstimOpt.BActive)
            error('Check no. of constraints')
        else
            if EstimOpt.Display == 1
                disp(['Initial values: ' mat2str(b0',2)])
                disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
            end
        end
    end
end

if any(EstimOpt.MissingCT(:) == 1) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - missing choice tasks not supported by analytical gradient \n')
end

if any(EstimOpt.MissingAlt(:) == 1) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - missing alternatives not supported by analytical gradient \n')
end

if any(EstimOpt.BActiveClass == 0) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - parameters constrained between classes not supported by analytical gradient \n')
end

% after every switch to a numerical gradient above: BActive is applied through the user-supplied gradient
if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

if strcmp(OptimOpt.Algorithm,'trust-region') && EstimOpt.NumGrad == 1 && ~(isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Hessian,'user-supplied'))
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient and Hessian on (numerical gradient, BHHH) - the trust-region algorithm needs them without an analytical gradient \n')
    OptimOpt.GradObj = 'on';
    OptimOpt.Hessian = 'user-supplied';
end

if EstimOpt.RobustStd == 1 && (EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2)
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors, they do not matter for BHHH approximation of hessian \n')
end

if (isfield(EstimOpt, 'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    OptimOpt.Hessian = 'off';
end

if EstimOpt.HessEstFix == 0 && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
differences = 'ex-post calculated as central differences of the analytical gradient'; % HessEstFix = 5
if EstimOpt.NumGrad ~= 0
    differences = 'ex-post calculated as central differences of the log-likelihood (hessianFromValues)';
end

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
            cprintf('*Black',[differences ' \n'])
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        if EstimOpt.ApproxHess == 1
            cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ')
        else
            cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ') % LL_lc_MATlike supplies BHHH whatever ApproxHess says
        end
    else
        cprintf('Hessian: '); cprintf('*Black',['built-in, ' optimHessianApproximation(OptimOpt) ', '])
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
            cprintf('*Black',[differences ' \n'])
    end
end


%% Restructuring data

[~,RowsP] = max(reshape(INPUT.MissingInd,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]) == 0,[],1);
RowsP = RowsP + (0:EstimOpt.NP-1)*EstimOpt.NAlt*EstimOpt.NCT; % the first row of the first completed choice task of every respondent
INPUT.XXc = INPUT.Xc(RowsP,:); % NP x NVarC


INPUT.YY = reshape(INPUT.Y,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP]);
INPUT.YY = INPUT.YY(:,(1:size(INPUT.YY,2))'*ones(1,EstimOpt.NClass)); %NAlt x NCT*NP*NClass
INPUT.YY(isnan(INPUT.YY)) = 0;
INPUT.MissingInd = INPUT.MissingInd((1:size(INPUT.MissingInd,1))'*ones(1,EstimOpt.NClass),:);
INPUT.MissingInd = reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP*EstimOpt.NClass]); %NAlt x NCT*NP*NClass

if sum(EstimOpt.BActiveClass == 0,1) > 0
    bactive_1 = EstimOpt.BActive(1:EstimOpt.NClass*EstimOpt.NVarA);
    b0_1 = b0(1:EstimOpt.NClass*EstimOpt.NVarA);
    bactive_2 = EstimOpt.BActive(EstimOpt.NClass*EstimOpt.NVarA+1:end);
    b0_2 = b0(EstimOpt.NClass*EstimOpt.NVarA+1:end);
    b0 = b0_1(1:EstimOpt.NVarA);
    EstimOpt.BActive = min(reshape(bactive_1,[EstimOpt.NVarA,EstimOpt.NClass]),[],2)'; % a coefficient that is equal in all classes is held if BActive holds it in any of them
    EstimOpt.BActive(EstimOpt.BActiveClass == 1) = bactive_1(EstimOpt.BActiveClass == 1);

    for i = 2:EstimOpt.NClass
        b0x = b0_1((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA);
        bactivex = bactive_1((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA);
        b0 = [b0;b0x(EstimOpt.BActiveClass == 1)];
        EstimOpt.BActive = [EstimOpt.BActive,bactivex(EstimOpt.BActiveClass == 1)];
    end
    b0 = [b0;b0_2];
    EstimOpt.BActive = [EstimOpt.BActive,bactive_2];
    clear bactive_1 b0_1 bactive_2 b0_2 b0x bactivex
end

%% Estimation with EM algorithm
if EstimOpt.EM == 1
    if any(INPUT.MissingInd(:) == 1)
        error('EM algorithm does not support missing choice tasks or alternatives')
    end
    if any(INPUT.W(:) ~= 1)
        error('EM algorithm does not support weighting.')
    end
    if sum(EstimOpt.BActiveClass == 0,1) > 0
        error('EM algorithm does not support BActiveClass.')
    end
    % TO DO: INPUT.MissingInd, BActiveClass, INPUT.W, gradient for fmnl,
    if EstimOpt.Display ~= 0
        cprintf('*Black','LC model estimated using EM algorithm. Standard errors obtained using ML method. \n')
    end
    [b0, Results.EM] = EM_LC(INPUT.Y,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd, EstimOpt,OptimOpt,b0);
end


%% Estimation

% To evaluate the EM solution on its own, cap the optimiser that runs after EM.
% Off unless asked for: EstimOpt.EMPolishMaxIter = 1 reproduces the diagnostic
% that used to be hard-coded here (and silently applied to non-EM runs too).
if EstimOpt.EM == 1 && isfield(EstimOpt,'EMPolishMaxIter') && ~isempty(EstimOpt.EMPolishMaxIter)
    OptimOpt.MaxIterations = EstimOpt.EMPolishMaxIter;
    OptimOpt.MaxIter = EstimOpt.EMPolishMaxIter;
end

LLfun = @(B) LL_lc_MATlike(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the masked gradient alone does not hold them with trust-region and the built-in Hessian
    LLfun = @(B) LL_lc_MATlike(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,INPUT.W,EstimOpt,OptimOpt,B.*~held + b0(:).*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','LC',OptimOpt); % the optimizer rejects trial points without a finite likelihood
if EstimOpt.ConstVarActive == 0

    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end

elseif EstimOpt.ConstVarActive == 1 % equality constraints
    EstimOpt.CONS1 = diag(1-EstimOpt.BActive);
    EstimOpt.CONS1(sum(EstimOpt.CONS1,1) == 0,:) = [];
    EstimOpt.CONS2 = EstimOpt.CONS1*b0(:); % parameters with BActive = 0 are held at their starting values
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    end

end

%% Output

Results = trial_points('finish','LC',Results,LL);
Results.LL = -LL;
Results.b0_old = b0;

Results.LLdetailed = LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,Results.bhat);
Results.LLdetailed = Results.LLdetailed.*INPUT.W;

if EstimOpt.ClassScores ~= 0 % posterior class membership probabilities of the respondents (Bayes rule), NP x NClass
    Results.ClassScores = BayesProbs(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,Results.bhat);
end

if any(INPUT.MissingInd(:) == 1) % In case of some missing data
    idx = sum(INPUT.MissingInd(:,1:EstimOpt.NCT*EstimOpt.NP)) == EstimOpt.NAlt; % INPUT.MissingInd is repeated for every class
    idx = sum(reshape(idx,[EstimOpt.NCT,EstimOpt.NP]),1)'; % no. of missing NCT for every respondent
    idx = EstimOpt.NCT - idx;
    R2 = mean(exp(-Results.LLdetailed./idx),1);
else
    R2 = mean(exp(-Results.LLdetailed/EstimOpt.NCT),1);
end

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
    f = LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,Results.bhat);
    Results.jacobian = numdiff(@(B) INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B),INPUT.W.*f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B)),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for LC \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B)),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    if EstimOpt.NumGrad == 0
        Results.hess = hessianFromGradient(@(B) lcGradient(INPUT,EstimOpt,B),Results.bhat,EstimOpt.BActive);
    else
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B)),Results.bhat,EstimOpt.BActive);
    end
end

% if sum(EstimOpt.BActive == 0) > 0
%     if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
%         Results.jacobian = Results.jacobian(:, EstimOpt.BActive == 1);
%         Results.hess = Results.jacobian'*Results.jacobian;
%     elseif EstimOpt.HessEstFix == 0 || EstimOpt.HessEstFix == 3
%         Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
%     end
%     Results.ihess = inv(Results.hess);
%     Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
%     Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);
%     Results.std = sqrt(diag(Results.ihess));
% 	Results.std(EstimOpt.BActive == 0) = NaN;
% else
% 	if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
%         Results.hess = Results.jacobian'*Results.jacobian;
%     end
%     Results.ihess = full(inv(sparse(Results.hess)));
%     Results.std = sqrt(diag(Results.ihess));
% end

if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
end
EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'LC',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'LC', ...
    @(B) LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end
if Results.RejectedEvaluations > 0 && ~(Results.diagnostics.MaxNewtonStepSE <= 0.1) % NaN: no maximum either, the Hessian is not positive definite
    cprintf(rgb('DarkOrange'),'WARNING: After the rejected trial points the optimizer stopped before the maximum (largest Newton step: %.2g standard errors) - do not use these results, rescale the attributes or use other starting values \n',Results.diagnostics.MaxNewtonStepSE)
end
if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
        [~, Results.jacobian] = LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.jacobian = numdiff(@(B) INPUT.W.*LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,B),Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
    Results.ihess = (Results.ihess + Results.ihess')/2; % the product is symmetric up to rounding only
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;
Results.std(imag(Results.std) ~= 0) = NaN;

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;

EstimOpt.params = length(Results.bhat);
EstimOpt.params = EstimOpt.params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1);

if sum(EstimOpt.BActiveClass == 0,1) == 0
    for i = 1:EstimOpt.NClass
        Results.DetailsA(1:EstimOpt.NVarA,4*i-3) = Results.bhat((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA);
        Results.DetailsA(1:EstimOpt.NVarA,4*i-1:4*i) = [Results.std((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA),pv(Results.bhat((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA),Results.std((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA))];
    end
    l = EstimOpt.NClass*EstimOpt.NVarA;
else
    Bclass = Results.bhat(1:EstimOpt.NVarA)*ones(1,EstimOpt.NClass);
    stdclass = Results.std(1:EstimOpt.NVarA)*ones(1,EstimOpt.NClass);
    for i = 1:EstimOpt.NClass-1
        Bclass(EstimOpt.BActiveClass == 1,i+1) = Results.bhat(EstimOpt.NVarA+(i-1)*sum(EstimOpt.BActiveClass,1)+1:EstimOpt.NVarA+i*sum(EstimOpt.BActiveClass,1));
        stdclass(EstimOpt.BActiveClass == 1,i+1) = Results.std(EstimOpt.NVarA+(i-1)*sum(EstimOpt.BActiveClass,1)+1:EstimOpt.NVarA+i*sum(EstimOpt.BActiveClass,1));
    end
    stdclass(EstimOpt.BActiveClass == 0,2:end) = NaN;
    for i = 1:EstimOpt.NClass
        Results.DetailsA(1:EstimOpt.NVarA,4*i-3) = Bclass(:,i);
        Results.DetailsA(1:EstimOpt.NVarA,4*i-1:4*i) = [stdclass(:,i),pv(Bclass(:,i),stdclass(:,i))];
    end
    l = EstimOpt.NVarA + (EstimOpt.NClass - 1)*sum(EstimOpt.BActiveClass,1);
end

if EstimOpt.NVarS > 0
    for i = 1:EstimOpt.NClass
        Results.DetailsS(:,4*i-3) = Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS);
        Results.DetailsS(:,4*i-1:4*i) = [Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS),pv(Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS),Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS))];
    end
    l = l + EstimOpt.NClass*EstimOpt.NVarS;
end

for i = 1:EstimOpt.NClass-1
    for j = 1:EstimOpt.NVarC
        Results.DetailsV(j,4*i-3) = Results.bhat(l+j+EstimOpt.NVarC*(i-1));
        Results.DetailsV(j,4*i-1:4*i) = [Results.std(l+j+EstimOpt.NVarC*(i-1)),pv(Results.bhat(l+j+EstimOpt.NVarC*(i-1)),Results.std(l+j+EstimOpt.NVarC*(i-1)))];
    end
end

Results.DetailsV = [Results.DetailsV,zeros(EstimOpt.NVarC,1),NaN(EstimOpt.NVarC,3)];

if sum(EstimOpt.BActiveClass == 0,1) == 0
    bclass = reshape([Results.bhat((EstimOpt.NVarA+EstimOpt.NVarS)*EstimOpt.NClass+1:end);zeros(EstimOpt.NVarC,1)],[EstimOpt.NVarC,EstimOpt.NClass]);
    try
    bclass_sim = reshape([mvnrnd(Results.bhat((EstimOpt.NVarA+EstimOpt.NVarS)*EstimOpt.NClass+1:end),Results.ihess((EstimOpt.NVarA+EstimOpt.NVarS)*EstimOpt.NClass+1:end,(EstimOpt.NVarA+EstimOpt.NVarS)*EstimOpt.NClass+1:end),NSdSim)';zeros(EstimOpt.NVarC,NSdSim)],[EstimOpt.NVarC,EstimOpt.NClass,NSdSim]);
    catch % theErrorInfo
        bclass_sim = NaN(EstimOpt.NVarC,EstimOpt.NClass,NSdSim);
    end
else
    bclass = reshape([Results.bhat((EstimOpt.NClass-1)*sum(EstimOpt.BActiveClass,1)+EstimOpt.NVarA+EstimOpt.NVarS*EstimOpt.NClass+1:end);zeros(EstimOpt.NVarC,1)],[EstimOpt.NVarC,EstimOpt.NClass]);
    try % in case Results.ihess is not positive semidefinite (avoid mvnrnd error)
        bclass_sim = reshape([mvnrnd(Results.bhat((EstimOpt.NClass-1)*sum(EstimOpt.BActiveClass,1)+EstimOpt.NVarA+EstimOpt.NVarS*EstimOpt.NClass+1:end),Results.ihess((EstimOpt.NClass-1)*sum(EstimOpt.BActiveClass,1)+EstimOpt.NVarA+EstimOpt.NVarS*EstimOpt.NClass+1:end,(EstimOpt.NClass-1)*sum(EstimOpt.BActiveClass,1)+EstimOpt.NVarA+EstimOpt.NVarS*EstimOpt.NClass+1:end),NSdSim)';zeros(EstimOpt.NVarC,NSdSim)],[EstimOpt.NVarC,EstimOpt.NClass,NSdSim]);
    catch % theErrorInfo
        bclass_sim = NaN(EstimOpt.NVarC,EstimOpt.NClass,NSdSim);
    end
    % all classes, as in the vector of starting values (Results_old.LC.b0); std, hess and ihess keep the estimated parameters only
    Results.bhat = [Bclass(:);Results.bhat(EstimOpt.NVarA+(EstimOpt.NClass-1)*sum(EstimOpt.BActiveClass,1)+1:end)];
end

V = INPUT.XXc*bclass;
V = exp(V - max(V,[],2));
Results.PClass = zeros(1,4*EstimOpt.NClass);
Results.PClass(1,1:4:EstimOpt.NClass*4-3) = mean(V./sum(V,2),1);

PClass_mean = zeros(NSdSim,EstimOpt.NClass);
XXc = INPUT.XXc;
parfor i = 1:NSdSim
    bhat_sim_i = bclass_sim(:,:,i);
    V_i = XXc*bhat_sim_i;
    V_i = exp(V_i - max(V_i,[],2));
    PC_i = V_i./sum(V_i,2);
    PClass_mean(i,:) = mean(PC_i,1);
end
Results.PClass(1,3:4:EstimOpt.NClass*4-1) = std(PClass_mean);
Results.PClass(1,4:4:EstimOpt.NClass*4) = pv(Results.PClass(1,1:4:EstimOpt.NClass*4-3),Results.PClass(1,3:4:EstimOpt.NClass*4-1));
Results.PClass(1,1:2:end) = Results.PClass(1,1:2:end)*100;
Results.PClass95ci = [quantile(PClass_mean,0.025);quantile(PClass_mean,0.975)];

LL0 = NaN; % without the constants-only model of DataCleanDCE (Results_old.MNL0) the two statistics that need it are NaN
if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    LL0 = Results_old.MNL0.LL;
end
Results.stats = [Results.LL;LL0;1-Results.LL/LL0;R2;((2*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

%% Header

Head = cell(1,2);
Head(1,1) = {'LC'};
if EstimOpt.WTP_space > 0
    Head(1,2) = {'in WTP-space'};
else
    Head(1,2) = {'in preference-space'};
end

%% Results

Template1 = {'DetailsA'};
Template2 = {'DetailsA'};
Names.DetailsA = EstimOpt.NamesA;
ST = {'DetailsA'};

for i = 1:EstimOpt.NClass
    Heads.DetailsA{i,1} = num2str(i, 'Class %1.0f');
end
Heads.DetailsA(end+1) = {'tb'};

if EstimOpt.NVarS >0
    Template1 = [Template1;{'DetailsS'}];
    Template2 = [Template2;{'DetailsS'}];
    Names.DetailsS = EstimOpt.NamesS;
    Heads.DetailsS(:,2) = Heads.DetailsA;
    Heads.DetailsS(end,2) = {'tb'};
    Heads.DetailsS(1:2,1) = {'Explanatory variables of scale';'lb'};
    ST = [ST,{'DetailsS'}];
end

Template1 = [Template1;{'DetailsV'}];
Template2 = [Template2;{'DetailsV'}];
Names.DetailsV = EstimOpt.NamesC;
Heads.DetailsV(:,2) = Heads.DetailsA(1:end-1);
Heads.DetailsV(end+1,2) = {'tb'};
Heads.DetailsV(1:2,1) = {'Probability model';'lb'};
ST = [ST,{'DetailsV'}];

Template1 = [Template1;{'PClass'}];
Template2 = [Template2;{'PClass'}];
Names.PClass = {"(%)"};
Heads.PClass(:,2) = Heads.DetailsA;
Heads.PClass(1:2,1) = {'Average class probabilities';'lb'};
ST = [ST,{'PClass'}];

%% Footer

Tail = cell(17,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:17,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Simulation with';'Optimization method';'Gradient';'Hessian'};

Tail(3:11,2) = num2cell(Results.stats);
if isnan(LL0) % without the constants-only model two of the statistics are not defined
    Tail(4:5,2) = {[]};
end

if any(INPUT.W ~= 1)
    Tail(13,2) = {'weighted maximum likelihood'};
else
    Tail(13,2) = {'maximum likelihood'};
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
    case 6
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Sobol draws with random linear scramble and random digital shift (skip = ',num2str(EstimOpt.HaltonSkip),'; leap = ',num2str(EstimOpt.HaltonLeap),')']};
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
            outHessian = [outHessian,differences];
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        if EstimOpt.ApproxHess == 1
            outHessian = 'user-supplied, BHHH, ';
        else
            outHessian = 'user-supplied, BHHH, '; % LL_lc_MATlike supplies BHHH whatever ApproxHess says
        end
    else
        outHessian = ['built-in, ',optimHessianApproximation(OptimOpt),', '];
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
            outHessian = [outHessian,differences];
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
    Results.Dist = -ones(EstimOpt.NVarA,1);
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    else % older Tools
        Results.R_out = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    end
end
end

function g = lcGradient(INPUT,EstimOpt,b)
% Analytical gradient of the weighted negative log-likelihood of the LC model.
[~,j] = LL_lc(INPUT.YY,INPUT.Xa,INPUT.XXc,INPUT.Xs,INPUT.MissingInd,EstimOpt,b);
g = sum(j.*INPUT.W,1)';
end

function label = optimHessianApproximation(OptimOpt)
% fmincon options (EstimOpt.ConstVarActive = 1) have no HessUpdate property
if isprop(OptimOpt,'HessUpdate')
    label = OptimOpt.HessUpdate;
elseif isprop(OptimOpt,'HessianApproximation')
    label = OptimOpt.HessianApproximation;
else
    label = OptimOpt.Hessian;
end
if iscell(label) % {'lbfgs',memory}
    label = label{1};
end
label = char(label);
end

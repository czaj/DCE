function Results = MNL(INPUT,Results_old,EstimOpt,OptimOpt)

% MNL creates Multinomial Logit Model.
%
% Syntax:   MNL(INPUT,EstimOpt,OptimOpt)
%           MNL(INPUT,Results_old,EstimOpt,OptimOpt)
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
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; MNL in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% •	NamesM – Names of variables of means of random parameters
% •	NamesS – Names of variables of Scale
% •	NLTVariables – vector specifying which attributes are to subject to non-linear transformations
% •	NLTType – Transformation for non-linear variables. By default it is set to Box-Cox transformation (1), set to 2 in order to use Yeo-Johnson transformation
% •	WTP_matrix – with two or more monetary attributes: which of them is used for each of the other attributes
% •	SCEXP = 1; scale is exp(Xs*b); 0 - scale is 1 + Xs*b
%
%
% Parameters options:
% •	ExpB = vector of 0; set an entry to 1 to use exp(b) for that parameter: Results.bhat, std and ihess hold b, the tables exp(b) with delta-method standard errors
% •	BActive = vector of 1; set an entry to 0 to fix that parameter at its starting value
% •	ConstVarActive = 0; set to 1 before DataCleanDCE to hold the parameters with BActive = 0 through constrained optimization (fmincon)
%
%
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; no other value has an effect: a Hessian supplied to the optimizer (OptimOpt.Hessian = 'user-supplied') is always BHHH
% •	RobustStd = 0; by default not using robust standard errors, set to 1 to use them
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options:
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed to 5, or to 3 with a numerical gradient, with a message,
%   where the optimizer keeps none that gives valid standard errors: numerical gradient, ConstVarActive = 1, L-BFGS, a stop by OutputFcn, a free parameter that is exactly 0, a Hessian of another point after a failed line search,
%   weights with a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once,
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian: many evaluations of the log-likelihood with extrapolation, slow,
% o	4 - use analytical Hessian (preference space; otherwise as 5),
% o	5 - use central differences at the solution, of the analytical gradient or, with a numerical gradient, of the log-likelihood
%
% After estimation Results.diagnostics holds the quality checks of the
% covariance matrix: the median SE(BHHH)/SE(H), the smallest eigenvalue of
% the observed Hessian, max |gradient|, the largest Newton step expressed in
% standard errors and the number of free parameters without a finite standard
% error. They are printed next to the 'Hessian' row and saved in the .xlsx
% output; a median ratio outside [0.8, 1.25] raises a warning, because the
% information matrix equality then fails and the standard errors are not fit
% for a table (Tools/hessianDiagnostics.m).
%
% Results.OutputFile and Results.OutputLog are the full paths of the results file and of the
% log of the screen output. Rules common to all models (standard errors of parameters
% without effect, held parameters, starting values, random numbers): README.md.
%
% Example:
%    Results.MNL = MNL(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

% save tmp_MNL
% return

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];


%% Check data and inputs


if nargin < 3
    error('Too few input arguments for MNL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % MNL(INPUT,EstimOpt,OptimOpt)
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if isfield(EstimOpt,'Display') == 0
    EstimOpt.Display = 0;
end

if isfield(EstimOpt,'WTP_space') == 0
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0
    EstimOpt.WTP_matrix = [];
end

if EstimOpt.Display ~= 0
    disp(' ');
    disp('__________________________________________________________________________________________________________________');
    disp(' ');
    if any(INPUT.W ~= 1)
        cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','MNL model...\n');
    else
        disp('Estimating MNL model ...')
    end
    if EstimOpt.WTP_space > 0
        disp('in WTP-space ...')
    else
        disp('in preference-space ...')
    end
    if isfield(EstimOpt,'NLTVariables') && ~isempty(EstimOpt.NLTVariables)
        disp('with non-linear transformation(s) ... ')
    end
end

if isfield(EstimOpt,'NLTVariables') && ~isempty(EstimOpt.NLTVariables)
    EstimOpt.NLTVariables = EstimOpt.NLTVariables(:);
    EstimOpt.NVarNLT = length(unique(EstimOpt.NLTVariables));
    if ~all(ismember(EstimOpt.NLTVariables,1:EstimOpt.NVarA)) || EstimOpt.NVarNLT < numel(EstimOpt.NLTVariables)
        error('Incorrect non-linear variable(s) specification')
    end
    if isfield(EstimOpt, 'NLTType') == 0
        cprintf(rgb('DarkOrange'), 'WARNING: Assuming Box-Cox transformation \n')
        EstimOpt.NLTType = 1;
    elseif EstimOpt.NLTType == 1
        disp('using Box-Cox transformation(s)')
    elseif EstimOpt.NLTType == 2
        disp('using Yeo-Johnson transformation(s)')
    else
        error('Incorrect transformation type')
    end
    if EstimOpt.NLTType == 1
        if any(INPUT.Xa(:,EstimOpt.NLTVariables) < 0,'all')
            cprintf(rgb('DarkOrange'), 'WARNING: Values of Box-Cox transformed variables < 0 \n')
        elseif any(INPUT.Xa(:, EstimOpt.NLTVariables) == 0,'all') % not sure if this is stil necessary
            cprintf(rgb('DarkOrange'), 'WARNING: Values of Box-Cox transformed variables including zeros shifted by 0.00001 \n')
            for i = 1:EstimOpt.NVarNLT
                if any(INPUT.Xa(:, EstimOpt.NLTVariables(i)) == 0)
                    INPUT.Xa(:, EstimOpt.NLTVariables(i)) = INPUT.Xa(:, EstimOpt.NLTVariables(i)) + 0.00001;
                end
            end
        end
    end
else
    EstimOpt.NVarNLT = 0;
end

if isfield(INPUT,'Xs') == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
if isfield(EstimOpt,'SCEXP')==0 %is this necessary?
    EstimOpt.SCEXP = 1;
end
EstimOpt.NVarS = size(INPUT.Xs,2); % Number of covariates of scale

if isfield(INPUT,'Xm') == 0 || size(INPUT.Xm,1) ~= size(INPUT.Xa,1)
    if isfield(INPUT,'Xm') && ~isempty(INPUT.Xm)
        warning('MNL:Xm','INPUT.Xm has %d rows instead of %d (one for every row of INPUT.Xa): the model is estimated without these covariates of means.',size(INPUT.Xm,1),size(INPUT.Xa,1))
    end
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters

if EstimOpt.WTP_space > 0
    if isfield(EstimOpt,'WTP_matrix') == 0 || isempty(EstimOpt.WTP_matrix)
        WTP_att = (EstimOpt.NVarA-EstimOpt.WTP_space)/EstimOpt.WTP_space;
        if rem(WTP_att,1) ~= 0
            error('EstimOpt.WTP_matrix associating attributes with cost parameters not provided')
        else
            if EstimOpt.WTP_space > 1
                disp(['EstimOpt.WTP_matrix associating attributes with cost parameters not provided - assuming equal shares for each of the ',num2str(EstimOpt.WTP_space),' monetary attributes'])
            end
            EstimOpt.WTP_matrix = EstimOpt.NVarA - EstimOpt.WTP_space + kron(1:EstimOpt.WTP_space,ones(1,WTP_att));
        end
    elseif numel(EstimOpt.WTP_matrix) ~= (EstimOpt.NVarA - EstimOpt.WTP_space)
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

if EstimOpt.NVarM > 0
    if isfield(EstimOpt,'NamesM') == 0 || isempty(EstimOpt.NamesM) || length(EstimOpt.NamesM) ~= EstimOpt.NVarM
        EstimOpt.NamesM = (1:EstimOpt.NVarM)';
        EstimOpt.NamesM = cellstr(num2str(EstimOpt.NamesM));
    elseif size(EstimOpt.NamesM,1) ~= EstimOpt.NVarM
        EstimOpt.NamesM = EstimOpt.NamesM';
    end
end

if EstimOpt.NVarS > 0
    if isfield(EstimOpt,'NamesS') == 0 || isempty(EstimOpt.NamesS) || length(EstimOpt.NamesS) ~= EstimOpt.NVarS
        EstimOpt.NamesS = (1:EstimOpt.NVarS)';
        EstimOpt.NamesS = cellstr(num2str(EstimOpt.NamesS));
    elseif size(EstimOpt.NamesS,1) ~= EstimOpt.NVarS
        EstimOpt.NamesS = EstimOpt.NamesS';
    end
end

if ~isfield(EstimOpt,'ExpB')
    EstimOpt.ExpB = [];
elseif ~isempty(EstimOpt.ExpB)
    EstimOpt.ExpB = EstimOpt.ExpB(:);
    if any((EstimOpt.ExpB ~= 0) & (EstimOpt.ExpB ~= 1))
        error('ExpB must only include logical (0 or 1) values')
    elseif size(EstimOpt.ExpB,1) == 1
        EstimOpt.ExpB = EstimOpt.ExpB.*ones(size(EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT,1));
    elseif size(EstimOpt.ExpB,1) ~= EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT
        error('Dimensions of ExpB not correct - provide ExpB indicator for each parameter in B')
    end
    EstimOpt.ExpB = (1:EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT)' .* EstimOpt.ExpB;
    EstimOpt.ExpB(EstimOpt.ExpB == 0) = [];
end


%% Starting values


[bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT,'MNL',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
if isfield(Results_old,'MNL') && isfield(Results_old.MNL,'b0') % MNL starting values provided
    Results_old.MNL.b0_old = Results_old.MNL.b0;
    Results_old.MNL = rmfield(Results_old.MNL,'b0');
    if length(Results_old.MNL.b0_old) ~= EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT
        if EstimOpt.Display ~= 0
            cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of starting values or model specification \n')
        end
        Results_old.MNL = rmfield(Results_old.MNL,'b0_old');
    else
        b0 = Results_old.MNL.b0_old(:);
        if EstimOpt.Display ~= 0
            disp('Using provided MNL starting values')
        end
    end
end
if ~exist('b0','var') && ~isempty(bBackup)
    b0 = bBackup;
end
if ~exist('b0','var')
    if EstimOpt.Display ~= 0
        disp('Using linear regression estimates as starting values')
    end
    if EstimOpt.NVarS > 0
        b00 = zeros(EstimOpt.NVarS,1);
        Y = INPUT.Y(INPUT.MissingInd == 0);
        Xa = INPUT.Xa(INPUT.MissingInd == 0,:);
        if EstimOpt.NVarM > 0
            Xm = reshape(INPUT.Xm(INPUT.MissingInd == 0,:),[size(Xa,1),1,EstimOpt.NVarM]);
%             Xm = reshape(Xm(:,ones(1,EstimOpt.NVarA),:),[size(Xa,1),EstimOpt.NVarA*EstimOpt.NVarM]);
%             Xa2 = reshape(Xa(:,:,ones(1,EstimOpt.NVarM)),[size(Xa,1),EstimOpt.NVarA*EstimOpt.NVarM]);
            b0 = [[Xa,reshape(Xa.*Xm,[size(Xa,1),EstimOpt.NVarA*EstimOpt.NVarM])]\Y;b00;ones(EstimOpt.NVarNLT,1)];
        else
            b0 = [Xa\Y;b00;ones(EstimOpt.NVarNLT,1)];
        end
    else
        % Skip missing alternatives, exactly as in the NVarS > 0 branch above -
        % otherwise NaNs from missing alternatives propagate into b0 and
        % fminunc reports "Objective function is undefined at initial point".
        Y = INPUT.Y(INPUT.MissingInd == 0);
        Xa = INPUT.Xa(INPUT.MissingInd == 0,:);
        if EstimOpt.NVarM > 0
            Xm = reshape(INPUT.Xm(INPUT.MissingInd == 0,:),[size(Xa,1),1,EstimOpt.NVarM]);
%             Xm = reshape(Xm(:,ones(1, EstimOpt.NVarA),:),[size(INPUT.Xa,1),EstimOpt.NVarA*EstimOpt.NVarM]);
%             Xa2 = reshape(INPUT.Xa(:,:,ones(1,EstimOpt.NVarM)),[size(INPUT.Xa,1),EstimOpt.NVarA*EstimOp.NVarM]);
            b0 = [[Xa,reshape(Xa.*Xm,[size(Xa,1),EstimOpt.NVarA*EstimOpt.NVarM])]\Y;ones(EstimOpt.NVarNLT,1)];
        else
            b0 = [Xa\Y; ones(EstimOpt.NVarNLT,1)];
        end
    end
    if EstimOpt.WTP_space > 0 && EstimOpt.NVarNLT == 0 && isempty(EstimOpt.ExpB)
        % Linear-regression values are preference-space coefficients; used
        % directly in WTP space they can lead fminunc to a degenerate
        % solution (cost coefficient near zero, very large WTP). Start from
        % the preference-space MNL instead, with the non-monetary
        % coefficients (and their interactions with Xm) divided by the
        % associated cost coefficient - the WTP-space MNL estimates when
        % there are no covariates of means.
        EstimOpt0 = rmfield(EstimOpt,intersect(fieldnames(EstimOpt),{'BActive','WTP_matrix'}));
        EstimOpt0.WTP_space = 0;
        EstimOpt0.Display = 0;
        EstimOpt0.HessEstFix = 1; % only the estimates are used
        EstimOpt0.ConstVarActive = 0;
        OptimOpt0 = OptimOpt;
        OptimOpt0.Display = 'off';
        OptimOpt0.OutputFcn = []; % no table of iterations either
        Results0 = dceWithoutBackup(@() MNL(INPUT,struct(),EstimOpt0,OptimOpt0));
        bPref = Results0.bhat(:);
        WTPIdx = 1:EstimOpt.NVarA - EstimOpt.WTP_space;
        if numel(bPref) == numel(b0) && all(isfinite(bPref)) && all(abs(bPref(EstimOpt.WTP_matrix)) > sqrt(eps))
            b0 = bPref;
            for m = 0:EstimOpt.NVarM
                b0(m*EstimOpt.NVarA + WTPIdx) = bPref(m*EstimOpt.NVarA + WTPIdx)./bPref(EstimOpt.WTP_matrix);
            end
            if EstimOpt.Display ~= 0
                disp('Using preference-space MNL estimates (divided by the cost coefficient) as starting values')
            end
        end
    end
    if ~isempty(EstimOpt.ExpB)
        b0(EstimOpt.ExpB) = max(log(max(b0(EstimOpt.ExpB),0)),1); % 1 also for a negative regression coefficient, whose logarithm is complex
    end
end


%% Optimization Options


if ~ismember(EstimOpt.HessEstFix,0:5) % without this check an error after the estimation
    error('MNL:HessEstFix','EstimOpt.HessEstFix must be 0, 1, 2, 3, 4 or 5; it is %s.',mat2str(EstimOpt.HessEstFix))
end
if isfield(EstimOpt,'ConstVarActive') && ~isequal(EstimOpt.ConstVarActive,0) && ~isequal(EstimOpt.ConstVarActive,1)
    error('MNL:ConstVarActive','EstimOpt.ConstVarActive must be 0 or 1; it is %s.',mat2str(EstimOpt.ConstVarActive))
end

if isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
end

if EstimOpt.ConstVarActive == 1
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        error ('Are there any constraints on model parameters (EstimOpt.ConstVarActive)? Constraints not provided (EstimOpt.BActive).')
    elseif length(b0) ~= length(EstimOpt.BActive)
        error('Check no. of constraints')
    end
    if EstimOpt.Display ~= 0
        disp(['Initial values: ' mat2str(b0',2)])
        disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
    end
else
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        EstimOpt.BActive = ones(1,length(b0));
        if EstimOpt.Display ~= 0
            disp(['Initial values: ' mat2str(b0',2)])
        end
    else
        if length(b0) ~= length(EstimOpt.BActive)
            error('Check no. of constraints')
        else
            if EstimOpt.Display ~= 0
                disp(['Initial values: ' mat2str(b0',2)])
                disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
            end
        end
    end
end

if ~isempty(EstimOpt.ExpB) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient off - ExpB not supported by analytical gradient \n')
    end
end

if ((isfield(EstimOpt, 'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    end
    OptimOpt.GradObj = 'on';
end

% if EstimOpt.NVarNLT > 0 && EstimOpt.NLTType == 2 && EstimOpt.NumGrad == 0
% 	EstimOpt.NumGrad = 1;
% 	if EstimOpt.Display ~= 0
%         cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient to numerical - Yeo-Johnston transformation not supported by analytical gradient \n')
% 	end
% end

if (isfield(EstimOpt,'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    end
    OptimOpt.Hessian = 'off';
end

if EstimOpt.HessEstFix == 4 && (EstimOpt.WTP_space ~= 0 || EstimOpt.NVarS ~= 0 || EstimOpt.NVarNLT ~= 0 || ~isempty(EstimOpt.ExpB))
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 5 - analytical Hessian available in preference space without covariates of scale, transformed variables or ExpB \n')
    EstimOpt.HessEstFix = 5;
end
if EstimOpt.HessEstFix == 0 && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
    end
end
differences = 'ex-post calculated as central differences of the analytical gradient'; % HessEstFix = 5
if EstimOpt.NumGrad ~= 0
    differences = 'ex-post calculated as central differences of the log-likelihood (hessianFromValues)';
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
                cprintf('*Black',[differences ' \n'])
        end
    else
        if strcmp(OptimOpt.Hessian,'user-supplied')
            cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ') % LL_mnl_MATlike has no other, whatever EstimOpt.ApproxHess is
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
    fprintf('\n')
end


%% Restucturing Data - gets rid of not completed choice tasks, but leaves missing alternatives

% save tmp1
idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP])) == EstimOpt.NAlt;
idx = reshape(idx(ones(EstimOpt.NAlt,1),:),[EstimOpt.NAlt*EstimOpt.NCT*EstimOpt.NP,1]);
INPUT.Y = INPUT.Y(idx == 0);
INPUT.Xa(INPUT.MissingInd == 1,:) = NaN;
% INPUT.Xm(INPUT.MissingInd == 1,:) = NaN;
INPUT.Xs(INPUT.MissingInd == 1,:) = NaN;
%Xa and Xs has NaNs where there is a missing alternative

INPUT.Xa = INPUT.Xa(idx == 0,:);
if EstimOpt.NVarM > 0 && (EstimOpt.WTP_space > 0 || EstimOpt.NVarNLT > 0)
    XXm = reshape(INPUT.Xm',[EstimOpt.NVarM,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
    Xm_varies = false(EstimOpt.NVarM,EstimOpt.NP);
    for n = 1:EstimOpt.NP
        for i = 1:EstimOpt.NVarM
            x = XXm(i,:,n);
            x = x(isfinite(x));
            Xm_varies(i,n) = ~isempty(x) && any(x ~= x(1));
        end
    end
    EstimOpt.mCT = any(Xm_varies(:)); % Test if Xm is choice-task specific
    INPUT.Xm = INPUT.Xm(idx == 0,:); % to chyba nie moze byc zakomentowane, bo nie dziala z Xm i brakujacymi alternatywami
%     INPUT.Xm = INPUT.Xm(idx == 0,:);
%     Xm = reshape(INPUT.Xm,[size(INPUT.Xa,1),1,EstimOpt.NVarM]);
    EstimOpt.XmIndx = zeros(sum(EstimOpt.NCTMiss),1);
    EstimOpt.XmIndx2 = zeros(sum(EstimOpt.NCTMiss)*EstimOpt.NAlt,1);
    for i = 1:EstimOpt.NP
        NCTno = sum(EstimOpt.NCTMiss(1:i-1));
        EstimOpt.XmIndx(NCTno+1:NCTno+EstimOpt.NCTMiss(i)) = i;
        EstimOpt.XmIndx2(NCTno*EstimOpt.NAlt+1:(NCTno+EstimOpt.NCTMiss(i))*EstimOpt.NAlt) = i;
    end
    if ~EstimOpt.mCT
        firstRow = ([0;cumsum(EstimOpt.NCTMiss(1:end-1))]*EstimOpt.NAlt) + 1;
        INPUT.Xm = INPUT.Xm(firstRow,:);
    end
    NVarMOld = EstimOpt.NVarM;
elseif EstimOpt.NVarM > 0 && EstimOpt.WTP_space == 0 && EstimOpt.NVarNLT == 0
    INPUT.Xm = INPUT.Xm(idx == 0,:);
    Xm = reshape(INPUT.Xm,[size(INPUT.Xa,1),1,EstimOpt.NVarM]);
%     Xm = reshape(Xm(:,ones(1,EstimOpt.NVarA),:),[size(INPUT.Xa,1),EstimOpt.NVarA*EstimOpt.NVarM]);
%     Xa2 = reshape(INPUT.Xa(:,:,ones(1,EstimOpt.NVarM)),[size(INPUT.Xa,1),EstimOpt.NVarA*EstimOpt.NVarM]);
    INPUT.Xa = [INPUT.Xa,reshape(INPUT.Xa.*Xm,[size(INPUT.Xa,1),EstimOpt.NVarA*EstimOpt.NVarM])];
    EstimOpt.NVarA = EstimOpt.NVarA*(1+EstimOpt.NVarM);
    NVarMOld = EstimOpt.NVarM;
    EstimOpt.NVarM = 0;
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
else
    NVarMOld = EstimOpt.NVarM;
end
if EstimOpt.NVarS > 0
    INPUT.Xs = INPUT.Xs(idx == 0,:);
end
if any(INPUT.W ~= 1)
    Wtmp = zeros(sum(EstimOpt.NCTMiss),1);
    Wtmp(1:EstimOpt.NCTMiss(1)) = INPUT.W(1);
    for i = 2:EstimOpt.NP
        Wtmp(sum(EstimOpt.NCTMiss(1:(i-1)))+1:sum(EstimOpt.NCTMiss(1:i))) = INPUT.W(i);
    end
    INPUT.W = Wtmp;
    % Rescale to mean 1 over choice tasks unless the user keeps the weights
    % as given (EstimOpt.NoScalingW = 1, as in DataCleanDCE).
    if ~isfield(EstimOpt,'NoScalingW') || EstimOpt.NoScalingW == 0
        INPUT.W = sum(EstimOpt.NCTMiss)*INPUT.W/sum(INPUT.W);
    end
else
    INPUT.W = ones(sum(EstimOpt.NCTMiss),1);
end


%% Estimation


LLfun = @(B) LL_mnl_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them
    LLfun = @(B) LL_mnl_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,INPUT.W,EstimOpt,OptimOpt,B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','MNL',OptimOpt);
LLfun = @(B) checkedPoint(LLfun,B); % not in LL_mnl_MATlike, which LC (EM_LC) uses with an optimizer of its own

if EstimOpt.ConstVarActive == 0
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end
elseif EstimOpt.ConstVarActive == 1 % equality constraints
    EstimOpt.CONS1 = diag(1 - EstimOpt.BActive);
    EstimOpt.CONS1(sum(EstimOpt.CONS1,1)==0,:)=[];
    EstimOpt.CONS2 = EstimOpt.CONS1*b0(:);
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    end
end


%% Output


% save tmp_MNL_output

Results = trial_points('finish','MNL',Results,LL);
Results.LL = -LL;
Results.b0_old = b0;

if isfield(EstimOpt,'R2type') == 0
    EstimOpt.R2type = 0;
end


Results.LLdetailed = LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,Results.bhat);
Results.LLdetailed = Results.LLdetailed.*INPUT.W;
if any(INPUT.MissingInd == 1) % In case of some missing data
    idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP])) == EstimOpt.NAlt;
    idx = sum(reshape(idx,[EstimOpt.NCT,EstimOpt.NP]),1)'; % no. of missing NCT for every respondent
    R2 = NaN(EstimOpt.NP,1);
    CrossEntropy = NaN(EstimOpt.NP,1);
    idx = EstimOpt.NCT - idx;
    l = 1;
    for i = 1:EstimOpt.NP
        if idx(i) > 0
            ll_i = Results.LLdetailed(l:l-1+idx(i));
            R2(i) = prod(exp(ll_i)).^(1/idx(i));
            CrossEntropy(i) = -log(R2(i));
        end
        l = l+idx(i);
    end
    R2 = mean(R2(~isnan(R2)));
    Results.CrossEntropy = mean(CrossEntropy(~isnan(CrossEntropy)));
else
    R2 = mean(prod(reshape(exp(Results.LLdetailed),[EstimOpt.NCT,EstimOpt.NP]),1).^(1/EstimOpt.NCT),2);
    Results.CrossEntropy = -mean(log(prod(reshape(exp(Results.LLdetailed),[EstimOpt.NCT,EstimOpt.NP]),1).^(1/EstimOpt.NCT)),2);
end
Results.CrossEntropyCS = -mean(Results.LLdetailed);

if EstimOpt.HessEstFix == 0 && (isempty(Results.hess) || any(~isfinite(Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1)),'all'))
    % The step with which fminunc differences is zero for a parameter that is exactly 0 (one without effect on the
    % likelihood that started there): NaN. No Hessian at all if an output function of the user stopped the optimizer.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization is missing or not finite, as happens when a parameter has no effect and stays at 0 \n',EstimOpt.HessEstFix)
    end
end

if EstimOpt.HessEstFix == 0 && isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Algorithm,'quasi-newton')
    [~,g] = LLfun(Results.bhat);
    if ~hessian_at_solution(Results,g,EstimOpt.BActive == 1)
        EstimOpt.HessEstFix = 5;
        if EstimOpt.Display ~= 0
            cprintf(rgb('DarkOrange'), 'WARNING: Changing EstimOpt.HessEstFix from 0 to 5 - the last line search failed and the Hessian retained from the optimization is not that of the solution \n')
        end
    end
end

if EstimOpt.HessEstFix == 1
    f = LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,Results.bhat);
    Results.jacobian = numdiff(@(B) -INPUT.W.*LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),-INPUT.W.*f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) -INPUT.W.*LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) -sum(INPUT.W.*LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    Results.hess = mnlHessian(INPUT.Y,INPUT.Xa,INPUT.W,EstimOpt.NAlt,Results.bhat); % analytical
elseif EstimOpt.HessEstFix == 5
    if EstimOpt.NumGrad == 0
        Results.hess = hessianFromGradient(@(B) mnlGradient(INPUT,EstimOpt,OptimOpt,B),Results.bhat,EstimOpt.BActive);
    else
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) -sum(INPUT.W.*LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),1),Results.bhat,EstimOpt.BActive);
    end
end

if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    curvature = sum(Results.jacobian.^2,1);
else
    curvature = full(diag(Results.hess))';
end
EstimOpt.BLimit = curvature == 0 & EstimOpt.BActive == 1; % an attribute that is always 0: report without SE, invert the rest, as in MXL
EstimOpt.BActive(EstimOpt.BLimit) = 0;

if sum(EstimOpt.BActive == 0) > 0
    if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
        Results.jacobian = Results.jacobian(:,EstimOpt.BActive == 1);
        Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
    else
        Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
    end
    [Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MNL',true);
    Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
    Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);
else
    if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
        Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
    end
    [Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MNL',true);
end

% Hessian quality diagnostics - the checklist of the standard error report of
% 14.11.2026. They only read the matrices computed above and never change the
% estimate or its standard errors.
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'MNL', ...
    @(B) LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end
if Results.diagnostics.MaxNewtonStepSE > .1
    warning('MNL:NotAtMaximum',['The optimizer stopped before the maximum (exit flag %d): a Newton step would still move an estimate by %.2g standard errors. ' ...
        'Do not treat these results as converged; rescale attributes with values in the hundreds or thousands, or use other starting values.'], ...
        Results.exitf,Results.diagnostics.MaxNewtonStepSE)
end

if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
        [~,Results.jacobian] = LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,Results.bhat);
        Results.jacobian = -Results.jacobian.*INPUT.W;
    else
        Results.jacobian = numdiff(@(B) -INPUT.W.*LL_mnl(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,EstimOpt,B),-Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobJacob = zeros(EstimOpt.NP,size(Results.jacobian,2));
    RobJacob(1,:) = sum(Results.jacobian(1:EstimOpt.NCTMiss(1),:),1);
    for i = 2:EstimOpt.NP
        RobJacob(i,:) = sum(Results.jacobian(sum(EstimOpt.NCTMiss(1:(i-1)))+1:sum(EstimOpt.NCTMiss(1:i)),:),1);
    end
    Results.jacobian = RobJacob;
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;

end
Results.std = sqrt(diag(Results.ihess));

if sum(EstimOpt.BActive == 0) > 0
    Results.std(EstimOpt.BActive == 0) = NaN;
end

Results.std(imag(Results.std) ~= 0) = NaN;
Results.R = [Results.bhat,Results.std,pv(Results.bhat,Results.std)];

EstimOpt.Params = length(b0);
if isfield(EstimOpt,'BActive')
    EstimOpt.Params = EstimOpt.Params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit);
end

if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    Results.stats = [Results.LL;Results_old.MNL0.LL;1-Results.LL/Results_old.MNL0.LL;R2;((2*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.Params - 2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.Params];
end

% The tables show the parameters of the model: exp(b) for those estimated in logs (EstimOpt.ExpB),
% with delta-method standard errors. Results.bhat, std, ihess and R keep the logs.
estimated = struct('bhat',Results.bhat,'std',Results.std);
if ~isempty(EstimOpt.ExpB)
    Results.bhat(EstimOpt.ExpB) = exp(Results.bhat(EstimOpt.ExpB));
    Results.std(EstimOpt.ExpB) = Results.bhat(EstimOpt.ExpB).*Results.std(EstimOpt.ExpB);
end

if EstimOpt.WTP_space ~= 0 % one row for each non-monetary attribute; bhat goes on with the cost and the parameters of Xm, Xs and NLTVariables
    WTPIdx = 1:EstimOpt.NVarA-EstimOpt.WTP_space;
    Results.WTP = [Results.bhat(WTPIdx) Results.std(WTPIdx) Results.bhat(WTPIdx)-norminv(0.975,0,1)*Results.std(WTPIdx) Results.bhat(WTPIdx)+norminv(0.975,0,1)*Results.std(WTPIdx)];
end

Results.INPUT = INPUT;
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;

if NVarMOld > 0 && EstimOpt.WTP_space == 0 && EstimOpt.NVarNLT == 0
    EstimOpt.NVarA = EstimOpt.NVarA/(1+NVarMOld);
end

Results.DetailsA(1:EstimOpt.NVarA,1) = Results.bhat(1:EstimOpt.NVarA);
Results.DetailsA(1:EstimOpt.NVarA,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];

if NVarMOld > 0
    Results.DetailsM = zeros(EstimOpt.NVarA,4*NVarMOld);
    for i = 1:NVarMOld
        Results.DetailsM(:,4*i-3) = Results.bhat(EstimOpt.NVarA*(i)+1:EstimOpt.NVarA*(i+1));
        Results.DetailsM(:,4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(i)+1:EstimOpt.NVarA*(i+1)),pv(Results.bhat(EstimOpt.NVarA*(i)+1:EstimOpt.NVarA*(i+1)),Results.std(EstimOpt.NVarA*(i)+1:EstimOpt.NVarA*(i+1)))];
    end
end

if EstimOpt.NVarNLT > 0
    Results.DetailsNLT(:,1) = Results.bhat(EstimOpt.NVarA+EstimOpt.NVarS+EstimOpt.NVarA*NVarMOld+1:end);
    Results.DetailsNLT(:,3:4) = [Results.std(EstimOpt.NVarA+EstimOpt.NVarS+EstimOpt.NVarA*NVarMOld+1:end),pv(Results.bhat(EstimOpt.NVarA+EstimOpt.NVarS+EstimOpt.NVarA*NVarMOld+1:end),Results.std(EstimOpt.NVarA+EstimOpt.NVarS+EstimOpt.NVarA*NVarMOld+1:end))];
    Results.DetailsNLT0 = NaN(EstimOpt.NVarA,4);
    Results.DetailsNLT0(EstimOpt.NLTVariables,:) = Results.DetailsNLT;
end
if EstimOpt.NVarS > 0
    Results.DetailsS = [];
    Results.DetailsS(:,1) = Results.bhat(EstimOpt.NVarA*(1+NVarMOld)+1:EstimOpt.NVarA*(1+NVarMOld)+EstimOpt.NVarS);
    Results.DetailsS(:,3:4) = [Results.std(EstimOpt.NVarA*(1+NVarMOld)+1:EstimOpt.NVarA*(1+NVarMOld)+EstimOpt.NVarS),pv(Results.bhat(EstimOpt.NVarA*(1+NVarMOld)+1:EstimOpt.NVarA*(1+NVarMOld)+EstimOpt.NVarS),Results.std(EstimOpt.NVarA*(1+NVarMOld)+1:EstimOpt.NVarA*(1+NVarMOld)+EstimOpt.NVarS))];
end
if ~isempty(EstimOpt.ExpB)
    Results.bhat = estimated.bhat;
    Results.std = estimated.std;
end


%% Template filling


Template1 = {'DetailsA'};
Template2 = {'DetailsA'};
Names.DetailsA = EstimOpt.NamesA;
Heads.DetailsA = {'';'tb'};
ST = {'DetailsA'};

if NVarMOld > 0
    Template1 = [Template1,'DetailsM'];
    Template2 = [Template2;'DetailsM'];
    Heads.DetailsM(:,2) = [EstimOpt.NamesM;{'lb'}];
    Heads.DetailsM(1:2,1) = {'Interactions';'lc'};
    ST = [ST,'DetailsM'];
end

if EstimOpt.NVarNLT > 0
    Template1 = [Template1,'DetailsNLT0'];
    Template2 = [Template2;'DetailsNLT0'];
    ST = [ST,'DetailsNLT0'];
    if EstimOpt.NLTType == 1
        Heads.DetailsNLT0 = {'Box-Cox transformation parameters'};
        Heads.DetailsNLT0(2,:) = {'tb'};
    elseif EstimOpt.NLTType == 2
        Heads.DetailsNLT0 = {'Yeo-Johnson transformation parameters'};
        Heads.DetailsNLT0(2,:) = {'tb'};
    end
end

if EstimOpt.NVarS > 0
    Temp = cell(1,size(Template1,2));
    Temp(1,1) = {'DetailsS'};
    Template1 = [Template1;Temp];
    Template2 = [Template2;'DetailsS'];
    Names.DetailsS = EstimOpt.NamesS;
    Heads.DetailsS = {'Covariates of Scale'};
    Heads.DetailsS(2,:) = {'tb'};
    ST = [ST,'DetailsS'];
end

%% Header

Head = cell(1,2);
Head(1,1) = {'MNL'};
if EstimOpt.WTP_space > 0
    Head(1,2) = {'in WTP-space'};
else
    Head(1,2) = {'in preference-space'};
end

%% Footer

Tail = cell(16,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:16,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Optimization method';'Gradient';'Hessian'};

if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    Tail(3:11,2) = num2cell(Results.stats);
end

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
            outHessian = [outHessian,differences];
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        outHessian = 'user-supplied, BHHH, ';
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

function H = mnlHessian(Y,Xa,W,NAlt,b)
% Analytical Hessian of the negative log-likelihood of a preference-space MNL:
% sum over choice tasks of W * sum_j P_j (x_j - xbar)(x_j - xbar)'.
k = size(Xa,2);
N = numel(Y)/NAlt;
v = reshape(Xa*b(1:k),[NAlt,N]);
P = exp(v - max(v,[],1));
P(isnan(P)) = 0;
P = P./sum(P,1);
XX = reshape(Xa,[NAlt,N,k]);
XX(isnan(XX)) = 0;
Xbar = reshape(sum(P.*XX,1),[N,k]);
H = zeros(k);
for j = 1:NAlt
    D = reshape(XX(j,:,:),[N,k]) - Xbar;
    H = H + D'*(D.*(P(j,:)'.*W(:)));
end
H = (H + H')/2;
end

function g = mnlGradient(INPUT,EstimOpt,OptimOpt,b)
% Analytical gradient of the objective (weighted negative log-likelihood).
OptimOpt.GradObj = 'on';
OptimOpt.Hessian = 'off';
[~,g] = LL_mnl_MATlike(INPUT.Y,INPUT.Xa,INPUT.Xm,INPUT.Xs,INPUT.W,EstimOpt,OptimOpt,b);
g = g(:);
end

function [f,g,h] = checkedPoint(LLfun,B)
% Trial points without a finite likelihood: f = NaN, the optimizer rejects the point, as in the other models.
g = [];
switch nargout
    case {0,1}, f = LLfun(B);
    case 2, [f,g] = LLfun(B);
    otherwise, [f,g,h] = LLfun(B);
end
f = trial_points('check','MNL',f,g,f,g(:)');
end

function label = optimHessianApproximation(OptimOpt)
% Name of the optimizer's Hessian approximation. HessUpdate exists in the
% options of fminunc only, not in those of fmincon (EstimOpt.ConstVarActive = 1).
if isprop(OptimOpt,'HessianApproximation')
    label = OptimOpt.HessianApproximation;
elseif isprop(OptimOpt,'HessUpdate') % fminunc of older versions of MATLAB
    label = OptimOpt.HessUpdate;
else
    label = OptimOpt.Hessian;
end
if iscell(label), label = sprintf('%s(%d)',label{1},label{2}); else, label = char(label); end
end

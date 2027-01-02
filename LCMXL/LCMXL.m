function Results = LCMXL(INPUT,Results_old,EstimOpt,OptimOpt)
% LCMXL creates Latent Class Mixed Multinomial Model.
% LCMXL combines both latent classes from LC and parameters continuous distribution from MXL. Use NClass from LC and Dist from MXL for proper setup.
%
% Syntax:   LCMXL(INPUT,EstimOpt,OptimOpt)
%           LCMXL(INPUT,Results_old,EstimOpt,OptimOpt)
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
%
% LCMXL parameter options:
% •	Dist = 0; distribution of random parameters, by default set to normal. One value, one for each attribute, or one for each attribute and class:
% o	-1 - constant,
% o	0 - normal,
% o	1 - lognormal,
% o	2 - max(b,0) of a normal b (usually no standard errors with the observed Hessian: use HessEstFix = 1)
%   Other codes are an error.
% •	FullCov = 0; set to 1 for correlated random parameters, 0 if not
% •	Scores = 0; set to 1 for Results.PScores (posterior class probabilities) and Results.BScores (posterior means of the coefficients)
% INPUT.Xc holds covariates of class membership, INPUT.Xs covariates of scale; INPUT.Xm is not used. Order of the parameters: means of all classes, standard
% deviations (FullCov = 1: Cholesky factors by columns) of all classes, covariates of scale of all classes, class membership of classes 1 to NClass-1.
%
%
% LCMXL class options:
% •	NClass = 2; number of latent classes
% •	NamesC – names of the covariates of class membership (INPUT.Xc)
% •	BActiveClass – not used by LCMXL (it works in LC only); a value given here is ignored, with a warning
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; LCMXL in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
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
% o	5 - use central differences at the solution, of the analytical gradient or, with a numerical gradient, of the log-likelihood; changed to 3 with Dist = 2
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
% Results.diagnostics.Simulator holds the draw-set check: the respondents' draw
% blocks are rotated by half the sample and the gradient is re-evaluated at the
% reported estimate, which says how far the estimate would move, in standard
% errors. A move above one standard error raises a warning - the reported point
% is then a maximum of this draw set rather than of the likelihood
% (Tools/simDiagnostics.m, DRAWS.md).
%
%
% For drawing and simulations:
% •	HaltonSkip = 0; Sobol default (1 for Halton); rows to skip
% •	HaltonLeap = 0; specify no of rows in halton sequence to leap
% •	Draws = 6; specify draws type, by default Sobol with scrambling. Options:
% o	1 - pseudo-random,
% o	2 - Latin Hypercube,
% o	3 - Halton,
% o	4 - Halton RR scrambled,
% o	5 - Sobol,
% o	6 - Sobol MAO scrambled
% o	7 - modified Latin hypercube (MLHS)
% •	NRep = 1024; Sobol default (1000 for other rules); specify no. of draws for numerical simulation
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
% Seeds by default:
% •	Seed1 = 179424673
%
% Example:
%    Results.LCMXL = LCMXL(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

% save tmp_LCMXL
% return

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];


%% Check data and inputs


if exist('dceSEBound','file') ~= 2 % needed after the estimation
    error('DCE:ToolsVersion','LCMXL needs a newer version of the Tools library: update it together with DCE (https://github.com/czaj/Tools).')
end
if nargin < 3 % check no. of inputs
    error('Too few input arguments for LCMXL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % LCMXL(INPUT,EstimOpt,OptimOpt), without earlier results
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

if isfield(EstimOpt,'NClass') == 0
    EstimOpt.NClass = 2;
end
if ~isscalar(EstimOpt.NClass) || EstimOpt.NClass < 2 || EstimOpt.NClass ~= round(EstimOpt.NClass)
    error('LCMXL:NClass','EstimOpt.NClass must be an integer of at least 2 (it is %s) - a model with one class is MXL',mat2str(EstimOpt.NClass))
end
if ~isscalar(EstimOpt.HessEstFix) || ~ismember(EstimOpt.HessEstFix,0:5)
    error('LCMXL:HessEstFix','EstimOpt.HessEstFix must be 0, 1, 2, 3, 4 or 5 (it is %s)',mat2str(EstimOpt.HessEstFix))
end

disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','LCMXL model with '); cprintf('Black',num2str(EstimOpt.NClass)); cprintf('Black','  classes ...\n');
else
    disp(num2str(EstimOpt.NClass,'Estimating LCMXL model with %1.0f classes ...'))
end

if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if EstimOpt.FullCov ~= 0 && isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    error('LCMXL:Correlated','Correlations of some of the coefficients only (EstimOpt.Correlated) are possible in MXL and HMXL with EstimOpt.FullCov = 1.')
end
if isfield(EstimOpt,'WTP_space') == 0
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0
    EstimOpt.WTP_matrix = [];
end

if EstimOpt.FullCov == 0
    disp('with non-correlated random parameters ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space.')
    else
        disp('in preference-space.')
    end
else
    disp('with correlated random parameters ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space.')
    else
        disp('in preference-space.')
    end
end

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,EstimOpt.NClass*EstimOpt.NVarA);
    if EstimOpt.WTP_space == 0
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality \n')
    else
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality (monetary parameters assumed log-normal) \n')
        EstimOpt.Dist = reshape(EstimOpt.Dist,[EstimOpt.NVarA,EstimOpt.NClass]);
        EstimOpt.Dist(end-EstimOpt.WTP_space+1:end,:) = 1; % cost in WTP-space models log-normally distributed
        EstimOpt.Dist = reshape(EstimOpt.Dist,[1,EstimOpt.NVarA*EstimOpt.NClass]);
    end
elseif numel(EstimOpt.Dist) == 1
    EstimOpt.Dist = EstimOpt.Dist*ones(1,EstimOpt.NClass*EstimOpt.NVarA);
elseif numel(EstimOpt.Dist) == EstimOpt.NVarA
    EstimOpt.Dist = repmat(EstimOpt.Dist(:)',[1,EstimOpt.NClass]);
elseif numel(EstimOpt.Dist) ~= EstimOpt.NClass*EstimOpt.NVarA % NVarA x NClass, as in Results.EstimOpt, is right
    EstimOpt.Dist = zeros(1,EstimOpt.NClass*EstimOpt.NVarA);
    if EstimOpt.WTP_space == 0
        cprintf(rgb('DarkOrange'),'WARNING: incorrect number of distributions for random parameters specified - overriding user setting and assuming normality \n')
    else
        cprintf(rgb('DarkOrange'),'WARNING: incorrect number of distributions for random parameters specified - overriding user setting and assuming normality (monetary parameters assumed log-normal) \n')
        EstimOpt.Dist = reshape(EstimOpt.Dist,[EstimOpt.NVarA,EstimOpt.NClass]);
        EstimOpt.Dist(end-EstimOpt.WTP_space+1:end,:) = 1; % cost in WTP-space models log-normally distributed
        EstimOpt.Dist = reshape(EstimOpt.Dist,[1,EstimOpt.NVarA*EstimOpt.NClass]);
    end
else
    EstimOpt.Dist = EstimOpt.Dist(:)';
end
if any(~ismember(EstimOpt.Dist,[-1 0 1 2]))
    % other codes were taken for normal with pseudo-random draws and for mean + sd*u, u uniform on (0,1), with quasi-random draws
    error('LCMXL:Dist','LCMXL offers the distributions -1 (constant), 0 (normal), 1 (lognormal) and 2 (spike) only - EstimOpt.Dist = %s',mat2str(EstimOpt.Dist))
end
disp(['Random parameters distributions: ',num2str(EstimOpt.Dist),' (-1 - constant, 0 - normal, 1 - lognormal, 2 - spike)'])

if EstimOpt.WTP_space > 0 && sum(EstimOpt.Dist(end-EstimOpt.WTP_space+1:end) == 1) > 0 && any(mean(INPUT.Xa(:,end-EstimOpt.WTP_space+1:end)) >= 0)
    cprintf(rgb('DarkOrange'),'WARNING: Cost attributes with log-normally distributed parameters should enter utility function with a ''-'' sign \n')
end

if isfield(INPUT, 'Xc') == 0 || numel(INPUT.Xc) == 0
    INPUT.Xc = ones(size(INPUT.Y,1),1);
else
    INPUT.Xc = [ones(size(INPUT.Y,1),1),INPUT.Xc];
end

if det(INPUT.Xc'*INPUT.Xc) == 0
    error('Xc matrix contains collinear variables')
end

EstimOpt.NVarC = size(INPUT.Xc,2); % no. of variables explaining class probabilities

if isfield(INPUT,'Xs') == 0 || numel(INPUT.Xs) == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarS = size(INPUT.Xs,2); % no. of variables explaining class probabilities

if isfield(INPUT,'Xm') && size(INPUT.Xm,2) > 0
    cprintf(rgb('DarkOrange'),'WARNING: Covariates of means (INPUT.Xm) are not available in the LCMXL model and are not used \n')
end
if isfield(EstimOpt,'BActiveClass') && any(EstimOpt.BActiveClass(:) == 0)
    cprintf(rgb('DarkOrange'),'WARNING: EstimOpt.BActiveClass (coefficients equal in all classes) is not available in the LCMXL model and is not used \n')
end

if isfield(EstimOpt,'Scores') == 0
    EstimOpt.Scores = 0;
end

if EstimOpt.WTP_space > 0
    if isfield(EstimOpt,'WTP_matrix') == 0
        WTP_att = (EstimOpt.NVarA-EstimOpt.WTP_space)/EstimOpt.WTP_space;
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
    if isfield(EstimOpt,'NamesC') == 0 || isempty(EstimOpt.NamesC) || length(EstimOpt.NamesC) ~= (EstimOpt.NVarC-1)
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


%% Starting values


EstimOpt.jitter1 = 0.8; % Jittering parameter (relative) for MNL or MXL starting values (attributes)
EstimOpt.jitter2 = 0.3; % Jittering parameter (absolute) for class probabilities starting values

if EstimOpt.FullCov == 0
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,(2*EstimOpt.NVarA + EstimOpt.NVarS)*EstimOpt.NClass + EstimOpt.NVarC*(EstimOpt.NClass - 1),'LCMXL_d',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'LCMXL_d') && isfield(Results_old.LCMXL_d,'b0') % starting values provided
        Results_old.LCMXL_d.b0_old = Results_old.LCMXL_d.b0(:);
        Results_old.LCMXL_d = rmfield(Results_old.LCMXL_d,'b0');
        if length(Results_old.LCMXL_d.b0_old) ~= (2*EstimOpt.NVarA + EstimOpt.NVarS)*EstimOpt.NClass + EstimOpt.NVarC*(EstimOpt.NClass - 1)
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.LCMXL_d = rmfield(Results_old.LCMXL_d,'b0_old');
        else
            b0 = Results_old.LCMXL_d.b0_old(:);
            disp('Using provided LCMXL_d starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if isfield(Results_old,'LC') && isfield(Results_old.LC,'bhat')
            disp('Using LC coefficients for starting values')
            Results_old.LC.bhat = Results_old.LC.bhat(:);
            tmp = Results_old.LC.bhat(1:EstimOpt.NVarA*EstimOpt.NClass);
            if EstimOpt.WTP_space > 0
                tmp = reshape(tmp,[EstimOpt.NVarA,EstimOpt.NClass]);
                tmp(end-EstimOpt.WTP_space+1:end,:) = log(abs(tmp(end - EstimOpt.WTP_space+1:end,:)));
                tmp = reshape(tmp,[EstimOpt.NVarA*EstimOpt.NClass,1]);
            end
            b0 = [tmp;0.3*ones(EstimOpt.NVarA*EstimOpt.NClass,1);Results_old.LC.bhat(EstimOpt.NClass*EstimOpt.NVarA+1:end)];
        elseif isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat')
            disp('Using MXL_d coefficients for starting values')
            Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
            b0 = [Results_old.MXL_d.bhat(repmat(reshape(1:2*EstimOpt.NVarA,[EstimOpt.NVarA,2]),[EstimOpt.NClass,1]),:).*(EstimOpt.jitter1.*unifrnd(0,ones(2*EstimOpt.NVarA.*EstimOpt.NClass,1)));zeros(EstimOpt.NVarS*EstimOpt.NClass,1);EstimOpt.jitter2+unifrnd(-1,ones(EstimOpt.NVarC.*(EstimOpt.NClass-1),1))];
        elseif isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
            disp('Using MNL results as starting values')
            Results_old.MNL.bhat = Results_old.MNL.bhat(:);
            if EstimOpt.WTP_space > 0
                Results_old.MNL.bhat(EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA) = log(abs(Results_old.MNL.bhat(EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA))); % the monetary attributes; MNL has its scale covariates after them
            end
            % means; st. deviations; scale covariates; class membership
            b0 = [Results_old.MNL.bhat((1:EstimOpt.NVarA)'*ones(1,EstimOpt.NClass),:).*(EstimOpt.jitter1.*unifrnd(0,ones(EstimOpt.NVarA.*EstimOpt.NClass,1)));0.3*ones(EstimOpt.NVarA*EstimOpt.NClass,1);zeros(EstimOpt.NVarS*EstimOpt.NClass,1);EstimOpt.jitter2+unifrnd(-1,ones(EstimOpt.NVarC.*(EstimOpt.NClass-1),1))];
        else
            error('No starting values available - run MNL, LC or MXL_d first')
        end
    end

else % EstimOpt.FullCov == 1
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NClass*(EstimOpt.NVarA + sum(1:EstimOpt.NVarA) + EstimOpt.NVarS) + EstimOpt.NVarC*(EstimOpt.NClass - 1),'LCMXL',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'LCMXL') && isfield(Results_old.LCMXL,'b0') % starting values provided
        Results_old.LCMXL.b0_old = Results_old.LCMXL.b0(:);
        Results_old.LCMXL = rmfield(Results_old.LCMXL,'b0');
        if length(Results_old.LCMXL.b0_old) ~= EstimOpt.NClass*(EstimOpt.NVarA + sum(1:EstimOpt.NVarA) + EstimOpt.NVarS) + EstimOpt.NVarC*(EstimOpt.NClass - 1)
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.LCMXL = rmfield(Results_old.LCMXL,'b0_old');
        else
            b0 = Results_old.LCMXL.b0_old(:);
            disp('Using provided LCMXL starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if isfield(Results_old,'LCMXL_d') && isfield(Results_old.LCMXL_d,'bhat')
            disp('Using LCMXL_d coefficients for starting values')
            Results_old.LCMXL_d.bhat = Results_old.LCMXL_d.bhat(:);
%             b0 = zeros(2*(EstimOpt.NVarA+sum(1:EstimOpt.NVarA))+EstimOpt.NVarC*(EstimOpt.NClass-1),1);
%             b0(EstimOpt.NClass*(EstimOpt.NVarA+sum(1:EstimOpt.NVarA))+1:end) = Results_old.LCMXL_d.bhat(2*EstimOpt.NVarA*EstimOpt.NClass+1:end);
%             for i = 1:EstimOpt.NClass
%                 vc_tmp = diag(Results_old.LCMXL_d.bhat(EstimOpt.NVarA*EstimOpt.NClass+1+(i-1)*EstimOpt.NVarA:EstimOpt.NVarA*EstimOpt.NClass+i*EstimOpt.NVarA));
%                 b0(EstimOpt.NVarA*EstimOpt.NClass+1+(i-1)*sum(1:EstimOpt.NVarA):EstimOpt.NVarA*EstimOpt.NClass+i*sum(1:EstimOpt.NVarA)) = vc_tmp(tril(ones(size(vc_tmp))) == 1);
%             end
            b0 = Results_old.LCMXL_d.bhat(1:EstimOpt.NVarA*EstimOpt.NClass);
            for i = 1:EstimOpt.NClass
                % the st. deviations themselves on the diagonal of the factor (not their squares): the model with
                % correlations starts at the solution of the one without
                vc_tmp = diag(Results_old.LCMXL_d.bhat(EstimOpt.NVarA*EstimOpt.NClass+(i-1)*EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NClass+(i-1)+1)));
                b0 = [b0;vc_tmp(tril(ones(size(vc_tmp))) == 1)]; %#ok<AGROW>
            end
            b0 = [b0;Results_old.LCMXL_d.bhat(EstimOpt.NVarA*(EstimOpt.NClass+(EstimOpt.NClass-1)+1)+1:end)];
        elseif isfield(Results_old,'LC') && isfield(Results_old.LC,'bhat')
            disp('Using LC coefficients for starting values')
            Results_old.LC.bhat = Results_old.LC.bhat(:);
            b0 = [Results_old.LC.bhat(1:EstimOpt.NVarA*EstimOpt.NClass);zeros(sum(1:EstimOpt.NVarA)*EstimOpt.NClass,1);Results_old.LC.bhat(EstimOpt.NClass*EstimOpt.NVarA+1:end)];
        elseif isfield(Results_old,'MXL') && isfield(Results_old.MXL,'bhat')
            disp('Using MXL coefficients for starting values')
            Results_old.MXL.bhat = Results_old.MXL.bhat(:);
            b0_tmp = [Results_old.MXL.bhat(repmat((1:EstimOpt.NVarA)',[EstimOpt.NClass,1]));Results_old.MXL.bhat(repmat(((EstimOpt.NVarA+1):(EstimOpt.NVarA+sum(1:EstimOpt.NVarA)))',[EstimOpt.NClass,1]))];
            b0 = [b0_tmp.*(EstimOpt.jitter1.*unifrnd(0,ones((EstimOpt.NVarA+sum(1:EstimOpt.NVarA))*EstimOpt.NClass,1)));zeros(EstimOpt.NVarS*EstimOpt.NClass,1);EstimOpt.jitter2+unifrnd(-1,ones(EstimOpt.NVarC.*(EstimOpt.NClass-1),1))];
        elseif isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
            disp('Using MNL results as starting values')
            Results_old.MNL.bhat = Results_old.MNL.bhat(:);
            b0 = [Results_old.MNL.bhat((1:EstimOpt.NVarA)'*ones(1,EstimOpt.NClass),:) .* ... % the attributes only: MNL has its scale covariates after them
                (EstimOpt.jitter1 .* unifrnd(0,ones(EstimOpt.NVarA.*EstimOpt.NClass,1))) ; zeros(EstimOpt.NVarS*EstimOpt.NClass,1); ...
                zeros(sum(1:EstimOpt.NVarA)*EstimOpt.NClass,1); EstimOpt.jitter2 + unifrnd(-1,ones(EstimOpt.NVarC.*(EstimOpt.NClass-1),1))];
        else
            error('No starting values available - run MNL, LC or MXL first')
        end
    end
end

NVarB = EstimOpt.NClass*(2*EstimOpt.NVarA + (EstimOpt.FullCov ~= 0)*EstimOpt.NVarA*(EstimOpt.NVarA-1)/2 + EstimOpt.NVarS) + EstimOpt.NVarC*(EstimOpt.NClass - 1);
if length(b0) ~= NVarB
    error('LCMXL:StartingValues','The starting values made from earlier results have %d elements, the model has %d parameters - the earlier model must have the same attributes, number of classes and covariates (INPUT.Xc, INPUT.Xs); or provide b0',length(b0),NVarB)
end


%% Optimization Options


if isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
end

if sum(EstimOpt.Dist == -1) > 0
    if isfield(EstimOpt,'BActive') == 0 || isempty(EstimOpt.BActive)
        EstimOpt.BActive = ones(1,length(b0));
    end
    % Constant coefficients (Dist = -1) have no dispersion: their st. deviations (FullCov = 0) or all loadings in their
    % rows and columns of the Cholesky factor (FullCov = 1) are zero and held, whatever the starting values (as in MXL)
    if EstimOpt.FullCov == 0
        EstimOpt.BActive(EstimOpt.NVarA*EstimOpt.NClass+find(EstimOpt.Dist == -1)) = 0;
        b0(EstimOpt.NVarA*EstimOpt.NClass+find(EstimOpt.Dist == -1)) = 0;
    elseif EstimOpt.FullCov == 1
        for i = 1:EstimOpt.NClass
            Vt = tril(ones(EstimOpt.NVarA));
            Vt(EstimOpt.Dist((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA) == -1,:) = 0;
            Vt(:,EstimOpt.Dist((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA) == -1) = 0;
            EstimOpt.BActive(EstimOpt.NVarA*EstimOpt.NClass+(i-1)*sum(1:EstimOpt.NVarA)+1:EstimOpt.NVarA*EstimOpt.NClass+i*sum(1:EstimOpt.NVarA)) = EstimOpt.BActive(EstimOpt.NVarA*EstimOpt.NClass+(i-1)*sum(1:EstimOpt.NVarA)+1:EstimOpt.NVarA*EstimOpt.NClass+i*sum(1:EstimOpt.NVarA)).*Vt(tril(ones(size(Vt))) ~= 0)';
            b0(EstimOpt.NVarA*EstimOpt.NClass+(i-1)*sum(1:EstimOpt.NVarA)+1:EstimOpt.NVarA*EstimOpt.NClass+i*sum(1:EstimOpt.NVarA)) = b0(EstimOpt.NVarA*EstimOpt.NClass+(i-1)*sum(1:EstimOpt.NVarA)+1:EstimOpt.NVarA*EstimOpt.NClass+i*sum(1:EstimOpt.NVarA)).*Vt(tril(ones(size(Vt))) ~= 0);
        end
    end
end

if EstimOpt.ConstVarActive == 1
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        error('Are there any constraints on model parameters (EstimOpt.ConstVarActive)? Constraints not provided (EstimOpt.BActive).')
    elseif length(b0) ~= length(EstimOpt.BActive)
        error('Check no. of constraints')
    end
    disp(['Initial values: ' mat2str(b0',2)])
    disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
else
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        EstimOpt.BActive = ones(1,length(b0));
        disp(['Initial values: ' mat2str(b0',2)])
    else
        if length(b0) ~= length(EstimOpt.BActive)
            error('Check no. of constraints')
        else
            disp(['Initial values: ' mat2str(b0',2)])
            disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
        end
    end
end

if ~isfield(EstimOpt,'BActiveClass') || isempty(EstimOpt.BActiveClass) || sum(EstimOpt.BActiveClass == 0) == 0
    EstimOpt.BActiveClass = ones(EstimOpt.NVarA,1);
end


%% Generate pseudo-random Draws

EstimOpt = dceSimulationDefaults(EstimOpt);


callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % the draws are seeded with Seed1: the caller's random stream (the object itself) is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
    rng(EstimOpt.Seed1);
end
cprintf('Simulation with ');
cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);

if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('Draws \n');
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,EstimOpt.NClass*EstimOpt.NVarA); %to be cut down later
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('Draws \n');
    err_mtx = lhsnorm(zeros((EstimOpt.NClass*EstimOpt.NVarA)*EstimOpt.NP,1),diag(ones((EstimOpt.NClass*EstimOpt.NVarA)*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,EstimOpt.NClass*EstimOpt.NVarA]);
elseif EstimOpt.Draws >= 3 % Quasi random Draws
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,EstimOpt.NClass*EstimOpt.NVarA);

    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx(:,EstimOpt.Dist < 3) = icdf('Normal',err_mtx(:,EstimOpt.Dist < 3),0,1); %to be cut down later
    else % this is for very large number of Draws * variables
        for i = 1:EstimOpt.NClass*EstimOpt.NVarA
            if EstimOpt.Dist(i) < 3
                err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
            else
                error('weibull does not work in LCMXL')
            end
        end
    end
end
err_mtx(:,EstimOpt.Dist == -1) = 0; % constant coefficients: no draws, whatever the type of draws


%% Display Options


if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

% LL_lcmxl has the analytical gradient for unavailable alternatives, several monetary attributes and distributions
% that differ between classes if it can use its compact code (the same condition there); the old code has not
Compact = all(EstimOpt.Dist < 2) && ismember(EstimOpt.FullCov,[0 1]) && (EstimOpt.WTP_space == 0 || all(ismember(EstimOpt.WTP_matrix,EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA)));

if any(EstimOpt.MissingAlt(:) == 1) && EstimOpt.NumGrad == 0 && ~Compact
    EstimOpt.NumGrad = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - missing alternatives not supported by analytical gradient \n')
end

if any(EstimOpt.Dist > 1) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - analytical gradient available for normally or lognormally distributed parameters only \n')
end

if EstimOpt.WTP_space > 1 && EstimOpt.NumGrad == 0 && ~Compact
    EstimOpt.NumGrad = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - WTP_space > 1 not supported by analytical gradient \n')
end

cond = sum(reshape(EstimOpt.Dist',[EstimOpt.NVarA,EstimOpt.NClass]),2);
cond = sum((cond > 0).*(cond < EstimOpt.NClass));
if cond > 0 && EstimOpt.NumGrad == 0 && ~Compact
    EstimOpt.NumGrad = 1;
    disp('Setting user-supplied gradient to numerical - particular random parameter combinations not supported by analytical gradient \n')
end

if strcmp(OptimOpt.Algorithm,'trust-region') && EstimOpt.NumGrad == 1 && ~(isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Hessian,'user-supplied'))
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient and Hessian on (numerical gradient, BHHH) - the trust-region algorithm needs them without an analytical gradient \n')
    OptimOpt.GradObj = 'on';
    OptimOpt.Hessian = 'user-supplied';
end

if (isfield(EstimOpt,'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    OptimOpt.Hessian = 'off';
end

if EstimOpt.RobustStd == 1 && (EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2)
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors, they do not matter for BHHH approximation of hessian \n')
end

% With Dist = 2, max(b,0), the simulated likelihood has a kink wherever a draw crosses zero: its numerical Hessian is
% usually not positive definite, so the BHHH matrix is kept where the optimizer has it
Kinks = any(EstimOpt.Dist == 2);
KeepBHHH = Kinks && isequal(OptimOpt.Algorithm,'trust-region') && isequal(OptimOpt.Hessian,'user-supplied');
if EstimOpt.HessEstFix == 0 && KeepBHHH && any(INPUT.W ~= 1) % the matrix supplied to the optimizer has the weights squared
    EstimOpt.HessEstFix = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to 1 - with weights the BHHH matrix is calculated again for the standard errors \n')
end
if EstimOpt.HessEstFix == 0 && ~KeepBHHH && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
differences = 'ex-post calculated as central differences of the analytical gradient'; % HessEstFix = 5
if ~(isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0)
    differences = 'ex-post calculated as central differences of the log-likelihood (hessianFromValues)';
end
if Kinks && EstimOpt.HessEstFix == 5
    EstimOpt.HessEstFix = 3;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 5 to 3 - the likelihood with Dist = 2 has kinks. The numerical Hessian is usually not positive definite and gives no standard errors; EstimOpt.HessEstFix = 1 (BHHH) gives them \n')
elseif Kinks && EstimOpt.HessEstFix >= 3
    cprintf(rgb('DarkOrange'),'WARNING: With Dist = 2 the numerical Hessian is usually not positive definite and there are no standard errors - EstimOpt.HessEstFix = 1 (BHHH) gives them \n')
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
            cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ') % LL_lcmxl_MATlike supplies BHHH whatever ApproxHess says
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


%% Rescructure data


[~,RowsP] = max(reshape(INPUT.MissingInd,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]) == 0,[],1);
RowsP = RowsP + (0:EstimOpt.NP-1)*EstimOpt.NAlt*EstimOpt.NCT; % the first row of the first completed choice task of every respondent
INPUT.XXc = INPUT.Xc(RowsP,:); % NP x NVarC

INPUT.YYY = reshape(INPUT.Y,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP]);
idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP])) == EstimOpt.NAlt;
INPUT.YYY(idx(ones(EstimOpt.NAlt,1),:,:) == 1) = NaN; % replace YYY in missing choice-tasks with NaN
INPUT.YY = reshape(INPUT.YYY,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);

INPUT.Xa(INPUT.MissingInd == 1,:) = NaN;
INPUT.XXa = reshape(INPUT.Xa,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP,EstimOpt.NVarA]);
INPUT.XXa = permute(INPUT.XXa,[1 3 2]); % NAlt*NCT x NVarA  x NP

EstimOpt.Dist = reshape(EstimOpt.Dist,[EstimOpt.NVarA,EstimOpt.NClass]);

err_sliced = err_mtx'; % NVarA*class x NRep * NP
if isfield(EstimOpt,'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_sliced;
end

EstimOpt.indx1 = [];
EstimOpt.indx2 = [];
if EstimOpt.NumGrad == 0 && EstimOpt.FullCov == 1
    for i = 1:EstimOpt.NVarA
        EstimOpt.indx1 = [EstimOpt.indx1,i:EstimOpt.NVarA];
        EstimOpt.indx2 = [EstimOpt.indx2,i*ones(1,EstimOpt.NVarA+1-i)];
    end
    tmp1 = EstimOpt.indx1;
    tmp2 = EstimOpt.indx2;
    for j = 1:(EstimOpt.NClass-1)
        tmp1 = tmp1+EstimOpt.NVarA;
        tmp2 = tmp2+EstimOpt.NVarA;
        EstimOpt.indx1 = [EstimOpt.indx1,tmp1];
        EstimOpt.indx2 = [EstimOpt.indx2,tmp2];
    end
end


%% Estimation


LLfun = @(B) LL_lcmxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the masked gradient alone does not hold them with trust-region and the built-in Hessian
    LLfun = @(B) LL_lcmxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,INPUT.W,EstimOpt,OptimOpt,B.*~held + b0(:).*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','LCMXL',OptimOpt);
if EstimOpt.ConstVarActive == 0

    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end

elseif EstimOpt.ConstVarActive == 1 % equality constraints

    EstimOpt.CONS1 = diag(1 - EstimOpt.BActive);
    EstimOpt.CONS1(sum(EstimOpt.CONS1,1) == 0,:) = [];
    EstimOpt.CONS2 = EstimOpt.CONS1*b0(:); % parameters with BActive = 0 are held at their starting values
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    end
end


%% Output


Results = trial_points('finish','LCMXL',Results,LL);
Results.LL = -LL;
Results.LLdetailed = LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
Results.LLdetailed = Results.LLdetailed.*INPUT.W;

if any(INPUT.MissingInd == 1) % In case of some missing data
    idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP])) == EstimOpt.NAlt;
    idx = sum(reshape(idx,[EstimOpt.NCT,EstimOpt.NP]),1)'; % no. of missing NCT for every respondent
    idx = EstimOpt.NCT - idx;
    R2 = mean(exp(-Results.LLdetailed./idx),1);
else
    R2 = mean(exp(-Results.LLdetailed/EstimOpt.NCT),1);
end

Results.LL = -LL;
Results.b0_old = b0;
if EstimOpt.Scores ~= 0
    %[Results.PScores,Results.BScores] = BayesScoresLCMXL(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
    [Results.PScores,Results.BScores] = BayesScoresLCMXL(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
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
    if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
        [~,Results.jacobian] = LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
    else
        f = LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    Results.jacobian = INPUT.W.*Results.jacobian;
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),Results.bhat);
    Results.jacobian = INPUT.W.*Results.jacobian;
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for LCMXL \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
        Results.hess = hessianFromGradient(@(B) lcmxlGradient(INPUT,EstimOpt,err_sliced,B),Results.bhat,EstimOpt.BActive);
    else
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),1),Results.bhat,EstimOpt.BActive);
    end
end
if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
end
EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'LCMXL',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'LCMXL', ...
    @(B) LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end

% Simulator diagnostics: whether the reported optimum survives an equally valid
% assignment of the draw blocks to respondents. One gradient evaluation.
[Results.diagnostics.Simulator,SimDiagnosticsTail] = dceSimDiagnostics(Results,EstimOpt,INPUT.W,'LCMXL', ...
    err_sliced,@(B,E) LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,E,EstimOpt,B));
V = INPUT.XXc*reshape([Results.bhat(end-EstimOpt.NVarC*(EstimOpt.NClass-1)+1:end);zeros(EstimOpt.NVarC,1)],[EstimOpt.NVarC,EstimOpt.NClass]);
V = exp(V-max(V,[],2));
[Results.diagnostics.SEBound,rows] = dceSEBound(Results,EstimOpt,INPUT.W,'LCMXL',[],mean(V./sum(V,2),1)); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % smallest possible standard errors, SD/sqrt(N*class share)
if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
        [~,Results.jacobian] = LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.jacobian = numdiff(@(B) INPUT.W.*LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,B),Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
    Results.ihess = (Results.ihess + Results.ihess')/2; % the product is symmetric up to rounding only
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;
Results.std(imag(Results.std) ~= 0) = NaN;

if EstimOpt.FullCov == 0
    std_out = Results.std(EstimOpt.NClass*EstimOpt.NVarA+1:EstimOpt.NClass*EstimOpt.NVarA+EstimOpt.NClass*EstimOpt.NVarA);
    std_out(imag(Results.std(EstimOpt.NClass*EstimOpt.NVarA+1:EstimOpt.NClass*EstimOpt.NVarA+EstimOpt.NClass*EstimOpt.NVarA)) ~= 0) = NaN;
    for i = 1:EstimOpt.NClass
        Results.DetailsA(1:EstimOpt.NVarA,4*i-3) = Results.bhat((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA);
        Results.DetailsA(1:EstimOpt.NVarA,4*i-1:4*i) = [Results.std((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA),pv(Results.bhat((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA),Results.std((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA))];
        l = EstimOpt.NClass*EstimOpt.NVarA;

        Results.DetailsV(1:EstimOpt.NVarA,4*i-3) = abs(Results.bhat(l+(i-1)*EstimOpt.NVarA+1:l+i*EstimOpt.NVarA));
        Results.DetailsV(1:EstimOpt.NVarA,4*i-1:4*i) = [std_out((i-1)*EstimOpt.NVarA + 1:i*EstimOpt.NVarA),pv(abs(Results.bhat(l+(i-1)*EstimOpt.NVarA+1:l+i*EstimOpt.NVarA)),std_out((i-1)*EstimOpt.NVarA+1:i*EstimOpt.NVarA))];
        l = 2*EstimOpt.NClass*EstimOpt.NVarA;

        if EstimOpt.NVarS > 0
            Results.(['DetailsS',num2str(i)])(:,1) = Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS);
            Results.(['DetailsS',num2str(i)])(:,3:4) = [Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS),pv(Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS),Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS))];
            l = l+EstimOpt.NClass*EstimOpt.NVarS;
        end

        if i ~= EstimOpt.NClass
            Results.(['DetailsC',num2str(i)])(:,1) = Results.bhat(1+l+EstimOpt.NVarC*(i-1):l+EstimOpt.NVarC*i);
            Results.(['DetailsC',num2str(i)])(:,3:4) = [Results.std(1+l+EstimOpt.NVarC*(i-1):l+EstimOpt.NVarC*i),pv(Results.bhat(1+l+EstimOpt.NVarC*(i-1):l+EstimOpt.NVarC*i),Results.std(1+l+EstimOpt.NVarC*(i-1):l+EstimOpt.NVarC*i))];
        end
    end
    Results.(['DetailsC',num2str(i)]) = NaN([EstimOpt.NVarC,4]);
else
    for i = 1:EstimOpt.NClass
        Results.DetailsA(1:EstimOpt.NVarA,4*i-3) = Results.bhat((i-1)*EstimOpt.NVarA + 1:i*EstimOpt.NVarA);
        Results.DetailsA(1:EstimOpt.NVarA,4*i-1:4*i) = [Results.std((i-1)*EstimOpt.NVarA + 1:i*EstimOpt.NVarA),pv(Results.bhat((i-1)*EstimOpt.NVarA + 1:i*EstimOpt.NVarA),Results.std((i-1)*EstimOpt.NVarA + 1:i*EstimOpt.NVarA))];
        perClass = sum(1:EstimOpt.NVarA);
        idx = EstimOpt.NClass*EstimOpt.NVarA+(i-1)*perClass+(1:perClass);
        classOpt = struct('Dist',EstimOpt.Dist(:,i));
        block = sdtri(Results.bhat(idx),Results.ihess(idx,idx),classOpt);
        Results.DetailsV(:,4*i-3:4*i) = [block(:,1),zeros(EstimOpt.NVarA,1),block(:,2:3)];
        l = EstimOpt.NClass*(EstimOpt.NVarA+perClass);
        if EstimOpt.NVarS > 0
            Results.(['DetailsS',num2str(i)])(:,1) = Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS);
            Results.(['DetailsS',num2str(i)])(:,3:4) = [Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS), pv(Results.bhat(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS), Results.std(l+(i-1)*EstimOpt.NVarS+1:l+i*EstimOpt.NVarS))];
            l = l+EstimOpt.NClass*EstimOpt.NVarS;
        end
        if i ~= EstimOpt.NClass
            Results.(['DetailsC',num2str(i)])(:,1) = Results.bhat(l+(i-1)*EstimOpt.NVarC+1:l+i*EstimOpt.NVarC);
            Results.(['DetailsC',num2str(i)])(:,3:4) = [Results.std(l+(i-1)*EstimOpt.NVarC+1:l+i*EstimOpt.NVarC),pv(Results.bhat(l+(i-1)*EstimOpt.NVarC+1:l+i*EstimOpt.NVarC), Results.std(l+(i-1)*EstimOpt.NVarC+1:l+i*EstimOpt.NVarC))];
        end
    end
    Results.(['DetailsC',num2str(i)]) = NaN([EstimOpt.NVarC,4]);
end

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;

NSdSim = EstimOpt.NSdSim; % 1e4 unless set by the user
bclass = reshape([Results.bhat(end-EstimOpt.NVarC*(EstimOpt.NClass-1)+1:end);zeros(EstimOpt.NVarC,1)],[EstimOpt.NVarC,EstimOpt.NClass]);
if Results.HessDiagnostics.ValidInference
    try % as in LC, in case the block of Results.ihess is not numerically positive semidefinite (avoid mvnrnd error)
    bclass_sim = reshape([mvnrnd(Results.bhat(end-EstimOpt.NVarC*(EstimOpt.NClass-1)+1:end),Results.ihess(end-EstimOpt.NVarC*(EstimOpt.NClass-1)+1:end,end-EstimOpt.NVarC*(EstimOpt.NClass-1)+1:end),NSdSim)';zeros(EstimOpt.NVarC,NSdSim)],[EstimOpt.NVarC,EstimOpt.NClass,NSdSim]);
    catch % theErrorInfo
        bclass_sim = NaN(size(bclass,1),EstimOpt.NClass,NSdSim);
    end
else
    bclass_sim = NaN(size(bclass,1),EstimOpt.NClass,NSdSim);
end

V = INPUT.XXc*bclass;
V = exp(V - max(V,[],2));
Results.PClass = zeros(1,4*EstimOpt.NClass);
Results.PClass_mean = mean(V./sum(V,2),1);
Results.PClass(1,1:4:EstimOpt.NClass*4-3) = Results.PClass_mean;
for i = 1:length(Results.PClass_mean)
    Results.(['PClass',num2str(i)])(1) = Results.PClass_mean(i);
end

PClass_mean = zeros(NSdSim,EstimOpt.NClass);
XXc = INPUT.XXc;
parfor i = 1:NSdSim
    bhat_sim_i = bclass_sim(:,:,i);
    V_i = XXc*bhat_sim_i;
    V_i = exp(V_i - max(V_i,[],2));
    PC_i = V_i./sum(V_i,2);
    PClass_mean(i,:) = mean(PC_i,1);
end

Results.PClass_std = std(PClass_mean);
Results.PClass95ci = [quantile(PClass_mean,0.025);quantile(PClass_mean,0.975)];
Results.PClass(1,1:4:end) = Results.PClass(1,1:4:end)*100;
for i = 1:length(Results.PClass_std)
    Results.(['PClass',num2str(i)])(3) = Results.PClass_std(i);
    Results.(['PClass',num2str(i)])(4) = pv(Results.(['PClass',num2str(i)])(1),Results.(['PClass',num2str(i)])(3));
    Results.(['PClass',num2str(i)])(1,1:2:end) = Results.(['PClass',num2str(i)])(1,1:2:end)*100;
end
Results.PClass(1,3:4:end) = Results.PClass_std*100; % as in LC and HLC: share (%), 0, st. error (%), p-value for each class
Results.PClass(1,4:4:end) = pv(Results.PClass_mean,Results.PClass_std);
EstimOpt.params = length(b0);
if isfield(EstimOpt,'BActive')
    EstimOpt.params = EstimOpt.params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1); % parameters without curvature were estimated: they count, as in LC and MXL
end

%Results.R = [Results.DetailsA; Results.DetailsV; Results.DetailsC; [Results.PClass',zeros(size(Results.PClass')),zeros(size(Results.PClass'))]];
LL0 = NaN; % without the constants-only model of DataCleanDCE (Results_old.MNL0) the two statistics that need it are NaN
if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    LL0 = Results_old.MNL0.LL;
end
Results.stats = [Results.LL;LL0;1 - Results.LL/LL0;R2;((2*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];


%% Header


Head = cell(1,2);
if EstimOpt.FullCov == 0
    Head(1,1) = {'LCMXL_d'};
else
    Head(1,1) = {'LCMXL'};
end

if EstimOpt.WTP_space > 0
    Head(1,2) = {'in WTP-space'};
else
    Head(1,2) = {'in preference-space'};
end


%% Results


Template1 = {};
Template2 = {};
for i = 1:EstimOpt.NClass
    Results.(num2str(i,'Class%1.0f')) = [Results.DetailsA(:,4*i-3:4*i),Results.DetailsV(:,4*i-3:4*i)];
    Template1 = [Template1,num2str(i,'Class%1.0f')];%#ok<AGROW>
    Template2 = [Template2,num2str(i,'Class%1.0f')];%#ok<AGROW>
    Names.(num2str(i,'Class%1.0f')) = EstimOpt.NamesA;
    Heads.(num2str(i,'Class%1.0f')) = {num2str(i,'Class %1.0f'),'Means';'','Std. Deviations';'lc','lc'};
end

Heads.Class1(3,:) = {'tc','tc'};
Heads.(num2str(i,'Class%1.0f'))(3,:) = {'lb','lb'};
ST=[];

if EstimOpt.NVarS > 0
    for i = 1:EstimOpt.NClass
        Temp{1,2*i-1} = ['DetailsS',num2str(i)];%#ok<AGROW>
        Temp{1,2*i} = 'NULL';%#ok<AGROW>
        Names.(['DetailsS',num2str(i)]) = EstimOpt.NamesS;
        Heads.(['DetailsS',num2str(i)])(:,2) = {['Class ',num2str(i)];'lc'};
        Heads.(['DetailsS',num2str(i)])(1:2,1) = {'';'lc'};
        ST = [ST,{['DetailsS',num2str(i)]}];%#ok<AGROW>
    end
    Template1tmp = cell(2, size(Temp,2));
    Template1tmp(1,1:EstimOpt.NClass) = Template1;
    Template1tmp(2,:) = Temp;
    Template1 = Template1tmp;
    Template2tmp = cell(2, size(Temp,2));
    Template2tmp(1,1:EstimOpt.NClass) = Template2;
    Template2tmp(2,:) = Temp;
    Template2 = Template2tmp;
    Heads.DetailsS1(1,1) = {'Explanatory variables of scale'};
    Heads.DetailsS1(2,:) = {'lc','tc'};
end

for i = 1:EstimOpt.NClass
    Temp{1,2*i-1} = ['DetailsC',num2str(i)];
    Temp{1,2*i} = 'NULL';
    Names.(['DetailsC',num2str(i)]) = EstimOpt.NamesC;
    Heads.(['DetailsC',num2str(i)])(:,2) = {['Class ',num2str(i)];'lc'};
    Heads.(['DetailsC',num2str(i)])(1:2,1) = {'';'lc'};
    ST = [ST,{['DetailsC',num2str(i)]}];%#ok<AGROW>
end

if size(Template1,2) < size(Temp,2)
    Template1{1,size(Temp,2)} = [];
end
if size(Template2,2) < size(Temp,2)
    Template2{1,size(Temp,2)} = [];
end

Template1 = [Template1;Temp];
Template2 = [Template2;Temp];


for i = 1:EstimOpt.NClass
    Temp{1,2*i-1} = ['PClass',num2str(i)];
    Temp{1,2*i} = 'NULL';
    Names.(['PClass',num2str(i)]) = {'(%)'};
    Heads.(['PClass',num2str(i)])(:,2) = {['Class ',num2str(i)];'lc'};
    Heads.(['PClass',num2str(i)])(1:2,1) = {'';'lc'};
    ST = [ST,{['PClass',num2str(i)]}];%#ok<AGROW>
end

Template1 = [Template1;Temp];
Template2 = [Template2;Temp];

Heads.DetailsC1(1,1) = {'Probability model'};
Heads.PClass1(1,1) = {'Average class probabilities'};

Heads.DetailsC1(2,:) = {'lc','tc'};
Heads.PClass1(2,:) = {'lc','tc'};


%% Footer


Tail = cell(17,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:17,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Simulation with';'Optimization method';'Gradient';'Hessian'};

Tail(3:11,2) = num2cell(Results.stats);
if isnan(LL0) % without the constants-only model two of the statistics are not defined
    Tail(4:5,2) = {[]};
end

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
            outHessian = [outHessian,differences];
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        if EstimOpt.ApproxHess == 1
            outHessian = 'user-supplied, BHHH, ';
        else
            outHessian = 'user-supplied, BHHH, '; % LL_lcmxl_MATlike supplies BHHH whatever ApproxHess says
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
if exist('SimDiagnosticsTail','var') && ~isempty(SimDiagnosticsTail)
    Tail = [Tail; SimDiagnosticsTail];
end


%%  Print to screen and .xlsx


if EstimOpt.Display ~= 0
    Results.Dist = transpose(EstimOpt.Dist);
    if nargout('genOutput_LCMXL') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput_LCMXL(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    else % older Tools
        Results.R_out = genOutput_LCMXL(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    end
end


end

function g = lcmxlGradient(INPUT,EstimOpt,err_sliced,b)
% Analytical gradient of the weighted negative simulated log-likelihood.
[~,j] = LL_lcmxl(INPUT.YY,INPUT.XXa,INPUT.XXc,INPUT.Xs,err_sliced,EstimOpt,b);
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

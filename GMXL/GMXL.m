function Results = GMXL(INPUT,Results_old,EstimOpt,OptimOpt)

% GMXL accounts for scale and taste heterogeneity:
%
% Syntax:   GMXL(INPUT,EstimOpt,OptimOpt)
%           GMXL(INPUT,Results_old,EstimOpt,OptimOpt)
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
% Scale and taste heterogeneity:
% •	DistS = 1; the scale is always log-normal, any other value is changed to 1 with a warning
% •	Gamma0 = 0; type II, the residual taste heterogeneity is scaled; 1 - type I, it is not scaled; between 0 and 1 - gamma is
%   estimated and starts there. The scale multiplies a log-normal coefficient, scale*exp(b), with every Gamma0: its residual heterogeneity
%   is a factor of the coefficient, not a term added to it, so that gamma applies only to the normal and spike coefficients.
%   With log-normal coefficients only and FullCov = 1, or a single log-normal coefficient, tau is not identified (Hess and Rose 2012):
%   the model is MXL, and tau and its standard error come from the simulation noise; a warning says so
% •	tau0 = 1; the standard deviation tau of the log of the scale starts at exp(sqrt(tau0))
% INPUT.Xt holds covariates of tau: tau*exp(Xt*b). Xm and Xt have one value for each respondent, Xs may vary within a respondent.
% Gamma, fixed or free, is the last element of Results.bhat and of starting values in Results.GMXL_d.b0 or Results.GMXL.b0. BActive may have an entry for it
% or not when it is fixed. Values in the global B_backup have to be without a fixed gamma, B_backup = Results.GMXL_d.bhat(1:end-1): others do not fit and are not used.
%
%
% GMXL parameter options:
% •	Dist = 0; distribution of random parameters, by default set to normal. Set in a vector of numbers, each corresponding to specific distribution:
% o	-1 - constant,
% o	0 - normal,
% o	1 - lognormal,
% o	2 - max(b,0) of a normal b,
% o	5 - Weibull (Gamma0 = 0 and FullCov = 0 only, and not together with 1 or 2)
%   Other codes are an error. The gradient is analytical for -1, 0 and 1, and numerical otherwise.
% •	FullCov = 0; set to 1 for correlated random parameters, 0 if not
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – not available in GMXL: a value above 0 stops with an error
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% •	NamesM – Names of variables of means of random parameters
% •	NamesS – Names of variables of Scale
% •	NamesT – Names of the covariates of tau (INPUT.Xt)
%
% Numbers of variables are set automatically; you can check them in the following fields:
% o	NVarA - Number of attributes
% o	NVarM - Number of covariates of means of random parameters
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
% o	4 - use analytical Hessian (not available for GMXL: changed to 3),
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
%   With 5 GMXL uses the Sobol layout 'global', because respondents have to differ in their draws
% •	NRep = 1024; Sobol default (1000 for other rules); specify no. of draws for numerical simulation
% •	RealMin = 0; 1 does not let a simulated probability fall below realmin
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
%
% Example:
%    Results.GMXL = GMXL(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

% save tmp_GMXL
% return

% ModelOpt, EstimOpt.FullCov
% G_MNL_0:       b = [b_1,...,b_NVarA, l_1,...,l_NVarA, m_1,...,m_NVarA*NVarM, s_1,...,s_NVarS, t_1,...,t_NVarT, tau, gamma]
% G_MNL_1:       b = [b1,...,bNVarA, l_11,l_21,...,l_2NVarA,l_22,l_23,...,l_2NVarA,... ... ,l_NVarANVarA,  m_1,...,m_NVarA*NVarM, s_1,...,s_NVarS, t_1,...,t_NVarT, tau, gamma]

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];


%% Check data and inputs


if exist('dceSEBound','file') ~= 2 % needed after the estimation
    error('DCE:ToolsVersion','GMXL needs a newer version of the Tools library: update it together with DCE (https://github.com/czaj/Tools).')
end
if nargin < 3 % check no. of inputs
    error('Too few input arguments for GMXL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % GMXL(INPUT,EstimOpt,OptimOpt), without earlier results
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;
if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','GMXL model...\n');
else
    disp('Estimating GMXL model ...')
end
if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if EstimOpt.FullCov ~= 0 && isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    error('GMXL:Correlated','Correlations of some of the coefficients only (EstimOpt.Correlated) are possible in MXL and HMXL with EstimOpt.FullCov = 1.')
end
if isfield(EstimOpt,'WTP_space') == 0
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0
    EstimOpt.WTP_matrix = [];
end

if EstimOpt.WTP_space > 0
    error('Are you sure you want to estimate GMXL in WTP-space? We don''t think it makes sense ...')
end

if EstimOpt.FullCov == 0
    disp('with non-correlated random parameters in preference-space.')
else
    disp('with correlated random parameters in preference-space.')
end

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,EstimOpt.NVarA);
    EstimOpt.DistS = 1; % scale distributed log-normally
    disp('WARNING: distributions for random parameters not specified - assuming normality (scale assumed log-normal)')
else
    if length(EstimOpt.Dist) == 1
        EstimOpt.Dist = EstimOpt.Dist.*ones(1,EstimOpt.NVarA);
    elseif length(EstimOpt.Dist) == EstimOpt.NVarA
        EstimOpt.Dist = EstimOpt.Dist(:)';
    else
        error('Incorrect no. of random parameters'' distributions provided')
    end
end

if sum(EstimOpt.Dist == 3) > 0 || sum(EstimOpt.Dist == 4) > 0 || sum(EstimOpt.Dist > 5) > 0
    error('Incorrect distributions provided')
end
if any(EstimOpt.Dist == 5) && any(EstimOpt.Dist == 1 | EstimOpt.Dist == 2)
    error('GMXL:Dist','Weibull parameters (Dist = 5) cannot be combined with log-normal (1) or spike (2) ones in GMXL - they would be treated as normal with exponential draws')
end

if isfield(EstimOpt,'DistS') == 0 || isempty(EstimOpt.DistS)
    EstimOpt.DistS = 1; % scale distributed log-normally
end

disp(['Random parameters distributions: ', num2str(EstimOpt.Dist),' (-1 - constant, 0 - normal, 1 - lognormal, 2 - spike, 5 - Weibull)'])

if EstimOpt.DistS == 1
    disp(['Scale parameter distribution: ', num2str(EstimOpt.DistS),' (-1 - constant, 0 - normal, 1 - lognormal, 2 - spike, 5 - Weibull)'])
else
    EstimOpt.DistS = 1;
    disp('WARNING: Distribution of scale set re-set to log-normal');
end

if isfield(INPUT,'Xs') == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end

EstimOpt.NVarS = size(INPUT.Xs,2); % Number of covariates of scale

if isfield(INPUT,'Xm') == 0
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters

if isfield(INPUT,'Xv') == 0 % This does not currently work
    INPUT.Xv = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarV = size(INPUT.Xv,2); % Number of covariates of variances of random parameters

if isfield(INPUT,'Xt') == 0
    INPUT.Xt = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarT = size(INPUT.Xt,2); % Number of covariates of tau

if isfield(EstimOpt,'tau0') == 0
    EstimOpt.tau0 = 1;
end

if isfield(EstimOpt,'Gamma0') == 0
    EstimOpt.Gamma0 = 0;
end
if ~isscalar(EstimOpt.Gamma0) || ~(EstimOpt.Gamma0 >= 0 && EstimOpt.Gamma0 <= 1)
    error('GMXL:Gamma0','EstimOpt.Gamma0 must be a number from 0 to 1: with 0 and 1 gamma is fixed, with a value in between it is estimated from that starting value')
elseif EstimOpt.Gamma0 > 0 && EstimOpt.Gamma0 < 1 && any(EstimOpt.Dist == 1) && ~any(EstimOpt.Dist == 0 | EstimOpt.Dist == 2)
    error('GMXL:Gamma0','gamma cannot be estimated: it does not enter log-normal coefficients and there are no other random ones. Set EstimOpt.Gamma0 = 0')
end

% if EstimOpt.WTP_space > 0
%     if isfield(EstimOpt,'WTP_matrix') == 0
%         WTP_att = (EstimOpt.NVarA-EstimOpt.WTP_space)/EstimOpt.WTP_space;
%         if rem(WTP_att,1) ~= 0
%             error('EstimOpt.WTP_matrix associating attributes with cost parameters not provided')
%         else
%             if EstimOpt.WTP_space > 1
%                 disp(['EstimOpt.WTP_matrix associating attributes with cost parameters not provided - assuming equal shares for each of the ',num2str(EstimOpt.WTP_space),' monetary attributes'])
%             end
%             EstimOpt.WTP_matrix = EstimOpt.NVarA - EstimOpt.WTP_space + kron(1:EstimOpt.WTP_space,ones(1,WTP_att));
%             %         tic; EstimOpt.WTP_matrix = 1:EstimOpt.WTP_space;...
%             %         EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(floor((0:size(EstimOpt.WTP_matrix,2)*WTP_att-1)/WTP_att)+1); toc
%         end
%     elseif size(EstimOpt.WTP_matrix,2) ~= EstimOpt.NVarA - EstimOpt.WTP_space
%         error('Dimensions of EstimOpt.WTP_matrix not correct - for each non-monetary attribute provide no. of attribute to multiply it with')
%     else
%         EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(:)';
%     end
% end

if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= EstimOpt.NVarA
    EstimOpt.NamesA = (1:EstimOpt.NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= EstimOpt.NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end
if EstimOpt.NVarM > 0
    if isfield(EstimOpt,'NamesM') == 0 || isempty(EstimOpt.NamesM)|| length(EstimOpt.NamesM) ~= EstimOpt.NVarM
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

if EstimOpt.NVarT > 0
    if isfield(EstimOpt,'NamesT') == 0 || isempty(EstimOpt.NamesT) || length(EstimOpt.NamesT) ~= EstimOpt.NVarT
        EstimOpt.NamesT = (1:EstimOpt.NVarT)';
        EstimOpt.NamesT = cellstr(num2str(EstimOpt.NamesT));
    elseif size(EstimOpt.NamesT,1) ~= EstimOpt.NVarT
        EstimOpt.NamesT = EstimOpt.NamesT';
    end
end

%% Starting values

if exist('mxl_lognormal_start','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
if ~isfield(EstimOpt,'Gamma0')
    if  EstimOpt.FullCov == 0 && (~isfield(Results_old,'GMXL_d') || ~isfield(Results_old.GMXL_d,'b0'))
        EstimOpt.Gamma0 = 0;
    elseif EstimOpt.FullCov == 1 && (~isfield(Results_old,'GMXL') || ~isfield(Results_old.GMXL,'b0'))
        EstimOpt.Gamma0 = 0;
    end
end

if EstimOpt.FullCov == 0
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA*2 + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 1 + ~any(EstimOpt.Gamma0 == [0 1]),'GMXL_d',Results_old,INPUT,EstimOpt.NVarA*2 + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 2); % values in the global B_backup, [] if there are none to start from; a fixed gamma is in b0 only
    if isfield(Results_old,'GMXL_d') && isfield(Results_old.GMXL_d,'b0') % starting values provided
        Results_old.GMXL_d.b0_old = Results_old.GMXL_d.b0(:);
        Results_old.GMXL_d = rmfield(Results_old.GMXL_d,'b0');
        if length(Results_old.GMXL_d.b0_old) ~= EstimOpt.NVarA*2 + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 2
            disp('WARNING: Incorrect no. of starting values or model specification')
            Results_old.GMXL_d = rmfield(Results_old.GMXL_d,'b0_old');
        else
            b0 = Results_old.GMXL_d.b0_old(:);
            if (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1)
                b0 = b0(1:end-1);
            end
            disp('Using provided GMXL_d starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var') % There is no Backup nor starting values provided
        if isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat') %%isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
            disp('Using MXL_d results as starting values')
            Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
            b0 = [Results_old.MXL_d.bhat(1:end);zeros(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
        elseif isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
            disp('Using MNL results as starting values')
            if EstimOpt.NVarM > 0 && length(Results_old.MNL.bhat) == EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS % MNL estimated with the same Xm: its interactions are the starting values
                b0 = [Results_old.MNL.bhat(1:EstimOpt.NVarA);max(1,sqrt(abs(Results_old.MNL.bhat(1:EstimOpt.NVarA))));Results_old.MNL.bhat(EstimOpt.NVarA+1:end);zeros(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            else
                b0 = [Results_old.MNL.bhat(1:EstimOpt.NVarA);max(1,sqrt(abs(Results_old.MNL.bhat(1:EstimOpt.NVarA))));0.1*ones(EstimOpt.NVarM.*EstimOpt.NVarA,1);Results_old.MNL.bhat(EstimOpt.NVarA+1:end);zeros(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            end
            b0(EstimOpt.NVarA+find(EstimOpt.Dist == 1)) = 1; % the standard deviation of a logarithm has no units: not the size of the MNL coefficient
            b0 = mxl_lognormal_start(b0,EstimOpt.NVarA,EstimOpt,INPUT);
        else
            error('No starting values available - run MNL or MXL_d first')
        end
        if (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
            b0 = [b0;log(EstimOpt.Gamma0./(1-EstimOpt.Gamma0))];
        end
    end

elseif EstimOpt.FullCov == 1

    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA + sum(1:EstimOpt.NVarA) + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 1 + ~any(EstimOpt.Gamma0 == [0 1]),'GMXL',Results_old,INPUT,EstimOpt.NVarA + sum(1:EstimOpt.NVarA) + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 2); % values in the global B_backup, [] if there are none to start from; a fixed gamma is in b0 only
    if isfield(Results_old,'GMXL') && isfield(Results_old.GMXL,'b0') % starting values provided
        Results_old.GMXL.b0_old = Results_old.GMXL.b0(:);
        Results_old.GMXL = rmfield(Results_old.GMXL,'b0');
        if length(Results_old.GMXL.b0_old) ~= EstimOpt.NVarA + sum(1:EstimOpt.NVarA) + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 2
            disp('WARNING: Incorrect no. of starting values or model specification')
            Results_old.GMXL = rmfield(Results_old.GMXL,'b0_old');
        else
            b0 = Results_old.GMXL.b0_old(:);
            if (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1)
                b0 = b0(1:end-1);
            end
            disp('Using provided GMXL starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var') % There is no Backup nor starting values provided
        if isfield(Results_old,'MXL') && isfield(Results_old.MXL,'bhat')
            disp('Using MXL results as starting values')
            Results_old.MXL.bhat = Results_old.MXL.bhat(:);
            b0 = [Results_old.MXL.bhat;zeros(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            if (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
                b0 = [b0;log(EstimOpt.Gamma0./(1-EstimOpt.Gamma0))];
            end
        elseif isfield(Results_old,'GMXL_d') && isfield(Results_old.GMXL_d,'bhat')
            disp('Using GMXL_d results as starting values')
            Results_old.GMXL_d.bhat = Results_old.GMXL_d.bhat(:);
            vc_tmp = diag(Results_old.GMXL_d.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2));
            % The last element of GMXL_d.bhat is gamma: its logit if it was
            % estimated, the fixed value (0 or 1) otherwise. It is a starting
            % value only if it was estimated and is estimated here too.
            b0 = [Results_old.GMXL_d.bhat(1:EstimOpt.NVarA);vc_tmp(tril(ones(size(vc_tmp))) == 1);Results_old.GMXL_d.bhat(EstimOpt.NVarA*2+1:end-1)];
            if (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
                if isfield(Results_old.GMXL_d,'EstimOpt') && isfield(Results_old.GMXL_d.EstimOpt,'Gamma0') && Results_old.GMXL_d.EstimOpt.Gamma0 ~= 0 && Results_old.GMXL_d.EstimOpt.Gamma0 ~= 1
                    b0 = [b0;Results_old.GMXL_d.bhat(end)];
                else
                    b0 = [b0;log(EstimOpt.Gamma0./(1-EstimOpt.Gamma0))];
                end
            end
        elseif isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat')
            disp('Using MXL_d results as starting values')
            Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
            vc_tmp = diag(Results_old.MXL_d.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2));
            b0 = [Results_old.MXL_d.bhat(1:EstimOpt.NVarA);vc_tmp(tril(ones(size(vc_tmp))) == 1);Results_old.MXL_d.bhat(EstimOpt.NVarA*2+1:end);zeros(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            if (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
                b0 = [b0;log(EstimOpt.Gamma0./(1-EstimOpt.Gamma0))];
            end
        elseif isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat')
            disp('Using MNL results as starting values')
            %             b0 = [Results_old.MNL.bhat(1:EstimOpt.NVarA);zeros(EstimOpt.NVarA*(EstimOpt.NVarM)+ncv(EstimOpt.NVarA),1);Results_old.MNL.bhat(EstimOpt.NVarA+1:end); zeros(EstimOpt.NVarT,1);EstimOpt.tau0; EstimOpt.Gamma0];
            if EstimOpt.NVarM > 0 && length(Results_old.MNL.bhat) == EstimOpt.NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS % MNL estimated with the same Xm: its interactions are the starting values
                b0 = [Results_old.MNL.bhat(1:EstimOpt.NVarA);0.1*ones(sum(1:EstimOpt.NVarA),1);Results_old.MNL.bhat(EstimOpt.NVarA+1:end);0.1*ones(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            else
                b0 = [Results_old.MNL.bhat(1:EstimOpt.NVarA);0.1*ones(EstimOpt.NVarA*(EstimOpt.NVarM)+sum(1:EstimOpt.NVarA),1);Results_old.MNL.bhat(EstimOpt.NVarA+1:end);0.1*ones(EstimOpt.NVarT,1);sqrt(EstimOpt.tau0)];
            end
            b0 = mxl_lognormal_start(b0,sum(1:EstimOpt.NVarA),EstimOpt,INPUT);
            if (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
                b0 = [b0;log(EstimOpt.Gamma0./(1-EstimOpt.Gamma0))];
            end
        else
            error('No starting values available')
        end
    end
end

% With another number of starting values the parameters would be read from
% the wrong positions (and with a numerical gradient the model would run)
if length(b0) ~= EstimOpt.NVarA + (EstimOpt.FullCov == 0)*EstimOpt.NVarA + (EstimOpt.FullCov == 1)*sum(1:EstimOpt.NVarA) + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 1 + (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1)
    error('GMXL:StartingValues','The starting values have %d elements and the model has %d parameters: the results they were taken from (named above) were estimated with other covariates or options. Estimate them on the same INPUT or provide starting values in Results_old.GMXL_d.b0 (FullCov = 0) or Results_old.GMXL.b0 (FullCov = 1).',length(b0),EstimOpt.NVarA + (EstimOpt.FullCov == 0)*EstimOpt.NVarA + (EstimOpt.FullCov == 1)*sum(1:EstimOpt.NVarA) + EstimOpt.NVarM*EstimOpt.NVarA + EstimOpt.NVarS + EstimOpt.NVarT + 1 + (EstimOpt.Gamma0 ~= 0 && EstimOpt.Gamma0 ~= 1))
end

if EstimOpt.Gamma0 == 0
    disp('GMXL type II - variance of residual taste heterogeneity fully scaled (gamma = 0)');
elseif EstimOpt.Gamma0 == 1
    disp('GMXL type I - variance of residual taste heterogeneity not scaled (gamma = 1)');
end
if EstimOpt.Gamma0 ~= 0 && any(EstimOpt.Dist == 1)
    disp('Log-normal parameters are multiplied by the scale, gamma applies to the other random parameters only');
end

%if EstimOpt.Dist(1) == 5 && b0(end-1) == 0
%   disp('Tau cannot equal 0 for Weibull distributed scale - using tau=1 instead');
%   b0(end-1) = 1;
%end

%b0(end-1) = log(b0(end-1)); % tau entering the LL-function as exp(tau) later
%if isfield(EstimOpt,'Gamma0') == 1 && (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1)
%    b0 = b0(1:end-1);
%else
%    b0(end) = log(b0(end)./(1-b0(end)));
%end

%% Optimization Options

if  isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
    if (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1) && length(EstimOpt.BActive) == length(b0) + 1
        EstimOpt.BActive = EstimOpt.BActive(1:end-1); % one entry per element of Results.bhat and of the starting values provided: the last is the fixed gamma
    end
end

if sum(EstimOpt.Dist == -1) > 0
    if isfield(EstimOpt,'BActive') == 0 || isempty(EstimOpt.BActive)
        EstimOpt.BActive = ones(1,length(b0));
    end
    % Constant parameters (Dist == -1) have no dispersion: their standard
    % deviations (FullCov == 0) or all Cholesky loadings in their rows and
    % columns (FullCov == 1) are zero and stay there, whatever the source of
    % the starting values (as in MXL).
    if EstimOpt.FullCov == 0
        EstimOpt.BActive(EstimOpt.NVarA+find(EstimOpt.Dist == -1)) = 0;
        b0(EstimOpt.NVarA+find(EstimOpt.Dist == -1)) = 0;
    elseif EstimOpt.FullCov == 1
        Vt = tril(ones(EstimOpt.NVarA));
        Vt(EstimOpt.Dist == -1,:) = 0;
        Vt(:,EstimOpt.Dist == -1) = 0;
        %         EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) = EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) .* (Vt(find(tril(ones(size(Vt)))))');
        EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) = EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)).*(Vt(tril(ones(size(Vt))) ~= 0)');
        b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) = b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)).*Vt(tril(ones(size(Vt))) ~= 0);
    end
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

if all(EstimOpt.Dist == 1) && EstimOpt.NVarT == 0 && all(EstimOpt.BActive == 1)
    if EstimOpt.NVarA == 1
        cprintf(rgb('DarkOrange'),'WARNING: tau is not identified - with a single parameter that is log-normal the scale cannot be told from its variance: use MXL \n')
    elseif EstimOpt.FullCov == 1
        cprintf(rgb('DarkOrange'),'WARNING: tau is not identified - with log-normal parameters only and FullCov = 1 the scale cannot be told from their covariance: use MXL, or FullCov = 0 \n')
    end
end

%% Generate pseudo-random draws

EstimOpt = dceSimulationDefaults(EstimOpt);

callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % the draws are seeded with Seed1 (rng makes a new global stream): the caller's stream is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
    rng(EstimOpt.Seed1);
end
cprintf('Simulation with ');
cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);

if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('draws \n');
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,1+EstimOpt.NVarA); % to be cut down later
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n');
    err_mtx = lhsnorm(zeros((1+EstimOpt.NVarA)*EstimOpt.NP,1),diag(ones((1+EstimOpt.NVarA)*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,1+EstimOpt.NVarA]);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    if EstimOpt.Draws == 5 && strcmp(EstimOpt.SobolLayout,'respondent')
        % The unscrambled Sobol rule gives every respondent the same draws in
        % the 'respondent' layout. The scale term is normalised over the
        % respondents draw by draw, so it would be 1 for everybody.
        cprintf(rgb('DarkOrange'),'WARNING: Setting EstimOpt.SobolLayout to ''global'' - with Draws = 5 the layout ''respondent'' gives all respondents the same draws, which leaves GMXL without scale heterogeneity \n')
        EstimOpt.SobolLayout = 'global';
    end
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,1+EstimOpt.NVarA);

    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx(:,EstimOpt.Dist < 5) = icdf('Normal',err_mtx(:,EstimOpt.Dist < 5),0,1); % to be cut down later
        err_mtx(:,EstimOpt.Dist == 5) = -log(1-err_mtx(:,EstimOpt.Dist == 5));

    else % this is for very large number of draws * variables
        for i = 1:EstimOpt.NVarA
            if EstimOpt.Dist(i) < 5
                err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
            else
                err_mtx(:,i) = -log(1-err_mtx(:,i)); %to be cut down later
            end
        end
    end
    % The scale term (last column) is log-normal: its draws are standard
    % normal, as with Draws = 1 and 2. Dist has NVarA elements, so the
    % indexing above never reaches this column.
    err_mtx(:,end) = icdf('Normal',err_mtx(:,end),0,1);

end

if EstimOpt.Draws < 3 && any(EstimOpt.Dist == 5) % exponential draws for Weibull parameters, as with the quasi-random rules
    err_mtx(:,EstimOpt.Dist == 5) = -log(normcdf(-err_mtx(:,EstimOpt.Dist == 5)));
end
err_mtx(:,EstimOpt.Dist == -1) = 0; % no draws for constant parameters, with every type of draws

if isfield(EstimOpt,'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_mtx;
end


%% Display Options

% if EstimOpt.NumGrad == 0
%    EstimOpt.NumGrad = 1;
%    OptimOpt.GradObj = 'off';
%    cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient to numerical - GMXL not supported by analytical gradient \n')
% end

% if EstimOpt.NumGrad == 0 && EstimOpt.WTP_space > 0
%     EstimOpt.NumGrad = 1;
%     OptimOpt.GradObj = 'off';
%     cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - WTP-space not supported by analytical gradient \n')
% end
if EstimOpt.NumGrad == 0 && any(EstimOpt.Dist > 1)
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - Random parameters other than normal and log-normal not supported by analytical gradient for GMXL \n')
end

if EstimOpt.NumGrad == 0 && EstimOpt.DistS > 1
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - Weibull Scale not supported by analytical gradient \n')
end

% if EstimOpt.NumGrad == 0 && (any(EstimOpt.NCTMiss ~= EstimOpt.NCT) || any(EstimOpt.NAltMiss ~= EstimOpt.NAlt))
%     EstimOpt.NumGrad = 1;
%     cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient to numerical - Missing observations not supported by analytical gradient \n')
% end

if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

if (isfield(EstimOpt,'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    OptimOpt.Hessian = 'off';
end
if EstimOpt.HessEstFix == 0 && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with
    % L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0 && isequal(OptimOpt.GradObj,'on'));
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
if EstimOpt.HessEstFix == 5 && any(EstimOpt.Dist == 2)
    EstimOpt.HessEstFix = 3;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 5 to 3 - the likelihood with Dist = 2 has kinks. The numerical Hessian is usually not positive definite and gives no standard errors; EstimOpt.HessEstFix = 1 (BHHH) gives them \n')
end
differences = 'ex-post calculated as central differences of the analytical gradient'; % HessEstFix = 5
if ~(isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0)
    differences = 'ex-post calculated as central differences of the log-likelihood (hessianFromValues)';
end
if EstimOpt.RobustStd == 1 && (EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2)
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors, they do not matter for BHHH approximation of hessian \n')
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
            cprintf('Hessian: '); cprintf('*Black','user-supplied, analytical, ')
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

INPUT.YYY = reshape(INPUT.Y',[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP]);
idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP])) == EstimOpt.NAlt;
INPUT.YYY(idx(ones(EstimOpt.NAlt,1),:,:)) = NaN; % replace YYY in missing choice-tasks with NaN
INPUT.YY = reshape(INPUT.YYY,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
INPUT.Xa(INPUT.MissingInd == 1,:) = NaN;

XXa_tmp = reshape(INPUT.Xa',[EstimOpt.NVarA, EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);

[~,idx] = max(~isnan(INPUT.YY),[],1); % covariates of means and of tau: the first row of each respondent that is not missing
idx = idx + (0:EstimOpt.NP-1)*EstimOpt.NAlt*EstimOpt.NCT;
INPUT.XXm = INPUT.Xm(idx,:)'; % NVarM x NP
INPUT.XXt = INPUT.Xt(idx,:);
for i = {'Xm','Xt'; 'means','tau'}
    tmp = reshape(INPUT.(i{1}),[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP,size(INPUT.(i{1}),2)]);
    tmp = tmp ~= reshape(INPUT.(i{1})(idx,:),[1,EstimOpt.NP,size(tmp,3)]) & ~isnan(INPUT.YY);
    if any(tmp(:))
        cprintf(rgb('DarkOrange'),['WARNING: INPUT.' i{1} ' (covariates of ' i{2} ') differs between the choice tasks or alternatives of ' num2str(sum(any(any(tmp,1),3))) ' respondent(s) - GMXL has one value for each respondent and uses that of the first row \n'])
    end
end

for i = 1:EstimOpt.NP
    INPUT.XXa(:,:,i) = XXa_tmp(:,:,i)';
end

err_sliced = err_mtx';

EstimOpt.indx1 = [];
EstimOpt.indx2 = [];
if EstimOpt.NumGrad == 0 && EstimOpt.FullCov == 1
    for i = 1:EstimOpt.NVarA
        EstimOpt.indx1 = [EstimOpt.indx1,i:EstimOpt.NVarA];
        EstimOpt.indx2 = [EstimOpt.indx2,i*ones(1,EstimOpt.NVarA+1-i)];
    end
end

EstimOpt.indx3 = [];
if EstimOpt.NVarT > 0
    for i = 1:EstimOpt.NVarT
        EstimOpt.indx3 = [EstimOpt.indx3,1:EstimOpt.NVarA];
    end
end

%% Estimation

LLfun = @(B) LL_gmxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them away from their starting values
    LLfun = @(B) LL_gmxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,INPUT.W,EstimOpt,OptimOpt,B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','GMXL',OptimOpt);

if EstimOpt.ConstVarActive == 0
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end
elseif EstimOpt.ConstVarActive == 1 % equality constraints

    EstimOpt.CONS1 = diag(1-EstimOpt.BActive);
    EstimOpt.CONS1(sum(EstimOpt.CONS1,1) == 0,:) = [];
    EstimOpt.CONS2 = EstimOpt.CONS1*b0(:);
    %     EstimOpt.CONS1 = sparse(EstimOpt.CONS1);
    %     EstimOpt.CONS2 = sparse(EstimOpt.CONS2);
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
    end

end

%% Output

Results = trial_points('finish','GMXL',Results,LL);
Results.LL = -LL;
Results.b0_old = b0; % not in b0, the field for the starting values of the user

Results.LLdetailed = LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,Results.bhat);
Results.LLdetailed = Results.LLdetailed.*INPUT.W;
if any(INPUT.MissingInd == 1) % In case of some missing data
    idx = sum(reshape(INPUT.MissingInd,EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP)) == EstimOpt.NAlt;
    idx = sum(reshape(idx,EstimOpt.NCT,EstimOpt.NP),1)'; % no. of missing NCT for every respondent
    idx = EstimOpt.NCT - idx;
    R2 = mean(exp(-Results.LLdetailed./idx),1);
else
    R2 = mean(exp(-Results.LLdetailed/EstimOpt.NCT),1);
end

if EstimOpt.HessEstFix == 0 && (isempty(Results.hess) || any(~isfinite(Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1)),'all'))
    % The step with which fminunc differences is zero for a parameter that is exactly 0 (one without effect on the
    % likelihood that started there): NaN. No Hessian at all if an output function of the user stopped the optimizer.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0 && isequal(OptimOpt.GradObj,'on'));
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
    f = LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,Results.bhat);
    Results.jacobian = numdiff(@(B) INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),INPUT.W.*f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for GMXL \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
        Results.hess = hessianFromGradient(@(B) gmxlGradient(INPUT,EstimOpt,err_sliced,B),Results.bhat,EstimOpt.BActive);
    else
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),1),Results.bhat,EstimOpt.BActive);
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
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'GMXL',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'GMXL', ...
    @(B) LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end

% Simulator diagnostics: whether the reported optimum survives an equally valid
% assignment of the draw blocks to respondents. One gradient evaluation.
[Results.diagnostics.Simulator,SimDiagnosticsTail] = dceSimDiagnostics(Results,EstimOpt,INPUT.W,'GMXL', ...
    err_sliced,@(B,E) LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,E,EstimOpt,B));
[Results.diagnostics.SEBound,rows] = dceSEBound(Results,EstimOpt,INPUT.W,'GMXL'); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % smallest possible standard errors, SD/sqrt(N)
if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
        [~, Results.jacobian] = LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.jacobian = numdiff(@(B) INPUT.W.*LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,B),Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;
Results.std(imag(Results.std) ~= 0) = NaN;


if EstimOpt.FullCov == 0
    Results.DetailsA(:,1) = Results.bhat(1:EstimOpt.NVarA);
    Results.DetailsA(:,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
    Results.DetailsV(:,1) = abs(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2));
    Results.DetailsV(:,3:4) = [Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2),pv(abs(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2)),Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2))];
    Results.R = [Results.DetailsA,Results.DetailsV];
    if EstimOpt.NVarM > 0
        Results.DetailsM = [];
        for i=1:EstimOpt.NVarM
            Results.DetailsM(:,4*i-3) = Results.bhat(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i));
            Results.DetailsM(:,4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)),pv(Results.bhat(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)),Results.std(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)))];
        end
        Results.R = [Results.R,Results.DetailsM];
    end
    if EstimOpt.NVarS > 0
        Results.DetailsS = [];
        Results.DetailsS(:,1) = Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS);
        Results.DetailsS(:,3:4) = [Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS),pv(Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS),Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS))];
    end
    if EstimOpt.NVarT > 0
        Results.DetailsT = [];
        Results.DetailsT(:,1) = Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT);
        Results.DetailsT(:,3:4) = [Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT),pv(Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT),Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT))];
    end
    if isfield(EstimOpt,'Gamma0') && (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1) % transfer gamma* back to gamma
        Results.bhat = [Results.bhat;EstimOpt.Gamma0];
        Results.std = [Results.std;NaN];
        Results.DetailsGamma(1,1) = Results.bhat(end);
        Results.DetailsGamma(1,3:4) = [Results.std(end),NaN];
    else
        Results.DetailsGamma(1,1) = exp(Results.bhat(end))./(1+exp(Results.bhat(end)));
        Results.DetailsGamma(1,3:4) = [Results.std(end).*exp(Results.bhat(end))./(1+exp(Results.bhat(end))).^2,pv(exp(Results.bhat(end))./(1+exp(Results.bhat(end))),Results.std(end).*exp(Results.bhat(end))./(1+exp(Results.bhat(end))).^2)];
    end
    Results.DetailsTau(1,1) = exp(Results.bhat(end-1));
    Results.DetailsTau(1,3:4) = [Results.std(end-1).*exp(Results.bhat(end-1)),pv(exp(Results.bhat(end-1)),Results.std(end-1).*exp(Results.bhat(end-1)))];
    Results.R = [Results.R,NaN(size(Results.R,1),4)];
    Results.R(1:2,end-3:end) = [Results.DetailsTau;Results.DetailsGamma];
    % Hessian is calculated for the underlying form of bhat

else % => EstimOpt.FullCov == 1
    Results.DetailsA(:,1) = Results.bhat(1:EstimOpt.NVarA);
    Results.DetailsA(:,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
    Results.DetailsV = sdtri(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2),Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2,EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2),EstimOpt,false(size(EstimOpt.Dist)));
    Results.DetailsV = [Results.DetailsV(:,1),zeros(EstimOpt.NVarA,1),Results.DetailsV(:,2:3)];
    Results.R = [Results.DetailsA,Results.DetailsV];
    if EstimOpt.NVarM > 0
        Results.DetailsM = [];
        for i=1:EstimOpt.NVarM
            Results.DetailsM(:,4*i-3) = Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i));
            Results.DetailsM(:,4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)),pv(Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)),Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)))];
        end
        Results.R = [Results.R, Results.DetailsM];
    end
    if EstimOpt.NVarS > 0
        Results.DetailsS = [];
        Results.DetailsS(:,1) = Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS);
        Results.DetailsS(:,3:4) = [Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS),pv(Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS),Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS))];
    end
    if EstimOpt.NVarT > 0
        Results.DetailsT = [];
        Results.DetailsT(:,1) = Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT);
        Results.DetailsT(:,3:4) = [Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT),pv(Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT),Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+EstimOpt.NVarT))];
    end
    Results.chol = [Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),pv(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)))];
    if isfield(EstimOpt,'Gamma0') && (EstimOpt.Gamma0 == 0 || EstimOpt.Gamma0 == 1) % transfer gamma* back to gamma
        Results.bhat = [Results.bhat;EstimOpt.Gamma0];
        Results.std = [Results.std;NaN];
        Results.DetailsGamma(1,1) = Results.bhat(end);
        Results.DetailsGamma(1,3:4) = [Results.std(end),NaN];
    else
        Results.DetailsGamma(1,1) = exp(Results.bhat(end))./(1+exp(Results.bhat(end)));
        Results.DetailsGamma(1,3:4) = [Results.std(end).*exp(Results.bhat(end))./(1+exp(Results.bhat(end))).^2,pv(exp(Results.bhat(end))./(1+exp(Results.bhat(end))),Results.std(end).*exp(Results.bhat(end))./(1+exp(Results.bhat(end))).^2)];
    end
    Results.DetailsTau(1,1) = exp(Results.bhat(end-1));
    Results.DetailsTau(1,3:4) = [Results.std(end-1).*exp(Results.bhat(end-1)),pv(exp(Results.bhat(end-1)),Results.std(end-1).*exp(Results.bhat(end-1)))];
    Results.R = [Results.R,NaN(size(Results.R,1),4)];
    Results.R(1:2,end-3:end) = [Results.DetailsTau;Results.DetailsGamma];
end

EstimOpt.params = length(b0);
if isfield(EstimOpt,'BActive')
    EstimOpt.params = EstimOpt.params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1); % parameters without curvature were estimated: they count, as in MXL
end

if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    LL0 = Results_old.MNL0.LL;
else
    LL0 = NaN; % no constants-only MNL in Results_old (DataCleanDCE returns it): the estimates are kept
end
Results.stats = [Results.LL;LL0;1 - Results.LL/LL0;R2;((2*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;

Template1 = {'DetailsA','DetailsV'};
Template2 = {'DetailsA','DetailsV'};
Names.DetailsA = EstimOpt.NamesA;
Heads.DetailsA = {'Means';'tc'};
Heads.DetailsV = {'Standard Deviations';'lb'};
ST = {};

if EstimOpt.NVarM > 0
    Template1 = [Template1,'DetailsM'];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'DetailsM'};
    Template2 = [Template2;Temp];
    Heads.DetailsM(:,2) = [EstimOpt.NamesM;{'lb'}];
    Heads.DetailsM(1:2,1) = {'Interactions of means';'lc'};
end

if EstimOpt.NVarS > 0
    Temp = cell(1,size(Template1,2));
    Temp(1,1) = {'DetailsS'};
    Template1 = [Template1;Temp];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'DetailsS'};
    Template2 = [Template2;Temp];
    Names.DetailsS = EstimOpt.NamesS;
    Heads.DetailsS = {'Covariates of Scale';'tb'};
    ST = [ST,{'DetailsS'}];
end

if EstimOpt.NVarT > 0
    Temp = cell(1,size(Template1,2));
    Temp(1,1) = {'DetailsT'};
    Template1 = [Template1;Temp];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'DetailsT'};
    Template2 = [Template2;Temp];
    Names.DetailsT = EstimOpt.NamesT;
    Heads.DetailsT= {'Covariates of tau';'tb'};
    ST = [ST,{'DetailsT'}];
end

Results.DetailsGT = [Results.DetailsGamma;Results.DetailsTau];
Temp = cell(1,size(Template1,2));
Temp(1,1) = {'DetailsGT'};
Template1 = [Template1;Temp];
Temp = cell(1,size(Template2,2));
Temp(1,1) = {'DetailsGT'};
Template2 = [Template2;Temp];
Names.DetailsGT = {'gamma';'tau'};
Heads.DetailsGT = {'GMXL parameters';'tb'};
ST = [ST,{'DetailsGT'}];

Head = cell(1,2);
if EstimOpt.FullCov == 0
    Head(1,1) = {'GMXL_d'};
else
    Head(1,1) = {'GMXL'};
end

% if EstimOpt.WTP_space > 0
%     Head(1,2) = {'in WTP-space'};
% else
%     Head(1,2) = {'in preference-space'};
% end
Head(1,2) = {'in preference-space'};
Tail = cell(17,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:17,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';' ';'Estimation method';'Simulation with';'Optimization method';'Gradient';'Hessian'};

if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    Tail(3:11,2) = num2cell(Results.stats);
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
            outHessian = 'user-supplied, analytical, ';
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

if EstimOpt.Display ~= 0
    Results.Dist = EstimOpt.Dist;
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    else % older Tools
        Results.R_out = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    end
end

end

function g = gmxlGradient(INPUT,EstimOpt,err_sliced,b)
% Analytical gradient of the weighted negative simulated log-likelihood.
[~,j] = LL_gmxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,INPUT.XXt,err_sliced,EstimOpt,b);
g = sum(j.*INPUT.W,1)';
end

function label = optimHessianApproximation(OptimOpt)
% Name of the optimizer's Hessian approximation. HessUpdate exists in the
% options of fminunc only, not in those of fmincon (EstimOpt.ConstVarActive = 1).
if isprop(OptimOpt,'HessUpdate')
    label = OptimOpt.HessUpdate;
elseif isprop(OptimOpt,'HessianApproximation')
    label = OptimOpt.HessianApproximation;
else
    label = OptimOpt.Hessian;
end
if iscell(label), label = sprintf('%s(%d)',label{1},label{2}); else, label = char(label); end
end

function Results = HMXL(INPUT,Results_old,EstimOpt,OptimOpt)
% HMXL creates Hybrid Mixed Logit Model.
%
% Syntax:   HMXL(INPUT,EstimOpt,OptimOpt)
%           HMXL(INPUT,Results_old,EstimOpt,OptimOpt)
%
% Inputs:
%    INPUT - clean, updated INPUT data from DataCleanDCE
%    EstimOpt - Estimation Options (check below)
%    OptimOpt - Optimizer Options define how algorithms converges to the final result. They are set by default based on provided EstimOpt in DataCleanDCE, however, they are subject to change.
%    Results_old - here one can provide old results to use as starting
%    values
%
% Hybrid optimization: HybridOptimize=1 optimizes free coordinates; optional
% HybridStartHessian supplies positive definite starting curvature, not covariance.
% HybridFitOnly=1 skips final Hessian/posterior/inference reporting for screening.
% All are opt-in; see Hybrid/ESTIMATION.md for the staged workflow.
%
% EstimOpt Options:
% Set them by e.g. EstimOpt.ProjectName = 'Project'
%
% HMXL is MXL that allows for hidden (latent) variable.
% The user should define variables to structural and measurement equations by setting them in INPUT.Xstr and INPUT.Xmea accordingly.
% •	MeaMatrix – matrix of measurement equations, by default model is assuming that every latent variable is in every measurement equation
% •	MeaSpecMatrix = 0; type of each indicator: 0 - OLS, 1 - MNL, 2 - ordered probit, 3 - Poisson, 4 - negative binomial, 5 - ZIP, 6 - ZINB
% •	NLatent = 1; number of latent variables
% Further options (StrMatrix, LVMatrix, ScaleLV, StrNorm, MeaExpNorm, MeaExpMatrix, CountCut, MaxAbsB, names ...), the order of the
% parameters in bhat, b0 and BActive, and how to read the tables (Sigma and Theta are logarithms): Hybrid/README.md
% •	FullCov = 0; 1 - correlated coefficients; 2 - coefficients and latent variables correlated (start from the results of 1)
% •	Scores = 0; set to 1 for Results.Scores, posterior means for each respondent: in preference space of the ratio of each coefficient to the last one,
%   and of the last one; the indicators are not used for them. Not with Xm that vary between choice tasks
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; HMXL in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
% •	WTP_matrix – with two or more monetary attributes: which of them is used for each of the other attributes
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% •	NamesM – Names of variables of means of random parameters
% •	NamesS – Names of variables of Scale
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
% •	Dist = 0; distribution of random parameters, by default normal, in WTP space lognormal for the monetary attributes. One value or one for each attribute:
% o	-1 - constant,
% o	0 - normal,
% o	1 - lognormal,
% o	2 - max(b,0) of a normal b
% Other values are an error.
%
%
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; a Hessian supplied to the optimizer is BHHH, 0 is changed to 1
% •	RobustStd = 0; by default not using robust standard errors, set to 1 to use them
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options:
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed to 5, or to 3 without an analytical gradient, with a message,
%   where the optimizer keeps none that gives valid standard errors: numerical gradient, ConstVarActive = 1, L-BFGS, a stop by OutputFcn, a free parameter that is exactly 0, a Hessian of another point after a failed line search,
%   weights with a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once,
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian: many evaluations of the log-likelihood with extrapolation, slow,
% o	4 - use analytical Hessian (not available for HMXL: changed to 3),
% o	5 - use central differences of the analytical gradient at the solution (changed to 3 with Dist = 2, for which there is none)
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
% •	ImportanceSampling = 0; set to 1 to estimate the model once more, from the first estimates, with draws made for each respondent
%   (importance sampling around the posterior of his or her coefficients and latent variables). Use it when few draws count for some
%   respondents ("Respondents <10 draws") or a standard error is smaller than possible ("SE / smallest possible" below 1). Results.IS has
%   the fields of Results (except INPUT) and a results file of its own (HMXL_d_IS_results_...). For Dist -1, 0 and 1 and FullCov 0 and 1.
%   Standard deviations that the data do not tell from zero are kept without standard errors. See DRAWS.md. Its options:
% o	ISNRep = NRep; draws per respondent, a multiple of 4
% o	ISNRepMax = 8*ISNRep; largest mean number of draws per respondent (respondents with noisy scores get more of them)
% o	ISSeed = 1234; seed of these draws
% •	RealMin = 0; 1, 2 and 3 are safeguards against probabilities of zero, see Hybrid/README.md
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
%    Results.HMXL = HMXL(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#


% save tmp_HMXL
% return

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];

if exist('dceSEBound','file') ~= 2 % needed after the estimation
    error('DCE:ToolsVersion','HMXL needs a newer version of the Tools library: update it together with DCE (https://github.com/czaj/Tools).')
end
if nargin < 3 % check no. of inputs
    error('Too few input arguments for HMXL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % HMXL(INPUT,EstimOpt,OptimOpt)
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

if ~isfield(EstimOpt,'SaveTxtOutput') || isempty(EstimOpt.SaveTxtOutput)
    EstimOpt.SaveTxtOutput = 1;
end
if EstimOpt.SaveTxtOutput ~= 0
    EstimOpt = setupDceOutputDefaults(EstimOpt);
    if isfield(EstimOpt,'OutputLogFile') && ~isempty(EstimOpt.OutputLogFile)
        Results.output_txt = EstimOpt.OutputLogFile;
        disp(['HMXL screen output is also being saved to: ' Results.output_txt]);
    end
end

global HMXL_OPT_STATE
HMXL_OPT_STATE = struct();


%% Check data and inputs


disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','HMXL model...\n');
else
    disp('Estimating HMXL model ...')
end

if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if isfield(EstimOpt, 'WTP_space') == 0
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
elseif EstimOpt.FullCov == 1
    disp('with correlated random parameters ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space.')
    else
        disp('in preference-space.')
    end
elseif EstimOpt.FullCov == 2
    disp('with correlated random parameters and latent variables ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space.')
    else
        disp('in preference-space.')
    end
end

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,EstimOpt.NVarA);
    if EstimOpt.WTP_space == 0
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality \n')
    else
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality (monetary parameters assumed log-normal) \n')
        EstimOpt.Dist(end-EstimOpt.WTP_space+1:end) = 1; % cost in WTP-space models log-normally distributed
    end
else
    if length(EstimOpt.Dist) == 1
        EstimOpt.Dist = EstimOpt.Dist.*ones(1,EstimOpt.NVarA);
    elseif length(EstimOpt.Dist) == EstimOpt.NVarA
        EstimOpt.Dist = EstimOpt.Dist(:)';
    else
        error('Incorrect no. of random parameters'' distributions provided')
    end
end
if any(~ismember(EstimOpt.Dist,[-1 0 1 2]))
    error('HMXL:UnsupportedDist',['EstimOpt.Dist = %s: HMXL has no distribution %s. Available: -1 (constant), 0 (normal), ',...
        '1 (lognormal), 2 (normal censored at zero, "spike").'],mat2str(EstimOpt.Dist(:)'),mat2str(unique(EstimOpt.Dist(~ismember(EstimOpt.Dist,[-1 0 1 2])))'))
end
disp(['Random parameters distributions: ',num2str(EstimOpt.Dist),' (-1 - constant, 0 - normal, 1 - lognormal, 2 - spike)'])

if EstimOpt.WTP_space > 0 && sum(EstimOpt.Dist(end-EstimOpt.WTP_space+1:end)==1) > 0 && any(mean(INPUT.Xa(:,end-EstimOpt.WTP_space+1:end)) >= 0)
    cprintf(rgb('DarkOrange'),'WARNING: Cost attributes with log-normally distributed parameters should enter utility function with a ''-'' sign \n')
end

if isfield(EstimOpt,'NLatent') == 0
    EstimOpt.NLatent = 1;
    disp(['Assuming ',num2str(EstimOpt.NLatent)',' Latent Variable(s)']);
else
    disp(num2str(EstimOpt.NLatent,'The model has %1.0f Latent Variable(s)'))
end

if isfield(INPUT,'Xm') == 0
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters
if isfield(INPUT,'Xs') == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarS = size(INPUT.Xs,2); % Number of covariates of scale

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

if isfield(INPUT,'Xstr') == 0 || numel(INPUT.Xstr) == 0
    % 	error('Define variables to structural equations')
    cprintf(rgb('DarkOrange'),'WARNING: Structural equations empty.\n')
    INPUT.Xstr = zeros(size(INPUT.Y,1),0);
end
if isfield(INPUT,'Xmea') == 0 || numel(INPUT.Xmea) == 0
    % 	error('Define attitudes to measurment equations')
    cprintf(rgb('DarkOrange'),'WARNING: Measurement equations empty.\n')
    INPUT.Xmea = zeros(size(INPUT.Y,1),0);
elseif size(INPUT.Xmea,1) ~= size(INPUT.Xa)
    error('Incorrect number of observations for measurement equations.')
end

if isfield(INPUT,'Xmea_exp') == 0 || numel(INPUT.Xmea_exp) == 0 % additional covariates for explaining Measurement equations
    INPUT.Xmea_exp = [];
    EstimOpt.MeaExpMatrix = zeros(1,size(INPUT.Xmea,2));
else
    if isfield(EstimOpt,'MeaExpMatrix') == 0
        cprintf(rgb('DarkOrange'),'WARNING: MeaExpMatrix not defined - assuming that every measurement equation is explained with additional covariates \n')
        EstimOpt.MeaExpMatrix = ones(1,size(INPUT.Xmea,2));
    elseif ~isvector(EstimOpt.MeaExpMatrix) || numel(EstimOpt.MeaExpMatrix) ~= size(INPUT.Xmea,2)
        error('Additional covariates of measurement equations erroneously defined (EstimOpt.MeaExpMatrix must have one element per indicator: 1 - all columns of INPUT.Xmea_exp enter its equation, 0 - none)')
    else
        EstimOpt.MeaExpMatrix = EstimOpt.MeaExpMatrix(:)';
    end
end

if isfield(EstimOpt,'MeaMatrix')
    if size(EstimOpt.MeaMatrix,2) ~= size(INPUT.Xmea,2) || size(EstimOpt.MeaMatrix,1) ~= EstimOpt.NLatent
        error('Measurement equations erroneously defined (incorrect size of the MeaMatrix)')
    elseif ismember(0,(ismember(EstimOpt.MeaMatrix,[0,1])))
        error('Measurement equations erroneously defined (incorrect values in the MeaMatrix)')
    elseif any(any(EstimOpt.MeaMatrix == 1,2) == 0)
        %         error('Measurment equations erroneously defined (some Latent Variables without measurement equations in the MeaMatrix)')
        cprintf(rgb('DarkOrange'),'WARNING: Some of the LV not associated with any measurement equations.\n')
    elseif any(any(EstimOpt.MeaMatrix == 1) == 0)
        error('Measurement equations erroneously defined (some measurement variables unused)')
    end
elseif size(INPUT.Xmea,2) == 0
    EstimOpt.MeaMatrix = ones(EstimOpt.NLatent,size(INPUT.Xmea,2));
else
    EstimOpt.MeaMatrix = ones(EstimOpt.NLatent,size(INPUT.Xmea,2));
    disp('Assuming every Latent Variable in every measurement equation')
end


if isfield(EstimOpt,'MeaSpecMatrix') == 0 || numel(EstimOpt.MeaSpecMatrix) == 0
    EstimOpt.MeaSpecMatrix = zeros(1,size(INPUT.Xmea,2));
    if size(INPUT.Xmea,2) > 0
        disp('Using OLS for every measurement equation')
    end
end
if numel(EstimOpt.MeaSpecMatrix) == 1 % if only one number provided - replicate it for all Measurement variables
    EstimOpt.MeaSpecMatrix = EstimOpt.MeaSpecMatrix*ones(1,size(INPUT.Xmea,2));
end
if size(EstimOpt.MeaSpecMatrix,2) ~= size(INPUT.Xmea,2)
    error('Measurement specification (model) erroneously defined')
end

EstimOpt.NVarStr = size(INPUT.Xstr,2);  % no. of variables in structural equation
EstimOpt.NVarMea = sum(sum(EstimOpt.MeaMatrix)); % no of parameters for Measurements without couting cutoffs, constants etc
EstimOpt.NVarMeaExp = size(INPUT.Xmea_exp,2);

% Missing measurement indicators are derived internally from INPUT.Xmea.
% This avoids script-level size mismatches when DATA has been filtered before
% INPUT is created. If EstimOpt.MissingIndMea is supplied, accept either the
% current long format (NAlt*NCT*NP x NXmea) or respondent-level format
% (NP x NXmea), then combine it with the NaN/Inf-based indicator.
AutoMissingIndMea = ~isfinite(INPUT.Xmea);
if isfield(EstimOpt,'MissingIndMea') == 0 || isempty(EstimOpt.MissingIndMea)
    EstimOpt.MissingIndMea = AutoMissingIndMea;
elseif isequal(size(EstimOpt.MissingIndMea),size(INPUT.Xmea))
    EstimOpt.MissingIndMea = (EstimOpt.MissingIndMea ~= 0) | AutoMissingIndMea;
elseif size(INPUT.Xmea,1) == EstimOpt.NAlt*EstimOpt.NCT*EstimOpt.NP && isequal(size(EstimOpt.MissingIndMea),[EstimOpt.NP,size(INPUT.Xmea,2)])
    RowPerP_tmp = EstimOpt.NAlt*EstimOpt.NCT;
    RespInd_tmp = ceil((1:size(INPUT.Xmea,1))'/RowPerP_tmp);
    EstimOpt.MissingIndMea = (EstimOpt.MissingIndMea(RespInd_tmp,:) ~= 0) | AutoMissingIndMea;
    clear RowPerP_tmp RespInd_tmp;
else
    cprintf(rgb('DarkOrange'),'WARNING: EstimOpt.MissingIndMea has incompatible size - ignoring it and detecting missing Xmea from INPUT.Xmea.\n')
    EstimOpt.MissingIndMea = AutoMissingIndMea;
end
if exist('hybrid_used_rows','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'Hybrid'));
end
[usedRows,firstRow] = hybrid_used_rows(INPUT.MissingInd,EstimOpt.NAlt*EstimOpt.NCT);
EstimOpt.MissingIndMea = EstimOpt.MissingIndMea & usedRows; % NaN in the rows of a choice task without an answer do not make the indicator of a respondent missing
INPUT.Xmea(EstimOpt.MissingIndMea == 1) = NaN;
clear AutoMissingIndMea;

for i = 1:size(EstimOpt.MeaMatrix,2)
    if sum(isnan(INPUT.Xmea((INPUT.MissingInd == 0) & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains NaN values - they will be treated as missing. \n', i)
        EstimOpt.MissingIndMea(isnan(INPUT.Xmea(:,i)),i) = 1;
    end
    if sum(isinf(INPUT.Xmea((INPUT.MissingInd == 0) & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains Inf values - they will be treated as missing. \n', i)
        EstimOpt.MissingIndMea(isinf(INPUT.Xmea(:,i)),i) = 1;
    end
    if EstimOpt.MeaSpecMatrix(i) > 0
        if EstimOpt.MeaSpecMatrix(i) > 0 && numel(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 10
            cprintf(rgb('DarkOrange'),'WARNING: There are over 10 levels for measurement variable %d \n',i)
        end
    end
    if EstimOpt.MeaSpecMatrix(i) > 0
        if EstimOpt.MeaSpecMatrix(i) == 1 % MNL
            % Make observed unique values positive (avoid problems with dummyvar),
            % but leave missing measurement rows as NaN.
            idxMNLtmp = usedRows & (EstimOpt.MissingIndMea(:,i) == 0) & isfinite(INPUT.Xmea(:,i));
            [~, ~, indAval] = unique(INPUT.Xmea(idxMNLtmp,i));
            INPUT.Xmea(idxMNLtmp,i) = indAval;
            INPUT.Xmea(~idxMNLtmp & EstimOpt.MissingIndMea(:,i) == 1,i) = NaN;
            clear idxMNLtmp indAval
        end
    end
end

for i = 1:EstimOpt.NVarStr
    if sum(isnan(INPUT.Xstr(INPUT.MissingInd == 0,i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Structural variable %d contains NaN values \n',i)
    end
    if sum(isinf(INPUT.Xstr(INPUT.MissingInd == 0,i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Structural variable %d contains Inf values \n',i)
    end
    if max(INPUT.Xstr(INPUT.MissingInd == 0,i)) == min(INPUT.Xstr(INPUT.MissingInd == 0,i))
        cprintf(rgb('DarkOrange'),'WARNING: Structural variable %d is the same for all respondents - its coefficient cannot be estimated \n',i)
    end
end
for i = 1:EstimOpt.NVarMeaExp
    if any(~isfinite(INPUT.Xmea_exp(INPUT.MissingInd == 0,i)))
        cprintf(rgb('DarkOrange'),'WARNING: Covariate %d of the measurement equations contains NaN or Inf values \n',i)
    end
    if max(INPUT.Xmea_exp(INPUT.MissingInd == 0,i)) == min(INPUT.Xmea_exp(INPUT.MissingInd == 0,i))
        cprintf(rgb('DarkOrange'),'WARNING: Covariate %d of the measurement equations is the same for all respondents - its coefficients cannot be estimated \n',i)
    end
end

if EstimOpt.NVarMeaExp > 0
    if isfield(EstimOpt,'NamesMeaExp') == 0 || isempty(EstimOpt.NamesMeaExp) || length(EstimOpt.NamesMeaExp) ~= EstimOpt.NVarMeaExp
        EstimOpt.NamesMeaExp = (1:EstimOpt.NVarMeaExp)';
        EstimOpt.NamesMeaExp = cellstr(num2str(EstimOpt.NamesMeaExp));
    elseif size(EstimOpt.NamesMeaExp,1) ~= EstimOpt.NVarMeaExp
        EstimOpt.NamesMeaExp = EstimOpt.NamesMeaExp';
    end
end

if isfield(EstimOpt,'CountCut') == 0
    EstimOpt.CountCut = 80;
end
if any(EstimOpt.MeaSpecMatrix == 3 | EstimOpt.MeaSpecMatrix == 4 | EstimOpt.MeaSpecMatrix == 5 | EstimOpt.MeaSpecMatrix == 6)
    IndxTmp =  EstimOpt.MeaSpecMatrix == 3 | EstimOpt.MeaSpecMatrix == 4 | EstimOpt.MeaSpecMatrix == 5 | EstimOpt.MeaSpecMatrix == 6;
    XmeaTmp = INPUT.Xmea(:,IndxTmp);
    if any(XmeaTmp(:) > EstimOpt.CountCut)
        XmeaTmp(XmeaTmp > EstimOpt.CountCut) = EstimOpt.CountCut;
        INPUT.Xmea(:,IndxTmp) = XmeaTmp;
        cprintf(rgb('DarkOrange'),['WARNING: Values of count data measurement equations are too high, they were censored to ',num2str(EstimOpt.CountCut),'\n'])
    end
end

if sum(any(EstimOpt.MissingIndMea == 1) & (EstimOpt.MeaSpecMatrix ~= 0 & EstimOpt.MeaSpecMatrix ~= 2),2) > 0
    error('Missing Indicators possible only for OLS and Ordered Probit')
end

if EstimOpt.NLatent > 0
    if ~isfield(EstimOpt,'NamesLV') || isempty(EstimOpt.NamesLV) || length(EstimOpt.NamesLV) ~= EstimOpt.NLatent
        disp('Using autogenerated Latent Variables'' names');
        EstimOpt.NamesLV = {};
        for i = 1:EstimOpt.NLatent
            EstimOpt.NamesLV = [EstimOpt.NamesLV;cellfun(@(x)[x num2str(i)],{'LV '},'UniformOutput',0)];
        end
    else
        EstimOpt.NamesLV = cellstr(EstimOpt.NamesLV(:)); % also names given as strings
    end
    LVlist2 = {};
    for i = 1:EstimOpt.NLatent
        LVlist2 = [LVlist2;cellfun(@(x)[x num2str(i)],{'LV'},'UniformOutput',0)]; %#ok<AGROW>
    end
end

EstimOpt.Names = [];% Names of the models
EstimOpt.NVarcut = 0; % no of cutoffs for ordered probits + constants + variances for OLS
EstimOpt.NVarcut0 = 0; % no of cutoffs for HMNL0
EstimOpt.CutMatrix = zeros(1,size(INPUT.Xmea,2));
EstimOpt.NamesMea_tmp = {};
for i = 1:size(INPUT.Xmea,2)
    if EstimOpt.MeaSpecMatrix(i) == 2 %Ordered probit: cutoffs
        EstimOpt.NVarcut = EstimOpt.NVarcut + length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.CutMatrix(i) = length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        %for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        %end
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        for n = 1:(length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;cellfun(@(x)[x num2str(n)],{'Cutoff '},'UniformOutput',0)];
        end
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1;
        EstimOpt.Names = [EstimOpt.Names,'OP '];
    elseif EstimOpt.MeaSpecMatrix(i) == 0 % OLS
        EstimOpt.NVarcut = EstimOpt.NVarcut + 2 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %OLS: constant + sigma
        EstimOpt.CutMatrix(i) = 2 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 2;
        EstimOpt.Names = [EstimOpt.Names,'OLS '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Sigma'}];
    elseif EstimOpt.MeaSpecMatrix(i) == 1 % MNL
        % rescale Xmea MNL so that the minimum value is 1
        if min(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) <= 0
            INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i) = INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i) - min(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) + 1;
        end
        % test if only integer valus
        if ~all(ceil(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i)) == floor(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i)))
            error(num2str(i,'Measurement variable %1.0f is modelled using MNL - all values must be integer'));
        end
        EstimOpt.NVarcut = EstimOpt.NVarcut + (length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 2)*sum(EstimOpt.MeaMatrix(:,i)) + (length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1)*(1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0)); % constants + additional coefficients
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1;
        EstimOpt.Names = [EstimOpt.Names,'MNL '];
        EstimOpt.CutMatrix(i) = (1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0) + sum(EstimOpt.MeaMatrix(:,i)))*(length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1);
        for j = 1:(length(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) - 1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{num2str(j+1,'Cons. (%1.0f vs. 1)')}];
            %for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
                EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
            %end
            if EstimOpt.MeaExpMatrix(i) ~=0
                EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
            end
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 3 % Poisson
        EstimOpt.NVarcut = EstimOpt.NVarcut + 1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 1 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 1;
        EstimOpt.Names = [EstimOpt.Names,'POISS '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~=0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 4 % Negative Binomial
        EstimOpt.NVarcut = EstimOpt.NVarcut + 2 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 2 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 2;
        EstimOpt.Names = [EstimOpt.Names,'NB '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        %for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        %end
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Theta'}];
    elseif EstimOpt.MeaSpecMatrix(i) == 5 % ZIP
        EstimOpt.NVarcut = EstimOpt.NVarcut + 2 + sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 2 + 2*sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 2;
        EstimOpt.Names = [EstimOpt.Names,'ZIP '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp  = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 6 % ZINB
        EstimOpt.NVarcut = EstimOpt.NVarcut + 3 + sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 3 + 2*sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 3;
        EstimOpt.Names = [EstimOpt.Names,'ZINB '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(EstimOpt.MeaMatrix(:,i) == 1)];
        if EstimOpt.MeaExpMatrix(i) ~= 0
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Theta'}];
    end
end

if isfield(EstimOpt,'Scores') == 0 || isempty(EstimOpt.Scores)
    EstimOpt.Scores = 0;
end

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
else
    EstimOpt.NamesM = {};
end
if isfield(EstimOpt,'NamesStr') == 0 || isempty(EstimOpt.NamesStr) || length(EstimOpt.NamesStr) ~= EstimOpt.NVarStr
    EstimOpt.NamesStr = (1:EstimOpt.NVarStr)';
    EstimOpt.NamesStr = cellstr(num2str(EstimOpt.NamesStr));
elseif size(EstimOpt.NamesStr,1) ~= EstimOpt.NVarStr
    EstimOpt.NamesStr = EstimOpt.NamesStr';
end

if isfield(EstimOpt,'NamesMea') == 0 || isempty(EstimOpt.NamesMea) || length(EstimOpt.NamesMea) ~= size(INPUT.Xmea,2)
    EstimOpt.NamesMea = (1:size(INPUT.Xmea,2))';
    EstimOpt.NamesMea = cellstr(num2str(EstimOpt.NamesMea));
elseif size(EstimOpt.NamesMea,1) ~= size(INPUT.Xmea,2)
    EstimOpt.NamesMea = EstimOpt.NamesMea';
end
if EstimOpt.NVarS > 0
    if isfield(EstimOpt,'NamesS') == 0 || isempty(EstimOpt.NamesS) || length(EstimOpt.NamesS) ~= EstimOpt.NVarS
        EstimOpt.NamesS = (1:EstimOpt.NVarS)';
        EstimOpt.NamesS = cellstr(num2str(EstimOpt.NamesS));
    elseif size(EstimOpt.NamesS,1) ~= EstimOpt.NVarS
        EstimOpt.NamesS = EstimOpt.NamesS';
    end
end

if isfield(EstimOpt,'ScaleLV') == 0
    EstimOpt.ScaleLV = 0;
elseif EstimOpt.ScaleLV == 1
    EstimOpt.NVarS = EstimOpt.NVarS+EstimOpt.NLatent;
end
if EstimOpt.ScaleLV == 1
    if EstimOpt.NVarS == EstimOpt.NLatent
        EstimOpt.NamesS = [];
    end
    for i = 1:EstimOpt.NLatent
        EstimOpt.NamesS = [EstimOpt.NamesS;EstimOpt.NamesLV(i)];
    end
end


if size(INPUT.Xmea,2) > 0
    disp(['Using following models for attitudes: ' char(EstimOpt.Names)]);
end

%% Rescructure data

%INPUT.YY = reshape(INPUT.Y,EstimOpt.NAlt,EstimOpt.NCT,1,EstimOpt.NP);
%INPUT.YY = INPUT.YY(:,:,ones(1,1,EstimOpt.NRep,1),:); % NAlt x NCT x NRep x NP

% INPUT.YYY = reshape(INPUT.Y,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP]);
% idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP])) == EstimOpt.NAlt;
% INPUT.YYY(idx == 1) = NaN; % replace YYY in missing choice-tasks with NaN
% INPUT.YY = reshape(INPUT.YYY,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
%
%
% INPUT.Xa(INPUT.MissingInd == 1,:) = NaN;
% INPUT.XXa = reshape(INPUT.Xa',[EstimOpt.NVarA,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
% INPUT.XXa = permute(INPUT.XXa,[2 1 3]); % NAlt*NCT x NVarA x NP

INPUT.XXa = reshape(INPUT.Xa,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP,EstimOpt.NVarA]);
INPUT.XXa = permute(INPUT.XXa,[1 3 2]);
INPUT.YY = reshape(INPUT.Y,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);

INPUT.Xstr = double(INPUT.Xstr(firstRow,:));
% normalize explanatory variables for structural equations:
if ~isfield(EstimOpt,'StrNorm')
    EstimOpt.StrNorm = ones(EstimOpt.NVarStr,1);
elseif length(EstimOpt.StrNorm) ~= EstimOpt.NVarStr && length(EstimOpt.StrNorm) ~= 1
    cprintf(rgb('DarkOrange'),'WARNING:  Structural variables normalization options (EstimOpt.StrNorm) incorrect - variables not normalized \n')
    EstimOpt.StrNorm = zeros(EstimOpt.NVarStr,1);
elseif length(EstimOpt.StrNorm) == 1
    EstimOpt.StrNorm = EstimOpt.StrNorm(ones(EstimOpt.NVarStr,1),1);
end
INPUT.Xstr(:,all(INPUT.Xstr == INPUT.Xstr(1,:),1)) = 0; % the same for all respondents: no effect, as the latent variables are standardised; exactly zero (the computed standard deviation of 0.1, 0.1, ... is not)
if any(EstimOpt.StrNorm > 0)
    stdx = std(INPUT.Xstr(:,EstimOpt.StrNorm == 1),0,1);
    stdx(stdx == 0) = 1; % a covariate without variation, as in MIMIC
    INPUT.Xstr(:,EstimOpt.StrNorm == 1) = (INPUT.Xstr(:,EstimOpt.StrNorm == 1) - mean(INPUT.Xstr(:,EstimOpt.StrNorm == 1),1))./stdx;
end

% Measurement variables are respondent-level. Collapse the long
% missing-indicator matrix to NP x NMea before passing it to LL_hmxl.
% Using any(...) is safer than taking only the first row, because it still
% flags the measurement as missing if the NaN/Inf appears in any repeated
% alternative/choice-task row.
NMea_tmp = size(INPUT.Xmea,2);
NRowsPerP_tmp = EstimOpt.NAlt*EstimOpt.NCT;
MissingIndMea_tmp = reshape(EstimOpt.MissingIndMea,[NRowsPerP_tmp,EstimOpt.NP,NMea_tmp]);
EstimOpt.MissingIndMea = reshape(squeeze(any(MissingIndMea_tmp,1)),[EstimOpt.NP,NMea_tmp]);

INPUT.Xmea = INPUT.Xmea(firstRow,:);
INPUT.Xmea(EstimOpt.MissingIndMea == 1) = NaN;
for i = find(any(EstimOpt.MissingIndMea,1))
    cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d is missing for %d of %d respondents - it adds nothing to their likelihood \n',i,sum(EstimOpt.MissingIndMea(:,i)),EstimOpt.NP)
end
EstimOpt.MissingInd_tmp = all(reshape(INPUT.MissingInd,[NRowsPerP_tmp,EstimOpt.NP]) ~= 0,1)'; % respondents without any choice row (the first row alone can belong to a missing task)
clear NMea_tmp NRowsPerP_tmp MissingIndMea_tmp;

legacyHybrid = (isfield(EstimOpt,'HybridBlockSize') && isequal(EstimOpt.HybridBlockSize,0)) || ...
    any(~ismember(EstimOpt.Dist,[-1 0 1])) || ...
    (EstimOpt.WTP_space > 0 && any(~ismember(EstimOpt.WTP_matrix,EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA)));
if EstimOpt.NVarM > 0
    Xm_tmp = reshape(INPUT.Xm',[EstimOpt.NVarM,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
    Xm_resp = zeros(EstimOpt.NVarM,EstimOpt.NP);
    Xm_varies = false(EstimOpt.NVarM,EstimOpt.NP);
    for n = 1:EstimOpt.NP
        for i = 1:EstimOpt.NVarM
            x = Xm_tmp(i,~isnan(INPUT.YY(:,n)),n);
            if ~isempty(x)
                Xm_resp(i,n) = x(1);
                Xm_varies(i,n) = ~isequaln(x,repmat(x(1),size(x)));
            end
        end
    end
    EstimOpt.mCT = any(Xm_varies(:));
    if EstimOpt.mCT ~= 0 && EstimOpt.Scores ~= 0
        error('HMXL:ScoresXm','EstimOpt.Scores = 1 is not available when INPUT.Xm vary between choice tasks or alternatives: a respondent then has no single coefficient vector. Set EstimOpt.Scores = 0.')
    end
    if EstimOpt.mCT == 0
        INPUT.Xm = Xm_resp; % NVarM x NP
    else
        INPUT.Xm = permute(Xm_tmp,[2 1 3]); % NAlt*NCT x NVarM x NP
        if EstimOpt.FullCov == 2 && EstimOpt.NumGrad == 0 && legacyHybrid
            EstimOpt.NumGrad = 1;
            cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - analytical gradient for task-specific Xm in HMXL FullCov==2 is not supported. \n')
        end
    end
else
    EstimOpt.mCT = 0;
    INPUT.Xm = zeros(0,EstimOpt.NP);
end
if EstimOpt.NVarMeaExp > 0
    INPUT.Xmea_exp = INPUT.Xmea_exp(firstRow,:);
    % normalize explanatory variables for measurement equations:
    if ~isfield(EstimOpt,'MeaExpNorm')
        EstimOpt.MeaExpNorm = ones(EstimOpt.NVarMeaExp,1);
    elseif length(EstimOpt.MeaExpNorm) ~= EstimOpt.NVarMeaExp && length(EstimOpt.MeaExpNorm) ~= 1
        cprintf(rgb('DarkOrange'),'WARNING: Explanatory measurement variables normalization options (EstimOpt.MeaExpNorm) incorrect - variables not normalized \n')
        EstimOpt.MeaExpNorm = zeros(EstimOpt.NVarMeaExp,1);
    elseif length(EstimOpt.MeaExpNorm) == 1
        EstimOpt.MeaExpNorm = EstimOpt.MeaExpNorm(ones(EstimOpt.NVarMeaExp,1),1);
    end
    if any(EstimOpt.MeaExpNorm > 0)
        INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm(:)' == 1 & all(INPUT.Xmea_exp == INPUT.Xmea_exp(1,:),1)) = 0; % the same for all respondents: exactly zero (the computed standard deviation of 0.1, 0.1, ... is not)
        stdx = std(INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1),0,1);
        stdx(stdx == 0) = 1;
        INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1) = (INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1) - mean(INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1),1))./stdx;
    end
end

EstimOpt.indx1 = [];
EstimOpt.indx2 = [];
EstimOpt.indx3 = [];
if EstimOpt.NumGrad == 0 && EstimOpt.FullCov > 0
    for i = 1:EstimOpt.NVarA
        EstimOpt.indx1 = [EstimOpt.indx1,i:EstimOpt.NVarA];
        EstimOpt.indx2 = [EstimOpt.indx2,i*ones(1,EstimOpt.NVarA+1-i)];
    end
    if EstimOpt.FullCov == 2
        aa = 1;
        ab = sum(1:EstimOpt.NVarA);
        for i = 1:EstimOpt.NVarA
            EstimOpt.indx3 = [EstimOpt.indx3,aa:(aa+EstimOpt.NVarA-i),ab+i];
            aa = aa+EstimOpt.NVarA-i+1;
        end
    end
end

% save tmp1

%% Estimating MIMIC0

if size(INPUT.Xmea,2) > 0
    OptimOpt_0 = optimoptions('fminunc');
    OptimOpt_0.Algorithm = 'quasi-newton';
    OptimOpt_0.GradObj = 'off';
    OptimOpt_0.Hessian = 'off';
    OptimOpt_0.Display = 'off';
    OptimOpt_0.FunValCheck = 'off';
    OptimOpt_0.Diagnostics = 'off';
    LLfun0 = @(B) LL_hmnl0(INPUT.Xmea,EstimOpt,B,INPUT.W);
    b0_mimic0 = MIMIC0_starting_values(INPUT.Xmea,EstimOpt);
    LL0_start = LLfun0(b0_mimic0);
    if ~isfinite(LL0_start)
        cprintf(rgb('DarkOrange'),'WARNING: MIMIC0 empirical starting values returned a non-finite objective; using small generic starts. \n')
        b0_mimic0 = 0.001*ones(EstimOpt.NVarcut0,1);
    end
    [Results.MIMIC0.bhat,LL0] = fminunc(LLfun0,b0_mimic0,OptimOpt_0);
    Results.MIMIC0.LL = -LL0;
else
    Results.MIMIC0.bhat = [];
    Results.MIMIC0.LL = 0;
end

%% Starting values
b0User = false; % starting values given by the user
if EstimOpt.FullCov == 0
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA*(2 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut + EstimOpt.NVarS,'HMXL_d',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'HMXL_d') && isfield(Results_old.HMXL_d,'b0') % starting values provided
        Results_old.HMXL_d.b0_old = Results_old.HMXL_d.b0(:);
        Results_old.HMXL_d = rmfield(Results_old.HMXL_d,'b0');
        if length(Results_old.HMXL_d.b0_old) ~= (EstimOpt.NVarA*(2 + EstimOpt.NLatent + EstimOpt.NVarM) + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut+EstimOpt.NVarS)
            cprintf(rgb('DarkOrange'),'WARNING:  Incorrect no. of starting values or model specification \n')
            Results_old.HMXL_d = rmfield(Results_old.HMXL_d,'b0_old');
        else
            b0 = Results_old.HMXL_d.b0_old(:);
            b0User = true;
            disp('Using provided HMXL_d starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if isfield(Results_old,'HMNL') && isfield(Results_old.HMNL,'bhat')
            % if isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat')
            %     disp('Using HMNL and MXL_d results as starting values')
            %     save tmp1
            %     Results_old.HMNL.bhat = Results_old.HMNL.bhat(:);
            %     Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
            %     b0 = [Results_old.MXL_d.bhat(1:2*EstimOpt.NVarA);zeros(EstimOpt.NVarA*EstimOpt.NLatent,1);Results_old.HMNL.bhat(EstimOpt.NVarA*(1+EstimOpt.NLatent)+1:end)];
            % else
            %     disp('Using HMNL results as starting values')
            %     Results_old.HMNL.bhat = Results_old.HMNL.bhat(:);
            %     b0 = [Results_old.HMNL.bhat(1:EstimOpt.NVarA);max(1,sqrt(abs(Results_old.HMNL.bhat(1:EstimOpt.NVarA))));Results_old.HMNL.bhat(EstimOpt.NVarA+1:end)];
            %     if sum(EstimOpt.Dist == 1) > 0 && ~any(Results_old.HMNL.EstimOpt.Dist == 1)
            %         b0(EstimOpt.Dist == 1) = log(abs(b0(EstimOpt.Dist == 1)));
            %     end
            % end
            if isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat') && isfield(Results_old.HMNL,'bhat')
                disp('Using MXL_d and HMNL results as starting values')
                Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
                Results_old.HMNL.bhat = lognormalInHMXL(Results_old.HMNL,EstimOpt,INPUT.Xm);
                b0 = [Results_old.MXL_d.bhat(1:2*EstimOpt.NVarA);Results_old.HMNL.bhat(EstimOpt.NVarA+1:end)];
                if isfield(Results_old.MXL_d,'EstimOpt') && isfield(Results_old.MXL_d.EstimOpt,'Dist')
                    idxLog = find(EstimOpt.Dist(:) == 1 & Results_old.MXL_d.EstimOpt.Dist(:) ~= 1 & b0(1:EstimOpt.NVarA) ~= 0); % the means are those of MXL_d: a coefficient lognormal there too has the mean of its logarithm already
                    b0(EstimOpt.NVarA+idxLog) = min(1,abs(b0(EstimOpt.NVarA+idxLog)./b0(idxLog)));
                    b0(idxLog) = log(abs(b0(idxLog)));
                end
            else
                error('No starting values available - run MXL_d and HMNL first')
            end
        else
            error('No starting values available - run MXL_d and HMNL first')
        end
    end
elseif EstimOpt.FullCov == 1
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA*(1 + EstimOpt.NLatent+EstimOpt.NVarM) + sum(1:EstimOpt.NVarA) + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut + EstimOpt.NVarS,'HMXL',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'HMXL') && isfield(Results_old.HMXL,'b0') % starting values provided
        Results_old.HMXL.b0_old = Results_old.HMXL.b0(:);
        Results_old.HMXL = rmfield(Results_old.HMXL,'b0');
        if length(Results_old.HMXL.b0_old) ~= (EstimOpt.NVarA*(1 + EstimOpt.NLatent+EstimOpt.NVarM) + sum(1:EstimOpt.NVarA) + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut + EstimOpt.NVarS)
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.HMXL = rmfield(Results_old.HMXL,'b0_old');
        else
            b0 = Results_old.HMXL.b0_old(:);
            b0User = true;
            disp('Using provided HMXL starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if isfield(Results_old,'HMXL_d') && isfield(Results_old.HMXL_d,'bhat')
            disp('Using HMXL_d results as starting values')
            Results_old.HMXL_d.bhat = Results_old.HMXL_d.bhat(:);
            vc_tmp = diag(Results_old.HMXL_d.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2)).^2;
            b0 = [Results_old.HMXL_d.bhat(1:EstimOpt.NVarA);vc_tmp(tril(ones(size(vc_tmp))) == 1);Results_old.HMXL_d.bhat(EstimOpt.NVarA*2+1:end)];
        elseif isfield(Results_old,'HMNL') && isfield(Results_old.HMNL,'bhat')
            disp('Using HMNL results as starting values')
            Results_old.HMNL.bhat = lognormalInHMXL(Results_old.HMNL,EstimOpt,INPUT.Xm);
            b0 = [Results_old.HMNL.bhat(1:EstimOpt.NVarA);zeros(sum(1:EstimOpt.NVarA,2),1);Results_old.HMNL.bhat(EstimOpt.NVarA+1:end)];
        else
            error('No starting values available - run HMNL or HMXL_d first')
        end
    end

elseif EstimOpt.FullCov == 2 % allowing for correlation between random terms and LV
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:(EstimOpt.NVarA+EstimOpt.NLatent)) - EstimOpt.NLatent + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut + EstimOpt.NVarS,'HMXL_e',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'HMXL_e') && isfield(Results_old.HMXL_e,'b0') % starting values provided
        Results_old.HMXL_e.b0_old = Results_old.HMXL_e.b0(:);
        Results_old.HMXL_e = rmfield(Results_old.HMXL_e,'b0');
        if length(Results_old.HMXL_e.b0_old) ~= (EstimOpt.NVarA*(1 + EstimOpt.NLatent + EstimOpt.NVarM) + sum(1:(EstimOpt.NVarA+EstimOpt.NLatent)) - EstimOpt.NLatent + EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut + EstimOpt.NVarS)
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.HMXL_e = rmfield(Results_old.HMXL_e,'b0_old');
        else
            b0 = Results_old.HMXL_e.b0_old(:);
            b0User = true;
            disp('Using provided HMXL_e starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var')
        if isfield(Results_old,'HMXL') && isfield(Results_old.HMXL,'bhat')
            disp('Using HMXL results as starting values')
            Results_old.HMXL.bhat = Results_old.HMXL.bhat(:);
            VC = tril(ones(EstimOpt.NVarA));
            VC(VC == 1) = Results_old.HMXL.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA));
            VC = [VC,zeros(EstimOpt.NVarA,EstimOpt.NLatent)];
            VC = [VC;zeros(EstimOpt.NLatent,EstimOpt.NVarA+EstimOpt.NLatent)];
            VCtmp = tril(ones(size(VC)));
            VCtmp2 = diag(ones(EstimOpt.NLatent+EstimOpt.NVarA,1));
            VCtmp2(1:EstimOpt.NVarA,1:EstimOpt.NVarA) = 0;
            VCtmp(VCtmp2 == 1) = 0;
            b0 = [Results_old.HMXL.bhat(1:EstimOpt.NVarA);VC(VCtmp == 1);Results_old.HMXL.bhat(EstimOpt.NVarA+sum(1:EstimOpt.NVarA)+1:end)];
        else
            error('No starting values available - run HMXL')
        end
    end
end

%% Optimization Options

if  isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
end

if isfield(EstimOpt,'StrMatrix') && ~isempty(EstimOpt.StrMatrix)
    if size(EstimOpt.StrMatrix,1) == EstimOpt.NLatent && (size(EstimOpt.StrMatrix,2) == 1 || size(EstimOpt.StrMatrix,2) == EstimOpt.NVarStr) && any(any(EstimOpt.StrMatrix ~= 1))
        if size(EstimOpt.StrMatrix,2) ~= EstimOpt.NVarStr
            EstimOpt.StrMatrix = repmat(EstimOpt.StrMatrix,[1,EstimOpt.NVarStr]);
        end
        if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive)
            EstimOpt.BActive = ones(1,size(b0,1));
        end
        EstimOpt.BActive = StrSelect(EstimOpt,EstimOpt.FullCov+2);
    elseif size(EstimOpt.StrMatrix,1) ~= EstimOpt.NLatent || (size(EstimOpt.StrMatrix,2) ~= 1 && size(EstimOpt.StrMatrix,2) ~= EstimOpt.NVarStr) % a matrix of ones of the right size restricts nothing
        error('Structural variables matrix (EstimOpt.StrMatrix) erroneously defined')
    end
end

if sum(EstimOpt.Dist == -1) > 0
    if isfield(EstimOpt,'BActive') == 0 || isempty(EstimOpt.BActive)
        EstimOpt.BActive = ones(1,length(b0));
    end
    if EstimOpt.FullCov == 0
        EstimOpt.BActive(EstimOpt.NVarA+find(EstimOpt.Dist == -1)) = 0;
        b0(EstimOpt.NVarA+find(EstimOpt.Dist == -1)) = 0; % a constant coefficient has no dispersion, whatever the starting values (as in MXL)
    elseif EstimOpt.FullCov == 1
        Vt = tril(ones(EstimOpt.NVarA));
        Vt(EstimOpt.Dist == -1,:) = 0;
        Vt(:,EstimOpt.Dist == -1) = 0;
        EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) = EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)).*(Vt(tril(ones(size(Vt))) ~= 0)');
        b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)) = b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)).*Vt(tril(ones(size(Vt))) ~= 0);
    elseif EstimOpt.FullCov == 2
        % TO BE DONE
        Vt = tril(ones(EstimOpt.NVarA+EstimOpt.NLatent));
        %         Vt(find(EstimOpt.Dist == -1),:) = 0;
        Vt(EstimOpt.Dist == -1,:) = 0;
        %         Vt(:,find(EstimOpt.Dist == -1)) = 0;
        Vt(:,EstimOpt.Dist == -1) = 0;
        VCtmp = tril(ones(size(Vt)));
        VCtmp2 = diag(ones(EstimOpt.NLatent+EstimOpt.NVarA,1));
        VCtmp2(1:EstimOpt.NVarA,1:EstimOpt.NVarA) = 0;
        VCtmp(VCtmp2 == 1) = 0;
        EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent) = EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent).*(Vt(VCtmp ~= 0)');
        b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent) = b0(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent).*Vt(VCtmp ~= 0);
    end
end

if isfield(EstimOpt,'LVMatrix') && ~isempty(EstimOpt.LVMatrix)
    if size(EstimOpt.LVMatrix,1) ~= EstimOpt.NVarA
        error('Incorrect size of EstimOpt.LVMatrix - number of rows must be equal to the number of attributes')
    elseif size(EstimOpt.LVMatrix,2) ~= EstimOpt.NLatent
        error('Incorrect size of EstimOpt.LVMatrix - number of columns must be equal to the number of Latent Variables')
    end
    % else
    %     EstimOpt.LVMatrix = ones(EstimOpt.NVarA,EstimOpt.NLatent);
    % end
    %
    % if isfield(EstimOpt,'LVMatrix')
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive)
        EstimOpt.BActive = ones(1,length(b0));
    end
    links = hybrid_lv_indices('HMXL',EstimOpt);
    EstimOpt.BActive(links(EstimOpt.LVMatrix(:) == 0)) = 0; % zeros of EstimOpt.BActive stay zeros, as with StrMatrix
end
b0 = hybrid_excluded_start('HMXL',EstimOpt,b0,b0User);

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

%% Generate pseudo-random draws

EstimOpt = dceSimulationDefaults(EstimOpt);

callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % rng(Seed1) makes a new stream for the draws: the caller's own is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
    rng(EstimOpt.Seed1);
end
cprintf('Simulation with ');
cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);

drawDim = EstimOpt.NLatent + EstimOpt.NVarA;
if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('draws \n');
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,drawDim);
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n');
    err_mtx = lhsnorm(zeros(drawDim*EstimOpt.NP,1),diag(ones(drawDim*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,drawDim]);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,drawDim);

    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx = icdf('Normal',err_mtx,0,1); %to be cut down later
    else % this is for very large number of draws * variables
        for i = 1:drawDim
            err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
        end
    end
end

fixedDrawCols = [EstimOpt.Dist(:)' == -1, false(1,EstimOpt.NLatent)];
err_mtx(:,fixedDrawCols) = 0;
err_sliced = err_mtx'; % NVarA + NLatent x NRep * NP
clear err_mtx drawDim fixedDrawCols;

if isfield(EstimOpt,'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_sliced;
end

% Robust optimization defaults. RealMin keeps backward compatibility:
%   0 = no numerical repairs;
%   1 = legacy realmin floors;
%   2 = soft repair mode for non-finite likelihood/Jacobian values;
%   3 = as 2 plus gradient clipping.
if ~isfield(EstimOpt,'RealMin') || isempty(EstimOpt.RealMin), EstimOpt.RealMin = 0; end
if ~isfield(EstimOpt,'ProbMin') || isempty(EstimOpt.ProbMin), EstimOpt.ProbMin = 1e-300; end
if ~isfield(EstimOpt,'MaxExp') || isempty(EstimOpt.MaxExp), EstimOpt.MaxExp = 50; end
if ~isfield(EstimOpt,'SigmaMin') || isempty(EstimOpt.SigmaMin), EstimOpt.SigmaMin = 1e-8; end
if ~isfield(EstimOpt,'MaxAbsB') || isempty(EstimOpt.MaxAbsB), EstimOpt.MaxAbsB = 1000; end
if ~isfield(EstimOpt,'MaxAbsGrad') || isempty(EstimOpt.MaxAbsGrad), EstimOpt.MaxAbsGrad = 1e12; end
if ~isfield(EstimOpt,'BadEvalPenalty') || isempty(EstimOpt.BadEvalPenalty), EstimOpt.BadEvalPenalty = 1e50; end
if ~isfield(EstimOpt,'StopOnExtremeB') || isempty(EstimOpt.StopOnExtremeB), EstimOpt.StopOnExtremeB = 1; end
if ~isfield(EstimOpt,'ReportOptimizationDiagnostics') || isempty(EstimOpt.ReportOptimizationDiagnostics), EstimOpt.ReportOptimizationDiagnostics = 1; end
if ~isfield(EstimOpt,'ProgressOutputFcn') || isempty(EstimOpt.ProgressOutputFcn), EstimOpt.ProgressOutputFcn = 0; end
if ~isfield(EstimOpt,'DebugOptimizationEval') || isempty(EstimOpt.DebugOptimizationEval), EstimOpt.DebugOptimizationEval = 0; end
if ~isfield(EstimOpt,'DebugEvalEvery') || isempty(EstimOpt.DebugEvalEvery), EstimOpt.DebugEvalEvery = 1; end

% Screening runs omit expensive Hessian, posterior scores and native inference tables.
if ~isfield(EstimOpt,'HybridFitOnly'), EstimOpt.HybridFitOnly = 0; end
assert(isscalar(EstimOpt.HybridFitOnly) && ismember(EstimOpt.HybridFitOnly,[0 1]),...
    'DCE:Hybrid:FitOnly','HybridFitOnly must be 0 or 1.');
% Active-coordinate optimization preserves nonzero fixed starting values.
if ~isfield(EstimOpt,'HybridOptimize'), EstimOpt.HybridOptimize = 0; end
assert(isscalar(EstimOpt.HybridOptimize) && ismember(EstimOpt.HybridOptimize,[0 1]),...
    'DCE:Hybrid:Optimizer','HybridOptimize must be 0 or 1.');
if ~isfield(EstimOpt,'HybridStartHessian'), EstimOpt.HybridStartHessian = []; end
assert(isempty(EstimOpt.HybridStartHessian) || EstimOpt.HybridOptimize == 1,...
    'DCE:Hybrid:Optimizer','HybridStartHessian requires HybridOptimize=1.');
assert(EstimOpt.HybridOptimize == 0 || EstimOpt.ConstVarActive == 0,...
    'DCE:Hybrid:Optimizer','Use ConstVarActive=0 and fminunc options with HybridOptimize=1; BActive fixes parameters exactly.');

%% Display Options

if ((isfield(EstimOpt, 'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

if EstimOpt.FullCov == 2 && EstimOpt.NumGrad == 0 && legacyHybrid && ...
        (any(EstimOpt.MissingAlt(:) == 1) || EstimOpt.NLatent > 1 || any(EstimOpt.MeaSpecMatrix > 0))
    EstimOpt.NumGrad = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - correlation of random parameters and LV not supported by analytical gradient with missing, more than 1 LV and not OLS measurement equations\n')
end
if any(EstimOpt.MeaSpecMatrix >= 3) && EstimOpt.NumGrad == 0 && any(any(INPUT.Xmea(:, EstimOpt.MeaSpecMatrix >=3) > 100))
    cprintf(rgb('DarkOrange'),'WARNING: it is recommended to switch to numerical gradient, as analytical can be not precise when Xmea take large values for NB \n')
end

if any(EstimOpt.Dist > 1) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - analytical gradient available for normally or lognormally distributed parameters only \n')
end
if EstimOpt.ScaleLV == 1 && EstimOpt.WTP_space > 0
    cprintf(rgb('DarkOrange'),'WARNING: LV in scale cannot be identified in WTP-space with log-normal cost parameter unless there are some further constraints in the model\n')
end
if (isfield(EstimOpt, 'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    OptimOpt.Hessian = 'off';
end
if EstimOpt.HessEstFix == 0 && ~EstimOpt.HybridFitOnly && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(hybrid_hessian_name(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
hasScores = ~(any(EstimOpt.Dist > 1) || (EstimOpt.FullCov == 2 && legacyHybrid && (EstimOpt.mCT == 1 || any(EstimOpt.MissingAlt(:) == 1) || EstimOpt.NLatent > 1 || any(EstimOpt.MeaSpecMatrix > 0)))); % analytical ones
if EstimOpt.HessEstFix == 5 && ~EstimOpt.HybridFitOnly && any(EstimOpt.Dist == 2)
    EstimOpt.HessEstFix = 3;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 5 to 3 - the likelihood with Dist = 2 has kinks. The numerical Hessian is usually not positive definite and gives no standard errors; EstimOpt.HessEstFix = 1 (BHHH) gives them \n')
end
useIS = isfield(EstimOpt,'ImportanceSampling') && ~isempty(EstimOpt.ImportanceSampling);
if useIS
    [useIS,EstimOpt] = importanceOptions(EstimOpt);
end
differences = 'central differences of analytical gradient'; % HessEstFix = 5
if ~hasScores
    differences = 'central differences of the log-likelihood (hessianFromValues)';
end
if ~isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied') && EstimOpt.ApproxHess == 0
    EstimOpt.ApproxHess = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.ApproxHess from 0 to 1 - the Hessian supplied to the optimizer is BHHH, analytical Hessian not available for HMXL \n')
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
        cprintf('Hessian: '); cprintf('*Black',['built-in, ' hybrid_hessian_name(OptimOpt) ', '])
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

%% Estimation

oldOutputFcn = [];
try
    oldOutputFcn = OptimOpt.OutputFcn;
catch
    oldOutputFcn = [];
end
if EstimOpt.StopOnExtremeB ~= 0 || EstimOpt.ProgressOutputFcn ~= 0
    OptimOpt.OutputFcn = @(x,optimValues,state) HMXL_outputfcn(x,optimValues,state,EstimOpt,oldOutputFcn);
end

if EstimOpt.HybridFitOnly, fprintf('Screening only: final Hessian and inference tables are omitted.\n'); end
LLfun = @(B) LL_hmxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if EstimOpt.ConstVarActive == 0 && any(held) % the function takes the parameters held at their starting values: with the built-in Hessian of the trust-region algorithm, made from differences of the gradient, fminunc would move them
    LLfree = LLfun;
    LLfun = @(B) LLfree(B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','HMXL',OptimOpt);
try
    if EstimOpt.HybridOptimize == 1
        if EstimOpt.HessEstFix == 0 && ~EstimOpt.HybridFitOnly
            [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = hybrid_optimize(LLfun,b0,OptimOpt,EstimOpt.BActive,EstimOpt.HybridStartHessian);
        else
            [Results.bhat,LL,Results.exitf,Results.output,Results.g] = hybrid_optimize(LLfun,b0,OptimOpt,EstimOpt.BActive,EstimOpt.HybridStartHessian);
        end
    elseif EstimOpt.ConstVarActive == 0
        if EstimOpt.HessEstFix == 0 && ~EstimOpt.HybridFitOnly
            [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
        else
            [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
        end
    elseif EstimOpt.ConstVarActive == 1 % equality constraints
        EstimOpt.CONS1 = diag(1-EstimOpt.BActive);
        EstimOpt.CONS1(sum(EstimOpt.CONS1,1) == 0,:) = [];
        EstimOpt.CONS2 = EstimOpt.CONS1*b0(:);
        if EstimOpt.HessEstFix == 0 && ~EstimOpt.HybridFitOnly
            [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
        else
            [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
        end
    end
catch ME
    if strcmp(ME.identifier,'HMXL:NonFiniteStart'), rethrow(ME); end
    if ~(isstruct(HMXL_OPT_STATE) && isfield(HMXL_OPT_STATE,'best_B') && ~isempty(HMXL_OPT_STATE.best_B))
        rethrow(ME); % no finite evaluation before the error: nothing was estimated, the starting values are not a result
    end
    Results.OptimizationError = ME;
    Results.exitf = -999;
    Results.output.message = ME.message;
    try
        Results.output.error_report = getReport(ME,'extended','hyperlinks','off');
    catch
        Results.output.error_report = ME.message;
    end
    fprintf(2,'WARNING: HMXL optimization stopped with an error:\n%s\n',Results.output.error_report);
    global HMXL_OPT_STATE
    if isstruct(HMXL_OPT_STATE) && isfield(HMXL_OPT_STATE,'best_B') && ~isempty(HMXL_OPT_STATE.best_B)
        Results.bhat = HMXL_OPT_STATE.best_B(:);
        LL = HMXL_OPT_STATE.best_LL;
        Results.g = HMXL_OPT_STATE.best_g;
        Results.OptimizationDiagnostics = HMXL_OPT_STATE;
        fprintf(2,'WARNING: Returning best finite parameter vector found before the error. Standard errors are not calculated for this partial result.\n');
    else
        Results.bhat = b0(:);
        LL = NaN;
        Results.g = NaN(size(b0(:)));
        Results.OptimizationDiagnostics = HMXL_OPT_STATE;
        fprintf(2,'WARNING: No finite evaluation was recorded; returning starting values only. Standard errors are not calculated.\n');
    end
    Results.LL = -LL;
    Results.b0_old = b0;
    Results.EstimOpt = EstimOpt;
    Results.OptimOpt = OptimOpt;
    Results.INPUT = INPUT;
    return
end

Results = trial_points('finish','HMXL',Results,LL);
if exist('HMXL_OPT_STATE','var') && isstruct(HMXL_OPT_STATE)
    Results.OptimizationDiagnostics = HMXL_OPT_STATE;
end

if Results.exitf == -1 && isfield(Results,'OptimizationDiagnostics') && isfield(Results.OptimizationDiagnostics,'best_B')
    cprintf(rgb('DarkOrange'),'WARNING: Optimization was stopped by OutputFcn. Returning the optimizer result; best finite evaluation is stored in Results.OptimizationDiagnostics.best_B.\n')
end

%% Output

Results.LL = -LL;
if EstimOpt.HybridFitOnly
    Results.b0_old = b0;
    Results.INPUT = INPUT;
    Results.EstimOpt = EstimOpt;
    Results.OptimOpt = OptimOpt;
    Results.InferenceStatus = 'Not computed: HybridFitOnly screening result';
    return
end
R2 = R2_hybrid(INPUT.YY,INPUT.XXa,INPUT.Xstr,[],INPUT.Xm,INPUT.Xs,INPUT.MissingInd,err_sliced,EstimOpt,Results.bhat,2);
% save tmp1
Results.b0_old = b0;
if EstimOpt.HessEstFix == 0 && (isempty(Results.hess) || any(~isfinite(Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1)),'all'))
    % The step with which fminunc differences is zero for a parameter that is exactly 0 (with HybridOptimize = 1: at its
    % starting value), one without effect on the likelihood that started there, such as the coefficient of a covariate that
    % is the same for all respondents: NaN. No Hessian at all if an output function of the user stopped the optimizer.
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
BActiveStart = EstimOpt.BActive;
if EstimOpt.HessEstFix == 1
    if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
        [~,Results.jacobian] = LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
    else
        f = LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    Results.jacobian = INPUT.W.*Results.jacobian;
elseif EstimOpt.HessEstFix == 2
    Results.jacobian = jacobianest(@(B) INPUT.W.*LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),Results.bhat,EstimOpt.BActive);

elseif EstimOpt.HessEstFix == 3
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for HMXL \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    LLscore = @(B) LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B);
    if hasScores
        Results.hess = hessianFromGradient(@(B) hybridGradient(LLscore,INPUT.W,B),Results.bhat,EstimOpt.BActive);
    else
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LLscore(B),1),Results.bhat,EstimOpt.BActive);
    end
end
if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian(:,EstimOpt.BActive == 1),INPUT.W);
    EstimOpt.BLimit = (all(Results.hess == 0,1));
    EstimOpt.BLimit = direcXpnd(EstimOpt.BLimit,EstimOpt.BActive);
    Results.hess = Results.hess(EstimOpt.BLimit(EstimOpt.BActive == 1) == 0,EstimOpt.BLimit(EstimOpt.BActive == 1) == 0);
    EstimOpt.BActive(EstimOpt.BLimit == 1) = 0;
else
    EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
    EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
    Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
end
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'HMXL',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'HMXL', ...
    @(B) LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end

% Simulator diagnostics: whether the reported optimum survives an equally valid
% assignment of the draw blocks to respondents. One gradient evaluation.
[Results.diagnostics.Simulator,SimDiagnosticsTail] = dceSimDiagnostics(Results,EstimOpt,INPUT.W,'HMXL', ...
    err_sliced,@(B,E) LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,E,EstimOpt,B), ...
    @() hybrid_drawESS('HMXL',{INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat}));
[Results.diagnostics.SEBound,rows] = dceSEBound(Results,EstimOpt,INPUT.W,'HMXL',INPUT.Xstr); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % smallest possible standard errors, SD/sqrt(N)
if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
        [~,Results.jacobian] = LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.LLdetailed = LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) INPUT.W.*LL_hmxl(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;
Results.std(imag(Results.std) ~= 0) = NaN;

Results = reportHMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_sliced,R2,differences,DiagnosticsTail,SimDiagnosticsTail);
if useIS
    EstimOpt.BActive = BActiveStart;
    Results.IS = importanceHMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_sliced);
end
end

function Results = reportHMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_sliced,R2,differences,DiagnosticsTail,SimDiagnosticsTail)
% Tables, fit statistics, the printed output and the results file of an estimated model.

% save tmp1

if EstimOpt.Scores ~= 0
%     INPUT.XXm = reshape(INPUT.Xm',[EstimOpt.NVarM,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
%     INPUT.XXm = reshape(INPUT.XXm(:,1,:),[EstimOpt.NVarM,EstimOpt.NP]);

    Results.Scores = BayesScoresHMXL(INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
end

if EstimOpt.FullCov == 0
    Results.DetailsA(:,1) = Results.bhat(1:EstimOpt.NVarA);
    Results.DetailsA(:,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
    Results.DetailsV(:,1) = abs(Results.bhat(EstimOpt.NVarA+1:2*EstimOpt.NVarA));
    Results.DetailsV(:,3:4) = [Results.std(EstimOpt.NVarA+1:2*EstimOpt.NVarA),pv(abs(Results.bhat(EstimOpt.NVarA+1:2*EstimOpt.NVarA)),Results.std(EstimOpt.NVarA+1:2*EstimOpt.NVarA))];

    if EstimOpt.NVarM > 0
        for i = 1:EstimOpt.NVarM
            Results.DetailsCM(1:EstimOpt.NVarA,4*i-3) = Results.bhat((i+1)*EstimOpt.NVarA+1:EstimOpt.NVarA*(2+i));
            Results.DetailsCM(1:EstimOpt.NVarA,4*i-1:4*i) = [Results.std((i+1)*EstimOpt.NVarA+1:EstimOpt.NVarA*(2+i)),pv(Results.bhat((i+1)*EstimOpt.NVarA+1:EstimOpt.NVarA*(2+i)),Results.std((i+1)*EstimOpt.NVarA+1:EstimOpt.NVarA*(2+i)))];
        end
    else
        Results.DetailsCM = [];
    end

    Results.DetailsL(:,1) = Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM));
    Results.DetailsL(:,3:4) = [Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)),pv(Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)),Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM)+1:EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)))];

    if EstimOpt.NVarS > 0
        Results.DetailsScale(:,1) = Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+EstimOpt.NVarS);
        Results.DetailsScale(:,3:4) = [Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+EstimOpt.NVarS),pv(Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+EstimOpt.NVarS), Results.std(EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+1:EstimOpt.NVarA*(2+EstimOpt.NVarM+EstimOpt.NLatent)+EstimOpt.NVarS))];
    else
        Results.DetailsScale = [];
    end

    Results.DetailsS(:,1) = Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)+EstimOpt.NVarS+1:(EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS);
    Results.DetailsS(:,3:4) = [Results.std(EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)+EstimOpt.NVarS+1:(EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS),pv(Results.bhat(EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)+EstimOpt.NVarS+1:(EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS),Results.std(EstimOpt.NVarA*(2+EstimOpt.NLatent+EstimOpt.NVarM)+EstimOpt.NVarS+1:(EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS))];

    Results.DetailsM(:,1) = Results.bhat((EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS+1:end);
    Results.DetailsM(:,3:4) = [Results.std((EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS+1:end),pv(Results.bhat((EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS+1:end),Results.std((EstimOpt.NVarA+EstimOpt.NVarStr)*EstimOpt.NLatent+(2+EstimOpt.NVarM)*EstimOpt.NVarA+EstimOpt.NVarS+1:end))];
elseif EstimOpt.FullCov == 1
    Results.DetailsA(:,1) = Results.bhat(1:EstimOpt.NVarA);
    Results.DetailsA(:,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
    Results.DetailsV = sdtri(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2),Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2,EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2),EstimOpt);
    Results.DetailsV = [Results.DetailsV(:,1),zeros(EstimOpt.NVarA,1),Results.DetailsV(:,2:3)];
    %   This is to calculate DetailsV with delta method - used for endogeneity study
    %     H = jacobianest(@(b) sdtriHe2(b, EstimOpt, -1), Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2)); % standard deviations
    %     covtmp = Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2,EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2);
    %     covtmp = covtmp(EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2), EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2));
    %     VarTmp = H*covtmp*H';
    %     Results.DetailsV = zeros(EstimOpt.NVarA,3);
    %     Results.DetailsV(EstimOpt.Dist ~= -1,:) = [sdtriHe2(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2),EstimOpt,-1) , sqrt(diag(VarTmp)), pv(sdtriHe2(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA+3)/2), EstimOpt, -1), sqrt(diag(VarTmp)))];
    %
    l = EstimOpt.NVarA*(EstimOpt.NVarA+3)/2;
    if EstimOpt.NVarM > 0
        for i = 1:EstimOpt.NVarM
            Results.DetailsCM(:,4*i-3) = Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA+3+2*(i-1))/2+1:EstimOpt.NVarA*(EstimOpt.NVarA+3+2*i)/2);
            Results.DetailsCM(:,4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(EstimOpt.NVarA+3+2*(i-1))/2+1:EstimOpt.NVarA*(EstimOpt.NVarA+3+2*i)/2),pv(Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA+3+2*(i-1))/2+1:EstimOpt.NVarA*(EstimOpt.NVarA+3+2*i)/2),Results.std(EstimOpt.NVarA*(EstimOpt.NVarA+3+2*(i-1))/2+1:EstimOpt.NVarA*(EstimOpt.NVarA+3+2*i)/2))];
        end
    else
        Results.DetailsCM = [];
    end
    l = l + EstimOpt.NVarM*EstimOpt.NVarA;

    Results.DetailsL(:,1) = Results.bhat(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent);
    Results.DetailsL(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent),pv(Results.bhat(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent),Results.std(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent))];
    l = l + EstimOpt.NVarA*EstimOpt.NLatent;

    if EstimOpt.NVarS > 0
        Results.DetailsScale(:,1) = Results.bhat(l+1:l+EstimOpt.NVarS);
        Results.DetailsScale(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarS),pv(Results.bhat(l+1:l+EstimOpt.NVarS),Results.std(l+1:l+EstimOpt.NVarS))];
    else
        Results.DetailsScale = [];
    end
    l = l + EstimOpt.NVarS;

    Results.DetailsS(:,1) = Results.bhat(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent);
    Results.DetailsS(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent),pv(Results.bhat(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent),Results.std(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent))];
    l = l + EstimOpt.NVarStr*EstimOpt.NLatent;

    Results.DetailsM(:,1) = Results.bhat(l+1:end);
    Results.DetailsM(:,3:4) = [Results.std(l+1:end),pv(Results.bhat(l+1:end),Results.std(l+1:end))];

    Results.chol = [Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),pv(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)),Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5)))];
    Results.DetailsVcov = tril(ones(EstimOpt.NVarA));
    choltmp = Results.chol(:,1);
    if sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5) > 0
        choltmp(EstimOpt.DiagIndex(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5)) = 1;
    end
    Results.DetailsVcov(Results.DetailsVcov == 1) = choltmp;
    if sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5) > 0
        choltmp = sqrt(sum(Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5,:).^2,2));
        Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5,:) = Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5,:)./choltmp(:,ones(1,EstimOpt.NVarA));
    end
    Results.DetailsVcov = Results.DetailsVcov*Results.DetailsVcov';
    Results.DetailsVcor = corrcov(Results.DetailsVcov);

elseif EstimOpt.FullCov == 2

    Results.DetailsA(:,1) = Results.bhat(1:EstimOpt.NVarA);
    Results.DetailsA(:,3:4) = [Results.std(1:EstimOpt.NVarA),pv(Results.bhat(1:EstimOpt.NVarA),Results.std(1:EstimOpt.NVarA))];
    %     VC = tril(ones(EstimOpt.NLatent+EstimOpt.NVarA));
    %     VC(EstimOpt.NVarA+1:end,:) = 0;
    %     VCtmp = tril(ones(size(VC)));
    %     VCtmp2 = diag(ones(EstimOpt.NLatent+EstimOpt.NVarA,1));
    %     VCtmp2(1:EstimOpt.NVarA, 1:EstimOpt.NVarA) = 0;
    %     VCtmp(VCtmp2 == 1) = 0;
    %     Indx = VC(VCtmp ==1);
    %     bhattmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
    %     bhattmp = bhattmp(Indx == 1);
    %     covtmp =  Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent,EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
    %     covtmp = covtmp(Indx == 1,Indx==1);
    %     BActivetmp = EstimOpt.BActive;
    %     EstimOpt.BActive = EstimOpt.BActive(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
    %     EstimOpt.BActive = EstimOpt.BActive(Indx == 1);
    %     EstimOpt.BActive = [ones(1,EstimOpt.NVarA), EstimOpt.BActive];
    %     Results.DetailsV = sdtri(bhattmp, covtmp,EstimOpt);
    %     EstimOpt.BActive = BActivetmp;
    l = EstimOpt.NVarA + sum(1:EstimOpt.NVarA+EstimOpt.NLatent) - EstimOpt.NLatent;

    if EstimOpt.NVarM > 0
        for i = 1:EstimOpt.NVarM
            Results.DetailsCM(:,4*i-3) = Results.bhat(l+1+(i-1)*EstimOpt.NVarA:l+EstimOpt.NVarA*i);
            Results.DetailsCM(:,4*i-1:4*i) = [Results.std(l+1+(i-1)*EstimOpt.NVarA:l+EstimOpt.NVarA*i),pv(Results.bhat(l+1+(i-1)*EstimOpt.NVarA:l+EstimOpt.NVarA*i),Results.std(l+1+(i-1)*EstimOpt.NVarA:l+EstimOpt.NVarA*i))];
        end
    else
        Results.DetailsCM = [];
    end
    l = l + EstimOpt.NVarA*EstimOpt.NVarM;

    Results.DetailsL(:,1) = Results.bhat(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent);
    Results.DetailsL(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent),pv(Results.bhat(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent),Results.std(l+1:l+EstimOpt.NVarA*EstimOpt.NLatent))];
    l = l + EstimOpt.NVarA*EstimOpt.NLatent;

    if EstimOpt.NVarS > 0
        Results.DetailsScale(:,1) = Results.bhat(l+1:l+EstimOpt.NVarS);
        Results.DetailsScale(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarS),pv(Results.bhat(l+1:l+EstimOpt.NVarS),Results.std(l+1:l+EstimOpt.NVarS))];
    else
        Results.DetailsScale = [];
    end
    l = l + EstimOpt.NVarS;

    Results.DetailsS(:,1) = Results.bhat(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent);
    Results.DetailsS(:,3:4) = [Results.std(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent),pv(Results.bhat(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent),Results.std(l+1:l+EstimOpt.NVarStr*EstimOpt.NLatent))];
    l = l + EstimOpt.NVarStr*EstimOpt.NLatent;
    Results.DetailsM(:,1) = Results.bhat(l+1:end);
    Results.DetailsM(:,3:4) = [Results.std(l+1:end),pv(Results.bhat(l+1:end),Results.std(l+1:end))];

    if any(EstimOpt.Dist == -1)
        VC = tril(ones(EstimOpt.NLatent+EstimOpt.NVarA));
        VC(EstimOpt.Dist == -1,:) = 0;
        VC(:,EstimOpt.Dist == -1) = 0;
        VCtmp = tril(ones(size(VC)));
        VCtmp2 = diag(ones(EstimOpt.NLatent+EstimOpt.NVarA,1));
        VCtmp2(1:EstimOpt.NVarA,1:EstimOpt.NVarA) = 0;
        VCtmp(VCtmp2 == 1) = 0;
        Indx = VC(VCtmp == 1);
        bhattmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
        bhattmp = bhattmp(Indx == 1);
        covtmp =  Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent,EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
        covtmp = covtmp(Indx == 1,Indx==1);

        % Using delta method instead simulation
        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,0),bhattmp); % Covariance
        VarTmp = H*covtmp*H';
        Results.DetailsCOV = [sdtriHe2(bhattmp,EstimOpt,0),zeros(size(VarTmp,1),1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,0),sqrt(diag(VarTmp)))];
        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,1),bhattmp); % Correlation
        VarTmp = H*covtmp*H';
        Results.DetailsCORR = [sdtriHe2(bhattmp,EstimOpt,1),zeros(size(VarTmp,1),1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,1),sqrt(diag(VarTmp)))];

        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,2),bhattmp); % standard deviations
        VarTmp = H*covtmp*H';
        Results.DetailsV = zeros(EstimOpt.NVarA,4);
        Results.DetailsV(EstimOpt.Dist ~= -1,:) = [sdtriHe2(bhattmp,EstimOpt,2),zeros(size(VarTmp,1),1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,2),sqrt(diag(VarTmp)))];
    else
        bhattmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
        covtmp = Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent,EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent);
        % Using delta method instead simulation
        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,0),bhattmp); % Covariance
        VarTmp = H*covtmp*H';
%         save tmp1
        Results.DetailsCOV = [sdtriHe2(bhattmp,EstimOpt,0),zeros(size(VarTmp,1),1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,0),sqrt(diag(VarTmp)))];
        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,1),bhattmp); % Correlation
        VarTmp = H*covtmp*H';
        Results.DetailsCORR = [sdtriHe2(bhattmp,EstimOpt,1),zeros(size(VarTmp,1),1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,1),sqrt(diag(VarTmp)))];
        %[Results.DetailsCOV, Results.DetailsCORR] = sdtriHe(Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent), Results.ihess(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent,EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA+EstimOpt.NLatent)-EstimOpt.NLatent),EstimOpt);

        H = jacobianest(@(b) sdtriHe2(b,EstimOpt,2),bhattmp); % standard deviations
        VarTmp = H*covtmp*H';
        Results.DetailsV = [sdtriHe2(bhattmp,EstimOpt,2),zeros(EstimOpt.NVarA,1),sqrt(diag(VarTmp)),pv(sdtriHe2(bhattmp,EstimOpt,2),sqrt(diag(VarTmp)))];


    end

    % Cholesky of [tastes; LVs]: column-major lower triangle without the LV diagonal (fixed at 1).
    % Taste rows of a lower-triangular factor involve only taste columns, so the taste covariance is
    % the leading NVarA x NVarA block (the FullCov=1 index range does not apply here).
    nChol = sum(1:EstimOpt.NVarA+EstimOpt.NLatent) - EstimOpt.NLatent;
    iChol = EstimOpt.NVarA+1:EstimOpt.NVarA+nChol;
    Results.chol = [Results.bhat(iChol),Results.std(iChol),pv(Results.bhat(iChol),Results.std(iChol))];
    DChol = EstimOpt.NVarA + EstimOpt.NLatent;
    VCmask = tril(true(DChol));
    VCmask(sub2ind([DChol,DChol],EstimOpt.NVarA+(1:EstimOpt.NLatent),EstimOpt.NVarA+(1:EstimOpt.NLatent))) = false;
    Lchol = zeros(DChol);
    Lchol(VCmask) = Results.chol(:,1);
    Results.DetailsVcov = Lchol(1:EstimOpt.NVarA,1:EstimOpt.NVarA);
    if sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5) > 0
        iNorm = find(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5);
        Results.DetailsVcov(sub2ind([EstimOpt.NVarA,EstimOpt.NVarA],iNorm,iNorm)) = 1;
        choltmp = sqrt(sum(Results.DetailsVcov(iNorm,:).^2,2));
        Results.DetailsVcov(iNorm,:) = Results.DetailsVcov(iNorm,:)./choltmp(:,ones(1,EstimOpt.NVarA));
    end
    Results.DetailsVcov = Results.DetailsVcov*Results.DetailsVcov';
    Results.DetailsVcor = corrcov(Results.DetailsVcov);

end

Results.R = [Results.DetailsA;Results.DetailsV;reshape(permute(reshape(Results.DetailsCM,[EstimOpt.NVarA,4,EstimOpt.NVarM]),[1,3,2]),[EstimOpt.NVarA.*EstimOpt.NVarM,4]);Results.DetailsL;Results.DetailsS;Results.DetailsM];
if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    Results.LL0 = Results.MIMIC0.LL + Results_old.MNL0.LL;
else
    Results.LL0 = NaN; % no constants-only MNL in Results_old (DataCleanDCE returns it): the estimates are kept, the fit statistics are left out below
end
EstimOpt.params = length(Results.bhat);
if isfield(EstimOpt,'BActive')
    EstimOpt.params = EstimOpt.params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1); % parameters without curvature were estimated: they count, as in MXL
end

Results.stats = [Results.LL;Results.LL0;1 - Results.LL/Results.LL0;R2;((2*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;

Head = cell(1,2);

if EstimOpt.FullCov == 0
    Head(1,1) = {'HMXL_d'};
else
    Head(1,1) = {'HMXL'};
end
if isfield(Results,'NDraws'), Head{1,1} = [Head{1,1} ' IS']; end

if EstimOpt.WTP_space > 0
    Head(1,2) = {'in WTP-space'};
else
    Head(1,2) = {'in preference-space'};
end

Template1 = {'DetailsA','DetailsV','DetailsL'};
Template2 = {'DetailsA','DetailsV'};
Template2{2,1} = 'DetailsL';
Names.DetailsA = EstimOpt.NamesA;
Heads.DetailsA = {'Means';'tc'};
Heads.DetailsV = {'Standard Deviations';'lb'};
Heads.DetailsL(:,2) = [EstimOpt.NamesLV;{'lb'}];
Heads.DetailsL(1:2,1) = {'Interactions of means with LV';'lc'};
ST = [];

Results.DetailsL_tmp = [];
for i = 1:EstimOpt.NLatent
   Results.DetailsL_tmp = horzcat(Results.DetailsL_tmp,Results.DetailsL(EstimOpt.NVarA*(i-1)+1:EstimOpt.NVarA*i,:));
end
Results.DetailsL = Results.DetailsL_tmp;

if EstimOpt.NVarM > 0
    Template1 = [Template1,'DetailsCM'];
    Temp2 = cell(1,size(Template2,2));
    Temp2(1,1) = {'DetailsCM'};
    Template2 = [Template2; Temp2];
    Heads.DetailsCM(:,2) = [EstimOpt.NamesM;{'lb'}];
    Heads.DetailsCM(1:2,1) = {'Interactions of means';'lc'};
end

if EstimOpt.NVarS >0
    Temp1 = cell(1,size(Template1,2));
    Temp1(1,1) = {'DetailsScale'};
    Template1 = [Template1; Temp1];
    Temp2 = cell(1,size(Template2,2));
    Temp2(1,1) = {'DetailsScale'};
    Template2 = [Template2; Temp2];
    Names.DetailsScale = EstimOpt.NamesS;
    Heads.DetailsScale = {'Covariates of Scale';'tb'};
    ST = {'DetailsScale'};
end

if EstimOpt.NVarStr > 0
    for i = 1: EstimOpt.NLatent
        Results.SE(1:EstimOpt.NVarStr,4*i-3:4*i) = Results.DetailsS((i-1)*EstimOpt.NVarStr+1:i*EstimOpt.NVarStr,:);
        Heads.SE(1:2,1) = {'Structural equations';'lc'};
        Heads.SE(i,2) = EstimOpt.NamesLV(i);
    end
    Heads.SE(EstimOpt.NLatent+1,2) = {'lb'};
    %Results.R_out(EstimOpt.NVarA+7+(2 + EstimOpt.NVarS)*(EstimOpt.NVarS>0):EstimOpt.NVarA+6+EstimOpt.NVarStr+(2 + EstimOpt.NVarS)*(EstimOpt.NVarS>0),2 + 3*(i-1):1+3*i) = num2cell(Results.DetailsS((i-1)*EstimOpt.NVarStr+1:i*EstimOpt.NVarStr,:));
end

if isfield(Results,'SE')
    Temp1 = cell(1, size(Template1,2));
    Temp1(1,1) = {'SE'};
    Template1 = [Template1;Temp1];
    Temp2 = cell(1, size(Template2,2));
    Temp2(1,1) = {'SE'};
    Template2 = [Template2;Temp2];
    Names.SE = EstimOpt.NamesStr;
    ST = [ST, {'SE'}];
end
%l = EstimOpt.NVarA+3+(2 + EstimOpt.NVarS)*(EstimOpt.NVarS>0); % this is for indexing in R_out
k = 0;
if any(EstimOpt.MeaSpecMatrix == 2)
    Results.DetailsOP = [];
end

for i = 1:size(INPUT.Xmea,2)
    model = model_name(EstimOpt.MeaSpecMatrix(i));
    Heads.(strcat('Xmea',num2str(i)))(1:2,1) = [{['Measurement equation for:',' ',char(EstimOpt.NamesMea(i)),' (',model,')']};'lb'];

    if EstimOpt.MeaSpecMatrix(i) == 2
        l = k + EstimOpt.CutMatrix(i) - length(unique(INPUT.Xmea(EstimOpt.MissingIndMea(:,i) == 0,i))) + 1;
        ncut = k+EstimOpt.CutMatrix(i)-l;
        idx = l+(1:ncut);
        globalIdx = numel(Results.bhat)-size(Results.DetailsM,1)+idx;
        cutoffMaxExp = 50;
        if isfield(EstimOpt,'MaxExp') && ~isempty(EstimOpt.MaxExp), cutoffMaxExp = EstimOpt.MaxExp; end
        [threshold,cutoffSE,cutoffP] = hybrid_cutoffs(Results.DetailsM(idx,1),Results.ihess(globalIdx,globalIdx),cutoffMaxExp);
        Results.DetailsM(idx(2:end),1) = threshold(2:end);
        Results.DetailsM(idx(2:end),3:4) = [cutoffSE(2:end),cutoffP(2:end)];
        Results.DetailsOP = vertcat(Results.DetailsOP,Results.DetailsM(idx,:)); % the cutoffs as in the table
    end

    if EstimOpt.MeaSpecMatrix(i) == 5 || EstimOpt.MeaSpecMatrix(i) == 6
        part2 = strcat('Xmea2',num2str(i)); % the count part of indicator i
        if str2double(part2(5:end)) <= size(INPUT.Xmea,2), part2 = strcat('Xmea2_',num2str(i)); end % Xmea21 is the block of indicator 21 if there are so many
        Heads.(strcat('Xmea',num2str(i)))(1:2,2) = [{'Probability of Non-participation (logit)'};{'lb'}];
        Results.(strcat('Xmea',num2str(i)))(:,1:4) = Results.DetailsM(k+1:k+floor(EstimOpt.CutMatrix(i)/2),:);
        Results.(part2)(:,1:4) = Results.DetailsM(k+floor(EstimOpt.CutMatrix(i)/2)+1:k+EstimOpt.CutMatrix(i),:);
        Names.(strcat('Xmea',num2str(i))) = EstimOpt.NamesMea_tmp(k+1:k+floor(EstimOpt.CutMatrix(i)/2));
        Names.(part2) = EstimOpt.NamesMea_tmp(k+floor(EstimOpt.CutMatrix(i)/2)+1:k+EstimOpt.CutMatrix(i));
        if EstimOpt.MeaSpecMatrix(i) == 5
        	Heads.(part2) = [{'Poisson model'};{'lb'}];
        else %if EstimOpt.MeaSpecMatrix(i) == 6
            Heads.(part2) = [{'Negative binomial model'};{'lb'}];
        end
        Temp1 = cell(2, size(Template1,2));
        Temp1(1,1) = {strcat('Xmea',num2str(i))};
        Temp1(2,1) = {part2};
        Template1 = [Template1;Temp1]; %#ok<AGROW>
        Temp2 = cell(2, size(Template2,2));
        Temp2(1,1) = {strcat('Xmea',num2str(i))};
        Temp2(2,1) = {part2};
        Template2 = [Template2;Temp2]; %#ok<AGROW>
        ST = [ST,{strcat('Xmea',num2str(i))},{part2}]; %#ok<AGROW>
    else
        Results.(strcat('Xmea',num2str(i)))(1:EstimOpt.CutMatrix(i),1:4) = Results.DetailsM(k+1:k+EstimOpt.CutMatrix(i),:);
        Names.(strcat('Xmea',num2str(i))) = EstimOpt.NamesMea_tmp(k+1:k+EstimOpt.CutMatrix(i));
        Temp1 = cell(1, size(Template1,2));
        Temp1(1,1) = {strcat('Xmea',num2str(i))};
        Template1 = [Template1; Temp1]; %#ok<AGROW>
        Temp2 = cell(1, size(Template2,2));
        Temp2(1,1) = {strcat('Xmea',num2str(i))};
        Template2 = [Template2;Temp2]; %#ok<AGROW>
        ST = [ST,{strcat('Xmea',num2str(i))}]; %#ok<AGROW>
    end
    k = k + EstimOpt.CutMatrix(i);
end


%% Tworzenie stopki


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
importance = isfield(Results,'NDraws'); % the second stage, importanceHMXL
if importance, Tail{13,2} = [Tail{13,2} ' with importance sampling']; end

switch EstimOpt.Draws*~importance
    case 0
        Tail(14,2) = {sprintf('%d or more for each respondent, scrambled Sobol nets with random shifts',Results.NRep)};
    case 1
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','pseudo-random draws']};
    case 2
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Latin Hypercube Sampling draws']};
    case  3
        Tail(14,2) = {[num2str(EstimOpt.NRep),' ','Halton draws (skip = ',num2str(EstimOpt.HaltonSkip), '; leap = ',num2str(EstimOpt.HaltonLeap),')']};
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

% outHessian = [];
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
        outHessian = ['built-in, ',hybrid_hessian_name(OptimOpt),', '];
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

%% Tworzenie ResultsOut, drukowanie na ekran i do pliku .xlsx

if EstimOpt.Display ~= 0
    Results.Dist = EstimOpt.Dist;
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt, Results, Head, Tail, Names, Template1, Template2, Heads, ST);
    else % older Tools
        Results.R_out = genOutput(EstimOpt, Results, Head, Tail, Names, Template1, Template2, Heads, ST);
    end
end

end

function [use,EstimOpt] = importanceOptions(EstimOpt)
% Options of importance sampling, checked before the first estimation.
mode = EstimOpt.ImportanceSampling;
if ischar(mode) || isstring(mode)
    if ~strcmpi(mode,'adaptive')
        error('HMXL:ISSpecification','EstimOpt.ImportanceSampling = ''%s'' is not available in HMXL. Set it to 1 (or ''adaptive'').',char(mode))
    end
    use = true;
else
    validateattributes(mode,{'numeric','logical'},{'scalar','binary'},'HMXL','ImportanceSampling');
    use = logical(mode);
end
if ~use, return, end
if any(~ismember(EstimOpt.Dist,[-1 0 1])) || EstimOpt.FullCov == 2 || EstimOpt.HybridFitOnly || (isfield(EstimOpt,'HybridBlockSize') && isequal(EstimOpt.HybridBlockSize,0)) || ...
        (EstimOpt.WTP_space > 0 && any(~ismember(EstimOpt.WTP_matrix,EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA)))
    error('HMXL:ISSpecification',['EstimOpt.ImportanceSampling = 1 needs constant, normal or lognormal coefficients (EstimOpt.Dist -1, 0 or 1) that are not ', ...
        'correlated with the latent variables (EstimOpt.FullCov 0 or 1), and does not work with EstimOpt.HybridFitOnly = 1 or EstimOpt.HybridBlockSize = 0.'])
end
if ~isfield(EstimOpt,'ISNRep') || isempty(EstimOpt.ISNRep), EstimOpt.ISNRep = 4*ceil(EstimOpt.NRep/4); end
validateattributes(EstimOpt.ISNRep,{'numeric'},{'real','scalar','finite','integer','>=',64},'HMXL','ISNRep');
if mod(EstimOpt.ISNRep,4) ~= 0, error('HMXL:ISSpecification','EstimOpt.ISNRep must be a multiple of 4; it is %d.',EstimOpt.ISNRep), end
if ~isfield(EstimOpt,'ISNRepMax') || isempty(EstimOpt.ISNRepMax), EstimOpt.ISNRepMax = 8*EstimOpt.ISNRep; end
validateattributes(EstimOpt.ISNRepMax,{'numeric'},{'real','scalar','finite','>=',double(EstimOpt.ISNRep)},'HMXL','ISNRepMax');
if ~isfield(EstimOpt,'ISSeed') || isempty(EstimOpt.ISSeed), EstimOpt.ISSeed = 1234; end
validateattributes(EstimOpt.ISSeed,{'numeric'},{'real','scalar','integer','>=',0,'<=',2^32-1},'HMXL','ISSeed');
EstimOpt.ISNRep = double(EstimOpt.ISNRep); EstimOpt.ISNRepMax = double(EstimOpt.ISNRepMax); EstimOpt.ISSeed = double(EstimOpt.ISSeed);
end

function IS = importanceHMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_sliced)
% The model estimated again with importance-sampled draws (Hybrid/hybrid_importance.m), with a table and a results file of its own.
tic
if EstimOpt.Display ~= 0
    disp(' '); disp('Estimating HMXL again with draws made for each respondent (importance sampling) ...');
end
try
    fit = hybrid_importance({INPUT.YY,INPUT.XXa,INPUT.Xm,INPUT.Xs,INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat},INPUT.W, ...
        struct('NRep',EstimOpt.ISNRep,'MaxDraws',EstimOpt.ISNRepMax,'Seed',EstimOpt.ISSeed,'Display',EstimOpt.Display));
catch ME
    if ~strcmp(ME.identifier,'HMXL:ISFit'), rethrow(ME); end
    IS = struct('success',false,'message',ME.message);
    warning('HMXL:ISFit','The estimation with importance sampling failed: %s The results with ordinary draws are available.',ME.message);
    return
end
IS = struct('success',true,'bhat',fit.bhat,'R',[],'R_out',{{}},'stats',[],'MIMIC0',Results.MIMIC0,'LL',fit.LL,'LLdetailed',fit.LLdetailed,'exitf',fit.exitf, ...
    'g',fit.g,'jacobian',fit.jacobian,'hess',fit.hess,'Flat',fit.Flat,'NRep',fit.NRep,'Seed',fit.Seed,'NDraws',fit.NDraws,'ESS',fit.ESS,'Rounds',fit.Rounds,'HessianSets',fit.HessianSets,'Settled',fit.Settled,'LLnew',fit.LLnew, ...
    'SimulationSE',fit.SimulationSE,'SimulationErrorSE',fit.SimulationErrorSE,'SimulationBias',fit.SimulationBias,'EstimationSeconds',fit.EstimationSeconds,'b0_old',Results.bhat);

EstimOpt.HessEstFix = 5; EstimOpt.NumGrad = 0;
EstimOpt.BLimit = (diag(IS.hess)' == 0 & EstimOpt.BActive == 1);
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
free = EstimOpt.BActive(:) == 1;
IS.hess = IS.hess(free,free);
T = fit.Basis(free,:); % the identity matrix, but for correlated coefficients with a flat direction (hybrid_flat_directions.m)
[inverse,IS.HessDiagnostics] = hessianInverse(T'*IS.hess*T,'HMXL IS',true);
IS.ihess = direcXpnd(direcXpnd(T*inverse*T',EstimOpt.BActive)',EstimOpt.BActive);
seen = IS; options = EstimOpt; flat = any(abs(fit.Flat) > sqrt(diag(IS.ihess)),2); % elements of the covariance factor that a turn of one radian moves by more than their standard error
if ~isempty(fit.Flat) % the checks look at the other directions
    seen.hess = T'*IS.hess*T; seen.ihess = inverse; seen.jacobian = IS.jacobian(:,free)*T; seen.g = T'*IS.g(free);
    options.BActive = ones(1,size(T,2)); options.BLimit = [];
end
[IS.diagnostics,DiagnosticsTail] = dceHessDiagnostics(seen,options,INPUT.W,'HMXL IS',[],EstimOpt.RobustStd == 1);
if ~isempty(fit.Flat)
    IS.diagnostics.NFree = nnz(free)+nnz(EstimOpt.BLimit);
    IS.diagnostics.NNonFiniteSE = min(IS.diagnostics.NFree,IS.diagnostics.NNonFiniteSE+nnz(flat)+nnz(EstimOpt.BLimit));
    DiagnosticsTail{strcmp(DiagnosticsTail(:,1),'Parameters without SE'),2} = sprintf('%d',IS.diagnostics.NNonFiniteSE);
end
if isfield(IS.diagnostics,'Identified') && isequal(IS.diagnostics.Identified,false)
    IS.ihess(:) = NaN; IS.HessDiagnostics.ValidInference = false; % as in the first estimation
end
IS.diagnostics.Simulator = struct('label','HMXL IS','NDraws',mean(IS.NDraws),'MedianESS',median(IS.ESS),'MinESS',min(IS.ESS), ...
    'MaxSimulationSE',fit.SimulationError.Largest,'MedianSimulationSE',fit.SimulationError.Median,'MaxSimulationErrorSE',fit.SimulationError.LargestSE,'MaxSimulationBias',max(abs(IS.SimulationBias./sqrt(diag(IS.ihess)))));
S = IS.diagnostics.Simulator;
text = 'not available, because the Hessian is not positive definite';
if isfinite(S.MaxSimulationSE), text = sprintf('of the estimates: median %.2f SE, max %.2f SE; of the SE: max %s',S.MedianSimulationSE,S.MaxSimulationSE,percent(S.MaxSimulationErrorSE)); end
SimDiagnosticsTail = {'Importance sampling',sprintf('%d to %d draws per respondent, mean %.0f (seed %u, %d rounds, Hessian from %d sets of draws)',min(IS.NDraws),max(IS.NDraws),mean(IS.NDraws),IS.Seed,numel(IS.Rounds),IS.HessianSets); ...
    'Effective draws',sprintf('median %.0f, min %.0f',S.MedianESS,S.MinESS); 'Simulation error',text; 'LL with other draws',sprintf('%.4f',IS.LLnew)};
if any(flat)
    [row,column] = find(tril(true(EstimOpt.NVarA))); pairs = [row,column]; pairs = pairs(flat(EstimOpt.NVarA+(1:numel(row))),:);
    SimDiagnosticsTail(end+1,:) = {'Not determined',['correlation of ',strjoin(strtrim(cellstr(EstimOpt.NamesA(unique(pairs(:))))),', '),' (elements ', ...
        strjoin(compose('%d,%d',pairs),' and '),' of the covariance factor are kept, without standard errors)']};
end
if any(fit.Vanishing), SimDiagnosticsTail(end+1,:) = {'Random part at zero',[strjoin(strtrim(cellstr(EstimOpt.NamesA(fit.Vanishing))),', '),' (not told from zero by the data; kept, without a standard error)']}; end
[IS.diagnostics.SEBound,rows] = dceSEBound(IS,EstimOpt,INPUT.W,'HMXL IS',INPUT.Xstr); SimDiagnosticsTail = [SimDiagnosticsTail;rows];
if S.MaxSimulationSE > .3 || S.MaxSimulationErrorSE > .3
    warning('HMXL:ISDrawSensitivity','HMXL IS: the simulation error is up to %.2f SE in the estimates and up to %s in the standard errors. Use more draws (EstimOpt.ISNRep, ISNRepMax).', ...
        S.MaxSimulationSE,percent(S.MaxSimulationErrorSE));
end
if ~IS.Settled
    field = 'HMXL'; if EstimOpt.FullCov == 0, field = 'HMXL_d'; end
    warning('HMXL:ISNotSettled',['HMXL IS: these estimates are not final. They still moved by up to %.2f SE when new draws were made for them in the last round, ', ...
        'and with other draws their log-likelihood is %.2f instead of %.2f. Start again from them (Results.%s.b0 = Results.%s.IS.bhat) or use more draws ', ...
        '(EstimOpt.ISNRep, ISNRepMax).'],IS.Rounds(end).Step,IS.LLnew,IS.LL,field,field);
end
if EstimOpt.RobustStd == 1, IS.ihess = IS.ihess*(IS.jacobian'*IS.jacobian)*IS.ihess; end
IS.std = sqrt(diag(IS.ihess));
IS.std(~free | flat | imag(IS.std) ~= 0) = NaN;

R2 = R2_hybrid(INPUT.YY,INPUT.XXa,INPUT.Xstr,[],INPUT.Xm,INPUT.Xs,INPUT.MissingInd,err_sliced,EstimOpt,IS.bhat,2);
names = {'HMXL_d_IS','HMXL_IS'}; EstimOpt.OutputModelName = names{1+(EstimOpt.FullCov > 0)};
if isfield(EstimOpt,'OutputFilePrefix') && ~isempty(EstimOpt.OutputFilePrefix), EstimOpt.OutputFilePrefix = ['IS_',char(string(EstimOpt.OutputFilePrefix))]; end
IS = reportHMXL(IS,Results_old,EstimOpt,OptimOpt,INPUT,err_sliced,R2,'central differences of the analytical gradient',DiagnosticsTail,SimDiagnosticsTail);
IS = rmfield(IS,'INPUT'); % the same as Results.INPUT
end

function text = percent(x)
if x <= 1, text = sprintf('%.0f%%',100*x); else, text = 'more than 100%'; end
end

function b = lognormalInHMXL(HMNL,EstimOpt,Xm)
% Parameters of HMNL as starting values: coefficients lognormal in HMXL but not in HMNL are converted.
b = HMNL.bhat(:);
if isfield(HMNL,'EstimOpt') && isfield(HMNL.EstimOpt,'Dist') && numel(b) >= EstimOpt.NVarA*(1+EstimOpt.NVarM+EstimOpt.NLatent)
    idx = EstimOpt.NVarA*(0:EstimOpt.NVarM+EstimOpt.NLatent)+find(EstimOpt.Dist(:) == 1 & HMNL.EstimOpt.Dist(:) ~= 1);
    if ndims(Xm) == 3, Xm = reshape(permute(Xm,[2 1 3]),EstimOpt.NVarM,[]); end % NVarM x observations
    b(idx) = hybrid_lognormal_start(reshape(b(idx),size(idx)),Xm');
end
end

function g = hybridGradient(fun,W,b)
[~,j] = fun(b);
g = sum(j.*W,1)';
end

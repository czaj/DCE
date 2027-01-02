function Results = MIMIC(INPUT,Results_old,EstimOpt,OptimOpt)
% MIMIC creates Multiple Indicators Multiple Causes Model.
%
% Syntax:   MIMIC(INPUT,EstimOpt,OptimOpt)
%           MIMIC(INPUT,Results_old,EstimOpt,OptimOpt)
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
% The user should define variables to structural and measurement equations by setting them in INPUT.Xstr and INPUT.Xmea accordingly.
% •	MeaMatrix – matrix of measurement equations, by default model is assuming that every latent variable is in every measurement equation
% •	MeaSpecMatrix = 0; type of each indicator: 0 - OLS, 1 - MNL, 2 - ordered probit, 3 - Poisson, 4 - negative binomial, 5 - ZIP, 6 - ZINB
% •	NLatent = 1; number of latent variables
% •	IndicatorReliability = []; latent variables with one indicator: the assumed share of the variance of the answer that is the latent variable, which sets the loading.
%     []: 0.5 (a loading of 1 for an ordered indicator), only where no data can tell the loading; 0 = the loading is estimated all the same ("How many indicators" in Hybrid/README.md)
% Further options (StrMatrix, StrNorm, MeaExpNorm, MeaExpMatrix, CountCut, names ...), the order of the
% parameters in bhat, b0 and BActive, and how to read the tables (Sigma and Theta are logarithms): Hybrid/README.md
%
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
% Parameters options:
% •	BActive = vector of 1; set an entry to 0 to fix that parameter at its starting value
% •	ConstVarActive = 0; set to 1 before DataCleanDCE to hold the parameters with BActive = 0 through constrained optimization (fmincon)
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
% o	3 - use numerical Hessian,
% o	4 - use analytical Hessian (not available for MIMIC: changed to 3),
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
% o	5 - Sobol (SobolLayout becomes 'global' when the starting values have no latent variable: with the same draws for all respondents the model could not leave them),
% o	6 - Sobol MAO scrambled
% o	7 - modified Latin hypercube (MLHS)
% •	NRep = 1024; Sobol default (1000 for other rules); specify no. of draws for numerical simulation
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
%
% Example:
%    Results.MIMIC = MIMIC(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#


% save tmp_MIMIC
% return


tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];


%% Check data and inputs


if exist('dceSEBound','file') ~= 2 % needed after the estimation
    error('DCE:ToolsVersion','MIMIC needs a newer version of the Tools library: update it together with DCE (https://github.com/czaj/Tools).')
end
if nargin < 3 % check no. of inputs
	error('Too few input arguments for MIMIC(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % MIMIC(INPUT,EstimOpt,OptimOpt)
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

if ~isfield(INPUT,'MissingInd') || isempty(INPUT.MissingInd)
    INPUT.MissingInd = zeros(size(INPUT.Y));
end
if ~isfield(INPUT,'W') || isempty(INPUT.W)
    INPUT.W = ones(EstimOpt.NP,1);
elseif numel(INPUT.W) ~= EstimOpt.NP
    INPUT.W = INPUT.W(:);
    INPUT.W = INPUT.W(1:EstimOpt.NAlt*EstimOpt.NCT:end);
end
if ~isfield(EstimOpt,'MissingAlt') || isempty(EstimOpt.MissingAlt)
    EstimOpt.MissingAlt = zeros(EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP);
end
if ~isfield(EstimOpt,'NVarA')
    if isfield(INPUT,'Xa') && ~isempty(INPUT.Xa)
        EstimOpt.NVarA = size(INPUT.Xa,2);
    else
        EstimOpt.NVarA = 0;
        INPUT.Xa = zeros(size(INPUT.Y,1),0);
    end
end

if isfield(EstimOpt,'NLatent') == 0
	EstimOpt.NLatent = 1;
	disp(['Assuming ',num2str(EstimOpt.NLatent)',' NLatent Variable(s)']);
end

if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','MIMIC with '); cprintf('Black',num2str(EstimOpt.NLatent)); cprintf('Black',' Latent Variable(s) ...\n');
else
    disp(num2str(EstimOpt.NLatent,'Estimating MIMIC with %1.0f Latent Variable(s)'))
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
end

if isfield(INPUT,'Xmea_exp') == 0 || numel(INPUT.Xmea_exp) == 0 % additional covariates for explaining Measurement equations
	INPUT.Xmea_exp = [];
    EstimOpt.MeaExpMatrix = zeros(1,size(INPUT.Xmea,2));
else
    if isfield(EstimOpt,'MeaExpMatrix') == 0
        EstimOpt.MeaExpMatrix = ones(1,size(INPUT.Xmea,2));
        cprintf(rgb('DarkOrange'),'WARNING: MeaExpMatrix not defined - assuming that every measurement equation is explained with additional covariates \n')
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
        error('Measurement equations erroneously defined (some Latent Variables without measurement equations in the MeaMatrix)')
    elseif any(any(EstimOpt.MeaMatrix == 1) == 0)
        error('Measurement equations erroneously defined (some measurement variables unused)')
    end
else
    EstimOpt.MeaMatrix = ones(EstimOpt.NLatent,size(INPUT.Xmea,2));
    disp('Assuming every Latent Variable in every measurement equation')
end

if isfield(EstimOpt,'MeaSpecMatrix') == 0 || numel(EstimOpt.MeaSpecMatrix) == 0
	EstimOpt.MeaSpecMatrix = zeros(1,size(INPUT.Xmea,2));
	disp('Using OLS for every measurement equation')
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
% INPUT is created.  If EstimOpt.MissingIndMea is supplied, accept either the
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


if isfield(INPUT,'Xm') == 0
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters
if isfield(INPUT,'Xs') == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarS = size(INPUT.Xs,2); % Number of covariates of scale

% for i=1:size(EstimOpt.MeaMatrix,2)
%     if numel(EstimOpt.MeaSpecMatrix(i) > 0) > 0
%         if EstimOpt.MeaSpecMatrix(i) > 0 && numel(unique(INPUT.Xmea(:,i))) > 10 && EstimOpt.MeaSpecMatrix(i) < 3
%             cprintf(rgb('DarkOrange'),'WARNING: There are over 10 levels for measurement variable %d \n',i)
%         end
%     end
%     if sum(isnan(INPUT.Xmea(:,i))) > 0
%         cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains NaN values \n',i)
%     end
% 	if sum(isinf(INPUT.Xmea(:,i))) > 0
%         cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains Inf values \n',i)
% 	end
% end
% if any(sum(EstimOpt.MeaMatrix,2) == 1) == 1
%     error('There must be more than one attitude for every Latent Variable for model identification')
% end

for i = 1:size(EstimOpt.MeaMatrix,2)
    if sum(isnan(INPUT.Xmea(INPUT.MissingInd==0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains NaN values - they will be treated as missing. \n', i)
        EstimOpt.MissingIndMea(isnan(INPUT.Xmea(:,i)),i) = 1;
    end
    if sum(isinf(INPUT.Xmea(INPUT.MissingInd==0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 0
        cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d contains Inf values - they will be treated as missing. \n', i)
        EstimOpt.MissingIndMea(isinf(INPUT.Xmea(:,i)),i) = 1;
    end
    if EstimOpt.MeaSpecMatrix(i) > 0 && numel(unique(INPUT.Xmea(INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0),i))) > 10
        cprintf(rgb('DarkOrange'),'WARNING: There are over 10 levels for measurement variable %d \n',i)
    end
    if EstimOpt.MeaSpecMatrix(i) == 1 % MNL
        idxMNLtmp = usedRows & (EstimOpt.MissingIndMea(:,i) == 0) & isfinite(INPUT.Xmea(:,i));
        [~, ~, indAval] = unique(INPUT.Xmea(idxMNLtmp,i));
        INPUT.Xmea(idxMNLtmp,i) = indAval; % make unique values positive (avoid problems with dummyvar)
        INPUT.Xmea(~idxMNLtmp & EstimOpt.MissingIndMea(:,i) == 1,i) = NaN;
        clear idxMNLtmp indAval
    end
end

if any(any(EstimOpt.MissingIndMea == 1,1) & (EstimOpt.MeaSpecMatrix ~= 0 & EstimOpt.MeaSpecMatrix ~= 2))
    error('Missing Indicators possible only for OLS and Ordered Probit measurement equations')
end

if isfield(EstimOpt,'CountCut') == 0
    EstimOpt.CountCut = 80;
end
if any(EstimOpt.MeaSpecMatrix == 3 | EstimOpt.MeaSpecMatrix == 4 | EstimOpt.MeaSpecMatrix == 5 | EstimOpt.MeaSpecMatrix == 6)
    IndxTmp = EstimOpt.MeaSpecMatrix == 3 | EstimOpt.MeaSpecMatrix == 4 | EstimOpt.MeaSpecMatrix == 5 | EstimOpt.MeaSpecMatrix == 6;
    XmeaTmp = INPUT.Xmea(:,IndxTmp);
    if any(XmeaTmp(:) > EstimOpt.CountCut)
        XmeaTmp(XmeaTmp > EstimOpt.CountCut) = EstimOpt.CountCut;
        INPUT.Xmea(:,IndxTmp) = XmeaTmp;
        cprintf(rgb('DarkOrange'),['WARNING: Values of count data measurement equations are too high, they were censored to ',num2str(EstimOpt.CountCut),'\n'])
    end
end

% for i=1:size(EstimOpt.NVarStr,1)
%     if sum(isnan(INPUT.Xstr(:,i))) > 0
%         cprintf(rgb('DarkOrange'),'WARNING: Structural variable %d contains NaN values \n',i)
%     end
% 	if sum(isinf(INPUT.Xstr(:,i))) > 0
%         cprintf(rgb('DarkOrange'),'WARNING: Structural variable %d contains Inf values \n',i)
% 	end
% end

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

if EstimOpt.NLatent > 0
    if ~isfield(EstimOpt,'NamesLV') || isempty(EstimOpt.NamesLV) || length(EstimOpt.NamesLV) ~= EstimOpt.NLatent
        EstimOpt.NamesLV = {};
        for i = 1:EstimOpt.NLatent
            EstimOpt.NamesLV = [EstimOpt.NamesLV;cellfun(@(x)[x num2str(i)],{'LV '},'UniformOutput',0)];
        end
    else
        EstimOpt.NamesLV = cellstr(EstimOpt.NamesLV(:)); % also names given as strings
    end
end

EstimOpt.Names = [];% Names of the models
EstimOpt.NVarcut = 0; % no of cutoffs for ordered probits + constants + variances for OLS
EstimOpt.NVarcut0 = 0; % no of cutoffs for HMNL0
EstimOpt.CutMatrix = zeros(1,size(INPUT.Xmea,2));
EstimOpt.NamesMea_tmp = {};
EstimOpt.MeaUnique = cell(1,size(INPUT.Xmea,2));
EstimOpt.MeaNumLevels = zeros(1,size(INPUT.Xmea,2));
for i = 1:size(INPUT.Xmea,2)
    idxMeaTmp = INPUT.MissingInd == 0 & (EstimOpt.MissingIndMea(:,i) == 0) & isfinite(INPUT.Xmea(:,i));
    UniqueMea_i = unique(INPUT.Xmea(idxMeaTmp,i));
    if isempty(UniqueMea_i)
        error('Measurement variable %d has no non-missing observations',i)
    end
    EstimOpt.MeaUnique{i} = UniqueMea_i;
    EstimOpt.MeaNumLevels(i) = length(UniqueMea_i);
    nLev_i = EstimOpt.MeaNumLevels(i);
    if EstimOpt.MeaSpecMatrix(i) == 2 %Ordered probit: cutoffs
        EstimOpt.NVarcut = EstimOpt.NVarcut + nLev_i - 1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.CutMatrix(i) = nLev_i - 1 + sum(EstimOpt.MeaMatrix(:,i))+ EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        for n = 1:(nLev_i - 1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;cellfun(@(x)[x num2str(n)],{'Cutoff '},'UniformOutput',0)];
        end
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + nLev_i - 1;
        EstimOpt.Names = [EstimOpt.Names,'OP '];
    elseif EstimOpt.MeaSpecMatrix(i) == 0
        EstimOpt.NVarcut = EstimOpt.NVarcut + 2 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %OLS: constant + sigma
        EstimOpt.CutMatrix(i) = 2 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 2;
        EstimOpt.Names = [EstimOpt.Names,'OLS '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Sigma'}];
    elseif EstimOpt.MeaSpecMatrix(i) == 1 % MNL
        EstimOpt.NVarcut = EstimOpt.NVarcut + (nLev_i - 2)*sum(EstimOpt.MeaMatrix(:,i)) + (nLev_i - 1)*(1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0)); % constants + additional coefficients
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + nLev_i - 1;
        EstimOpt.Names = [EstimOpt.Names,'MNL '];
        EstimOpt.CutMatrix(i) = (1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0) + sum(EstimOpt.MeaMatrix(:,i)))*(nLev_i - 1);
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for j = 1:(nLev_i - 1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
            for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
                EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
            end
            if EstimOpt.MeaExpMatrix(i) ~= 0
                EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
            end
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 3 % Poisson
        EstimOpt.NVarcut = EstimOpt.NVarcut + 1 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 1 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 1;
        EstimOpt.Names = [EstimOpt.Names,'POISS '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 4 % Negative Binomial
        EstimOpt.NVarcut = EstimOpt.NVarcut + 2 + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 2 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 2;
        EstimOpt.Names = [EstimOpt.Names,'NB '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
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
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
    elseif EstimOpt.MeaSpecMatrix(i) == 6 % ZINB
        EstimOpt.NVarcut = EstimOpt.NVarcut + 3 + sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0); %Poiss: only constant
        EstimOpt.CutMatrix(i) = 3 + 2*sum(EstimOpt.MeaMatrix(:,i)) + 2*EstimOpt.NVarMeaExp*(EstimOpt.MeaExpMatrix(i) ~= 0);
        EstimOpt.NVarcut0 = EstimOpt.NVarcut0 + 3;
        EstimOpt.Names = [EstimOpt.Names,'ZINB '];
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end

        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Cons.'}];
        k = find(EstimOpt.MeaMatrix(:,i) == 1);
        for n = 1:sum(EstimOpt.MeaMatrix(:,i),1)
            EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesLV(k(n))];
        end
        if EstimOpt.MeaExpMatrix(i) ~= 0
           EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;EstimOpt.NamesMeaExp];
        end
        EstimOpt.NamesMea_tmp = [EstimOpt.NamesMea_tmp;{'Theta'}];
    end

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

disp(['Using following models for attitudes: ' char(EstimOpt.Names)]);


%% Rescructure data


% INPUT.Xstr = double(INPUT.Xstr(1:EstimOpt.NAlt*EstimOpt.NCT:end,:));
% if isfield(EstimOpt,'StrNorm')
%     if length(EstimOpt.StrNorm) ~= EstimOpt.NVarStr && length(EstimOpt.StrNorm) ~= 1
%         cprintf(rgb('DarkOrange'),'WARNING: Structural variables normalization options (EstimOpt.StrNorm) incorrect - variables not normalized \n')
%     else
%         if length(EstimOpt.StrNorm) == 1
%             EstimOpt.StrNorm = EstimOpt.StrNorm(ones(EstimOpt.NVarStr,1),1);
%         end
%         INPUT.Xstr(:,EstimOpt.StrNorm == 1) = (INPUT.Xstr(:,EstimOpt.StrNorm == 1) - mean(INPUT.Xstr))./std(INPUT.Xstr);
%     end
% end

INPUT.Xstr = double(INPUT.Xstr(firstRow,:));
% normalize explanatory variables for structural equations:
if ~isfield(EstimOpt,'StrNorm')
    EstimOpt.StrNorm = ones(EstimOpt.NVarStr,1);
elseif length(EstimOpt.StrNorm) ~= EstimOpt.NVarStr && length(EstimOpt.StrNorm) ~= 1
    cprintf(rgb('DarkOrange'),'WARNING: Structural variables normalization options (EstimOpt.StrNorm) incorrect - variables not normalized \n')
    EstimOpt.StrNorm = zeros(EstimOpt.NVarStr,1);
elseif length(EstimOpt.StrNorm) == 1
    EstimOpt.StrNorm = EstimOpt.StrNorm(ones(EstimOpt.NVarStr,1),1);
end
INPUT.Xstr(:,all(INPUT.Xstr == INPUT.Xstr(1,:),1)) = 0; % the same for all respondents: no effect, as the latent variables are standardised; exactly zero (the computed standard deviation of 0.1, 0.1, ... is not)
if any(EstimOpt.StrNorm > 0)
    meanx = mean(INPUT.Xstr);
    stdx = std(INPUT.Xstr);
    stdx(stdx == 0 | isnan(stdx)) = 1;
    INPUT.Xstr(:,EstimOpt.StrNorm == 1) = (INPUT.Xstr(:,EstimOpt.StrNorm == 1) - meanx(:,EstimOpt.StrNorm == 1))./stdx(:,EstimOpt.StrNorm == 1);
end

% Measurement variables are respondent-level. Collapse the long
% missing-indicator matrix to NP x NMea before passing it to LL_mimic.
NMea_tmp = size(INPUT.Xmea,2);
NRowsPerP_tmp = EstimOpt.NAlt*EstimOpt.NCT;
MissingIndMea_tmp = reshape(EstimOpt.MissingIndMea,[NRowsPerP_tmp,EstimOpt.NP,NMea_tmp]);
EstimOpt.MissingIndMea = reshape(squeeze(any(MissingIndMea_tmp,1)),[EstimOpt.NP,NMea_tmp]);

INPUT.Xmea = INPUT.Xmea(firstRow,:);
INPUT.Xmea(EstimOpt.MissingIndMea == 1) = NaN;
for i = find(any(EstimOpt.MissingIndMea,1))
    cprintf(rgb('DarkOrange'),'WARNING: Measurement variable %d is missing for %d of %d respondents - it adds nothing to their likelihood \n',i,sum(EstimOpt.MissingIndMea(:,i)),EstimOpt.NP)
end
clear NMea_tmp NRowsPerP_tmp MissingIndMea_tmp;

% if EstimOpt.NVarMeaExp > 0
%     INPUT.Xmea_exp = INPUT.Xmea_exp(1:EstimOpt.NAlt*EstimOpt.NCT:end,:);
% end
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
        meanx = mean(INPUT.Xmea_exp);
        stdx = std(INPUT.Xmea_exp);
        stdx(stdx == 0 | isnan(stdx)) = 1;
        INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1) = (INPUT.Xmea_exp(:,EstimOpt.MeaExpNorm == 1) - meanx(:,EstimOpt.MeaExpNorm == 1))./stdx(:,EstimOpt.MeaExpNorm == 1);
    end
end


%% Estimating MIMIC0


OptimOpt_0 = optimoptions('fminunc');
OptimOpt_0.Algorithm = 'quasi-newton';
OptimOpt_0.GradObj = 'off';
OptimOpt_0.Hessian = 'off';
OptimOpt_0.Display = 'off';
OptimOpt_0.FunValCheck = 'off';
OptimOpt_0.Diagnostics = 'off';

if size(INPUT.Xmea,2) > 0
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

[bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut,'MIMIC',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
if isfield(Results_old,'MIMIC') && isfield(Results_old.MIMIC,'b0') % starting values provided
    Results_old.MIMIC.b0_old = Results_old.MIMIC.b0(:);
    Results_old.MIMIC = rmfield(Results_old.MIMIC,'b0');
    if length(Results_old.MIMIC.b0_old) ~= EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut
        cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
        Results_old.MIMIC = rmfield(Results_old.MIMIC,'b0_old');
    else
        b0 = Results_old.MIMIC.b0_old(:);
        disp('Using provided MIMIC starting values')
    end
end
b0User = exist('b0','var') == 1; % starting values given by the user
if ~exist('b0','var') && ~isempty(bBackup)
    b0 = bBackup;
end
if ~exist('b0','var')
    b0 = zeros(EstimOpt.NVarStr*EstimOpt.NLatent + EstimOpt.NVarMea + EstimOpt.NVarcut,1);
    l = EstimOpt.NVarStr*EstimOpt.NLatent;
    k = 0;
    for i = 1:size(INPUT.Xmea,2)
        if EstimOpt.MeaSpecMatrix(i) == 2 %Ordered probit: cutoffs
            b0(l+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp+1:l+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp+EstimOpt.MeaNumLevels(i)-1) = Results.MIMIC0.bhat(k+1:k+EstimOpt.MeaNumLevels(i)-1);
            l = l + sum(EstimOpt.MeaMatrix(:,i),1) + EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp + EstimOpt.MeaNumLevels(i) - 1;
            k = k + EstimOpt.MeaNumLevels(i) - 1;
        elseif EstimOpt.MeaSpecMatrix(i) == 0
            b0(l+1) = Results.MIMIC0.bhat(k+1);
            b0(l+2+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp) = Results.MIMIC0.bhat(k+2);
            k = k + 2;
            l = l + 2 + sum(EstimOpt.MeaMatrix(:,i),1) + EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
        elseif EstimOpt.MeaSpecMatrix(i) == 1 % MNL
            for n = 1:(EstimOpt.MeaNumLevels(i)-1)
                b0(l+1) = Results.MIMIC0.bhat(k+1);
                l = l + 1 + sum(EstimOpt.MeaMatrix(:,i)) + EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
                k = k + 1;
            end
        elseif EstimOpt.MeaSpecMatrix(i) == 3 % POISS
            b0(l+1) = Results.MIMIC0.bhat(k+1);
            k = k + 1;
            l = l + 1 + sum(EstimOpt.MeaMatrix(:,i),1) + EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
        elseif EstimOpt.MeaSpecMatrix(i) == 4 % NB
            b0(l+1) = Results.MIMIC0.bhat(k+1);
            b0(l+2+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp) = Results.MIMIC0.bhat(k+2); % theta
            k = k + 2;
            l = l + 2 + sum(EstimOpt.MeaMatrix(:,i),1) + EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
        elseif EstimOpt.MeaSpecMatrix(i) == 5 % ZIP
            b0(l+1) = Results.MIMIC0.bhat(k+1);
            b0(l+2+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp) = Results.MIMIC0.bhat(k+2); % second constant
            k = k + 2;
            l = l + 2 + 2*sum(EstimOpt.MeaMatrix(:,i),1) + 2*EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
        elseif EstimOpt.MeaSpecMatrix(i) == 6 % ZINB
            b0(l+1) = Results.MIMIC0.bhat(k+1);
            b0(l+2+sum(EstimOpt.MeaMatrix(:,i),1)+EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp) = Results.MIMIC0.bhat(k+2); % Second constant
            b0(l+3+2*sum(EstimOpt.MeaMatrix(:,i),1)+2*EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp) = Results.MIMIC0.bhat(k+3); % Theta
            k = k + 3;
            l = l + 3 + 2*sum(EstimOpt.MeaMatrix(:,i),1) + 2*EstimOpt.MeaExpMatrix(i)*EstimOpt.NVarMeaExp;
        end
    end
end

%% Optimization Options

if  isfield(EstimOpt,'BActive')
	EstimOpt.BActive = EstimOpt.BActive(:)';
end

if isfield(EstimOpt,'StrMatrix') && ~isempty(EstimOpt.StrMatrix) % as in HMNL and HMXL: NLatent x NVarStr, or one column (one value per latent variable)
    if size(EstimOpt.StrMatrix,1) == EstimOpt.NLatent && (size(EstimOpt.StrMatrix,2) == 1 || size(EstimOpt.StrMatrix,2) == EstimOpt.NVarStr) && any(any(EstimOpt.StrMatrix ~= 1))
        if size(EstimOpt.StrMatrix,2) ~= EstimOpt.NVarStr
            EstimOpt.StrMatrix = repmat(EstimOpt.StrMatrix,[1,EstimOpt.NVarStr]);
        end
        if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive)
            EstimOpt.BActive = ones(1,EstimOpt.NVarStr*EstimOpt.NLatent+EstimOpt.NVarMea+EstimOpt.NVarcut);
        end
        EstimOpt.BActive = StrSelect(EstimOpt,0);
    elseif size(EstimOpt.StrMatrix,1) ~= EstimOpt.NLatent || (size(EstimOpt.StrMatrix,2) ~= 1 && size(EstimOpt.StrMatrix,2) ~= EstimOpt.NVarStr) % a matrix of ones of the right size restricts nothing
        error('Structural variables matrix (EstimOpt.StrMatrix) erroneously defined')
    end
end
b0 = hybrid_excluded_start('MIMIC',EstimOpt,b0,b0User);
[EstimOpt,b0,Results.Identification] = hybrid_loadings('MIMIC',INPUT,EstimOpt,b0); % latent variables with one indicator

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

%% Generate pseudo-random draws

EstimOpt = dceSimulationDefaults(EstimOpt);

callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % rng(Seed1) makes a new stream for the draws: the caller's own is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
	rng(EstimOpt.Seed1);
end

cprintf('Simulation with ');
cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);

if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('draws \n');
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,EstimOpt.NLatent+EstimOpt.NVarA+1);
    err_mtx = err_mtx(:,2+EstimOpt.NVarA:end);
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n');
    err_mtx = lhsnorm(zeros((EstimOpt.NLatent+EstimOpt.NVarA+1)*EstimOpt.NP,1),diag(ones((EstimOpt.NLatent+EstimOpt.NVarA+1)*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,EstimOpt.NLatent+EstimOpt.NVarA+1]);
    err_mtx = err_mtx(:,2+EstimOpt.NVarA:end);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    if EstimOpt.Draws == 5 && strcmp(EstimOpt.SobolLayout,'respondent') && ~any(b0(end-numel(EstimOpt.NamesMea_tmp)+find(ismember(EstimOpt.NamesMea_tmp,EstimOpt.NamesLV))))
        % With loadings of zero the score of a loading depends only on the differences between
        % the means of the draws of the respondents: with the same draws for everybody it is zero.
        cprintf(rgb('DarkOrange'),'WARNING: Setting EstimOpt.SobolLayout to ''global'' - with Draws = 5 the layout ''respondent'' gives all respondents the same draws, and the optimizer cannot leave starting values without latent variables \n')
        EstimOpt.SobolLayout = 'global';
    end
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,EstimOpt.NLatent+EstimOpt.NVarA+1);
	err_mtx = err_mtx(:,2+EstimOpt.NVarA:end);
    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx= icdf('Normal',err_mtx,0,1); %to be cut down later
    else % this is for very large number of draws * variables
        for i=1:EstimOpt.NLatent
            err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
        end
    end
end

err_sliced = err_mtx'; % NLatent x NRep * NP

if isfield(EstimOpt,'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_sliced;
end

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

if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

if any(EstimOpt.MissingAlt(:) == 1) && EstimOpt.NumGrad == 0 && ...
        (isfield(EstimOpt,'HybridBlockSize') && isequal(EstimOpt.HybridBlockSize,0))
   EstimOpt.NumGrad = 1;
   cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient to numerical - missing alternatives not supported by analytical gradient \n')
end

if any(EstimOpt.MeaSpecMatrix >= 3) && EstimOpt.NumGrad == 0 && any(any(INPUT.Xmea(:,EstimOpt.MeaSpecMatrix >= 3) > 100))
   cprintf(rgb('DarkOrange'),'WARNING: it is recommended to switch to numerical gradient, as analytical can be not precise when Xmea take large values for NB \n')
end

% if any(EstimOpt.MeaSpecMatrix == 5) && EstimOpt.NumGrad == 0
%    EstimOpt.NumGrad = 1;
%    cprintf(rgb('DarkOrange'), 'WARNING: ZIP\n')
% end

if (isfield(EstimOpt,'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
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
if ~isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied') && EstimOpt.ApproxHess == 0
    EstimOpt.ApproxHess = 1;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.ApproxHess from 0 to 1 - the Hessian supplied to the optimizer is BHHH, analytical Hessian not available for MIMIC \n')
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
            cprintf('*Black','central differences of analytical gradient \n')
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
            cprintf('*Black','central differences of analytical gradient \n')
    end
end

%% Estimation

if EstimOpt.HybridFitOnly, fprintf('Screening only: final Hessian and inference tables are omitted.\n'); end
LLfun = @(B) LL_mimic_MATlike(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if EstimOpt.ConstVarActive == 0 && any(held) % the function takes the parameters held at their starting values: with the built-in Hessian of the trust-region algorithm, made from differences of the gradient, fminunc would move them
    LLfree = LLfun;
    LLfun = @(B) LLfree(B.*~held+b0.*held);
end
if exist('trial_points','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
OptimOpt = trial_points('begin','MIMIC',OptimOpt); % trial points without a finite likelihood are rejected, as in HMNL and HMXL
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
Results = trial_points('finish','MIMIC',Results,LL);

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
if EstimOpt.HessEstFix == 1
	f = LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
	Results.jacobian = numdiff(@(B) INPUT.W.*LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),INPUT.W.*f,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
elseif EstimOpt.HessEstFix == 2
	Results.jacobian = jacobianest(@(B) INPUT.W.*LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
	Results.hess = hessian(@(B) sum(INPUT.W.*LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for MIMIC \n')
    EstimOpt.HessEstFix = 3;
    Results.hess = hessian(@(B) sum(INPUT.W.*LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),1),Results.bhat);
elseif EstimOpt.HessEstFix == 5
    LLscore = @(B) LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B);
    Results.hess = hessianFromGradient(@(B) hybridGradient(LLscore,INPUT.W,B),Results.bhat,EstimOpt.BActive);
end
if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
end
EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MIMIC',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
% matrices computed above and never change the estimate or its standard errors
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'MIMIC', ...
    @(B) LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end

% Simulator diagnostics: whether the reported optimum survives an equally valid
% assignment of the draw blocks to respondents. One gradient evaluation.
[Results.diagnostics.Simulator,SimDiagnosticsTail] = dceSimDiagnostics(Results,EstimOpt,INPUT.W,'MIMIC', ...
    err_sliced,@(B,E) LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,E,EstimOpt,B), ...
    @() hybrid_drawESS('MIMIC',{INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat}));
[Results.diagnostics.SEBound,rows] = dceSEBound(Results,EstimOpt,INPUT.W,'MIMIC',INPUT.Xstr); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % smallest possible standard errors of the structural equations
[~,rows] = hybrid_answer_effects('MIMIC',Results,EstimOpt,INPUT); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % latent variables with one indicator
if EstimOpt.RobustStd == 1
    if EstimOpt.NumGrad == 0
           [~,Results.jacobian] = LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
           Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.LLdetailed = LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,Results.bhat);
        Results.jacobian = numdiff(@(B) INPUT.W.*LL_mimic(INPUT.Xstr,INPUT.Xmea,INPUT.Xmea_exp,err_sliced,EstimOpt,B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;

for i = 1:EstimOpt.NLatent
    Results.DetailsS(:,4*i-3) = Results.bhat((EstimOpt.NVarStr)*(i-1)+1:(EstimOpt.NVarStr)*i);
    Results.DetailsS(:,4*i-1:4*i) = [Results.std((EstimOpt.NVarStr)*(i-1)+1:(EstimOpt.NVarStr)*i),pv(Results.bhat((EstimOpt.NVarStr)*(i-1)+1:(EstimOpt.NVarStr)*i),Results.std((EstimOpt.NVarStr)*(i-1)+1:(EstimOpt.NVarStr)*i))];
end

Results.DetailsM(:,1) = Results.bhat((EstimOpt.NVarStr)*EstimOpt.NLatent+1:end);
Results.DetailsM(:,3:4) = [Results.std((EstimOpt.NVarStr)*EstimOpt.NLatent+1:end),pv(Results.bhat((EstimOpt.NVarStr)*EstimOpt.NLatent+1:end),Results.std((EstimOpt.NVarStr)*EstimOpt.NLatent+1:end))];

EstimOpt.params = length(b0);
EstimOpt.NObs = EstimOpt.NP;
if isfield(EstimOpt,'BActive')
	EstimOpt.params = EstimOpt.params - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1); % parameters without curvature were estimated: they count, as in MXL
end
Results.stats = [Results.LL;Results.MIMIC0.LL;1 - Results.LL/Results.MIMIC0.LL;NaN;((2*EstimOpt.params - 2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;

%% Tworzenie naglowka

Head = cell(1,2);
Head(1,1) = {'MIMIC'};
if EstimOpt.NVarStr > 0
    Template1 = {'DetailsS'};
    Template2 = {'DetailsS'};
    Names.DetailsS = EstimOpt.NamesStr;
    Heads.DetailsS(:,2) = EstimOpt.NamesLV;
    Heads.DetailsS(1:2,1) = {'Structural equations';'lc'};
    Heads.DetailsS(EstimOpt.NLatent+1,2) = {'lb'};
    ST = {'DetailsS'};
else
    Template1 = {};
    Template2 = {};
    ST = {};
end

k = 0;

if any(EstimOpt.MeaSpecMatrix == 2)
    Results.DetailsOP = [];
end

for i = 1:size(INPUT.Xmea,2)
    model = model_name(EstimOpt.MeaSpecMatrix(i));
    Heads.(strcat('Xmea',num2str(i)))(1:2,1) = [{['Measurement equation for:',' ',char(EstimOpt.NamesMea(i)),' (',model,')']};'lb'];
    if EstimOpt.MeaSpecMatrix(i) == 2
        l = k + EstimOpt.CutMatrix(i) - EstimOpt.MeaNumLevels(i) + 1;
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
        Temp1 = cell(2,size(Template1,2));
        Temp1(1,1) = {strcat('Xmea',num2str(i))};
        Temp1(2,1) = {part2};
        Template1 = [Template1;Temp1]; %#ok<AGROW>
        Temp2 = cell(2,size(Template2,2));
        Temp2(1,1) = {strcat('Xmea',num2str(i))};
        Temp2(2,1) = {part2};
        Template2 = [Template2;Temp2]; %#ok<AGROW>
        ST = [ST,{strcat('Xmea',num2str(i))},{part2}]; %#ok<AGROW>
    else
        Results.(strcat('Xmea',num2str(i)))(1:EstimOpt.CutMatrix(i),1:4) = Results.DetailsM(k+1:k+EstimOpt.CutMatrix(i),:);
        Names.(strcat('Xmea',num2str(i))) = EstimOpt.NamesMea_tmp(k+1:k+EstimOpt.CutMatrix(i));
        Temp1 = cell(1,size(Template1,2));
        Temp1(1,1) = {strcat('Xmea',num2str(i))};
        Template1 = [Template1;Temp1]; %#ok<AGROW>
        Temp2 = cell(1,size(Template2,2));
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

Tail(3:11,2) = num2cell(Results.stats); % "at constants only" is the measurement model here: no need for MNL0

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
            outHessian = [outHessian,'central differences of analytical gradient'];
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
    Results.Dist = zeros(size(INPUT.Xa,2),1);
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST,'MIMIC');
    else % older Tools
        Results.R_out = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST,'MIMIC');
    end
end

end

function g = hybridGradient(fun,W,b)
[~,j] = fun(b);
g = sum(j.*W,1)';
end

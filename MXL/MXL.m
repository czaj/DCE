function Results = MXL(INPUT,Results_old,EstimOpt,OptimOpt)
% MXL creates Mixed Logit Model that requires from the user to specify the distribution of each parameter.
%
% Syntax:   MXL(INPUT,EstimOpt,OptimOpt)
%           MXL(INPUT,Results_old,EstimOpt,OptimOpt)
%
% Importance sampling: with EstimOpt.ImportanceSampling = 1 the model is estimated once more, from the first estimates, with
% draws made for each respondent. Results.IS has the estimates, standard errors, a table and a results file of their own.
% Options: ISNRep = NRep, draws per respondent, a multiple of 4; ISNRepMax = 8*ISNRep, largest mean number of draws per
% respondent (respondents with noisy scores get more of them); ISSeed = 1234, seed of these draws. Dist -1, 0 and 1 only,
% FullCov 0 and 1, no NLTVariables, ExpB or Spike. See DRAWS.md.
% 'diagonal' (what 1 was up to 1.2.0) and 'fixed' are two other methods, with more restrictions. They keep the coefficient
% values that they have drawn, and can give wrong results when a standard deviation is close to zero.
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
% MXL parameter options:
% GPU = 'auto' (default), 'cpu' or 'gpu'; normal/lognormal FullCov 0/1 only.
% Auto keeps GPU only when a warmed call agrees with CPU and is faster.
% Unsupported models, unavailable devices and GPU resource failures use CPU.
% •	Dist = 0; distribution of random parameters, by default set to normal. Set in a vector of numbers, each corresponding to specific distribution:
% o	-1 - constant
% o	0 - normal
% o	1 - lognormal
% o	2 - max(b,0) of a normal b (no standard errors with the observed Hessian in most cases: use HessEstFix = 1)
% o	3 - Triangular          (mode, upper end; the lower end is EstimOpt.Triang = 0, one value or one for each such attribute)
% o	4 - Weibull             (lambda - scale, k - shape)         (lambda>0 & k>0)        support x: [0,+infty) 
% o	5 - Sinh-Arcsinh        L + S*sinh(a + b^2*asinh(z)): a - asymmetry (0 - none), b^2 - tails (1 - normal, more - heavier), b estimated
% o	6 - Johnson Sb          L + S*exp(a + b*z)/(1 + exp(a + b*z))
% o	7 - Johnson Su          L + S*sinh(a + b*z)
%   z is standard normal; a and b are the first and second parameters, L and log(S) are at the end of bhat (Johnson location and scale parameters)
% o 9 - Uni-Log/Reciprocal  (a - lower bond, b - upper bond)    (0<a<b)                 support x: [a,b]
% o 10 - Pareto             (xm - scale, alpha - shape)         (xm>0 & alpha>0)        support x: [xm,+infty)
% o 11 - Lomax              (alpha - shape, lambda - scale)     (alpha>0 & lambda>0)    support x: [0,+infty)
% o 12 - Logistic           (mi - location, s - scale)          (mi>0 & s>0)             support x: (-infty,+infty)
% o 13 - Log-Logistic       (alpha - scale, beta - shape)       (alpha>0 & beta>0)      support x: [0,+infty)
% o 14 - Gumbel             (mi - location, beta - scale)       (mi>0 & beta>0)          support x: (-infty,+infty)
% o 15 - Cauchy             (x0 - location, gamma - scale)      (x0>0 & gamma>0)         support x: (-infty,+infty)
% o 16 - Rayleigh           (sigma - scale)                     (sigma>0)               support x: [0,+infty)
% o 17 - Exponential        (lambda - rate)                     (lambda>0)              support x: [0,+infty)
%   bhat has the logarithms of the parameters of 3, 4 and 9-17 (for 3 of mode-Triang and upper end-mode), so a location in 12, 14 and 15 is always positive
%   16 and 17 do not use their second parameter: it has no standard error (fix it with BActive = 0 to leave it out of k)
%
% Estimated probability mass at a point (zero-inflated coefficients):
% Spike = zeros(1,NVarA); set to 1 for each attribute whose coefficient equals
%   SpikeAt exactly for a share of respondents (e.g. those who ignore it) and
%   follows its Dist for the others. The shares are separate parameters.
%   Dist = 2 is different: max(b,0) of a normal b, whose share of zeros is fixed
%   by the mean and the standard deviation and is not a parameter.
% SpikeAt = 0; where the mass is, one value or one per attribute, on the scale of
%   the coefficient itself: after exp() for Dist = 1, a WTP in WTP-space.
% SpikeStart = [.05 .2 .5]; without starting logits the model is estimated from
%   each of these shares and the highest likelihood is kept (Results.Spike.Starts).
% o parameters - the logit of each share, at the end of b0/bhat in the order of the
%   attributes: share = 1/(1+exp(-b)). b0 may have them or not. Without b0 or a
%   backup the same model in Results_old (MXL_d or, with FullCov = 1, MXL), with or
%   without masses, gives the starting values.
% o likelihood - the sum over all 2^J combinations of J masses on the same draws,
%   so an evaluation takes 2^J times as long as in MXL. Masses are independent of
%   each other and of the draws; Xm shifts only the continuous part.
% o scope - Dist -1, 0 and 1 for all attributes, 0 or 1 for the ones with a mass;
%   FullCov 0 and 1; in WTP-space not for the cost. CPU only; no NLTVariables,
%   ImportanceSampling or exact Hessian.
%   The other models of the package ignore these options.
% o results - Results.Spike: Share, SE (delta method), CI95 (through the logit) and
%   Test, the likelihood ratio test against the same MXL without masses when it is
%   in Results_old. A share of 0 is on the boundary, so shares have no stars and
%   the test uses 0.5*chi2(J-1)+0.5*chi2(J): exact for J = 1, conservative for
%   more. Means, standard deviations and correlations describe the continuous
%   part only. Results.SpikeScores: posterior probabilities by respondent.
%   A share below 0.1% is reported without SE, with a warning.
% o draws - with too few draws the simulation error itself is absorbed by the mass,
%   which is integrated exactly, and the LR test finds masses that do not exist,
%   the more so the more choices per respondent. Compare the share and LR at a few
%   times more draws (NRep) before interpreting them. In simulated data without a
%   mass (500 respondents, 16 choices) the 5% test rejected in 5 of 8 samples with
%   200 draws, 3 of the same 8 with 1000 and 1 of 7 with 4000. The estimated share
%   alone is no evidence of a mass: with 1000 draws it averaged 12% in such data and
%   17% with 8 choices.
%
%
% •	FullCov = 0; set to 1 for correlated random parameters, 0 if not
% •	Correlated = []; with FullCov = 1: numbers of the random parameters that are correlated with each other, the others are independent ([]: all are correlated)
% •	CorrelationCheck = 1; with FullCov = 1: before the estimation a warning when the data are probably not enough for these correlations (mxl_correlation_check.m,
%     DRAWS.md). 2 = the model is then estimated without the correlations that they cannot determine, 0 = no check
% •	EffectiveMoments = 0; set to 1 to calculate effective moments, with Xm also the effects of the covariates (DistStatsM_*: NVarA x 5 x NVarM)
% •	Scores = 0; set to 1 for Results.Scores (NP x NVarA), the posterior means of the coefficients of each respondent given their choices
%   They are means of the coefficient itself for every Dist (after exp() for 1), in WTP-space of the WTP. The mean may not exist for Dist = 15
%   and, with a shape parameter of 1 or less, for 10, 11 and 13; the score then depends on the draws.
%   With Xm that vary between choice tasks or alternatives the coefficient of a respondent differs between them; the score is the posterior mean
%   of its average over the choice tasks the respondent completed (within a task, over the available alternatives).
% 
% 
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; MXL in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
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
% •	NLTVariables – vector specifying which attributes are to subject to non-linear transformations
% •	NLTType – Transformation for non-linear variables. By default it is set to Box-Cox transformation (1), set to 2 in order to use Yeo-Johnson transformation
% 
% Numbers of variables are set automatically; you can check them in the following fields:
% o	NVarA - Number of attributes
% o	NVarM - Number of covariates of means of random parameters
% o	NVarS - Number of covariates of scale
% o	NVarNLT - Number of non-linear variables to transform
% 
% 
% Parameters options:
% •	ExpB = vector of 0; set an entry to 1 to use exp(b) for that parameter: Results.bhat, std and ihess hold b, the tables exp(b) with delta-method standard errors
% •	BActive = vector of 1; set an entry to 0 to fix that parameter at its starting value
% •	ConstVarActive = 0; set to 1 before DataCleanDCE to hold the parameters with BActive = 0 through constrained optimization (fmincon)
% 
% 
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; for user supplied hessians, 1 for BHHH, 0 for analytical (normal coefficients in preference space only,
%   without covariates, transformed variables or missing data; an error with weights). The same holds for HessEstFix = 4
% •	RobustStd = 0; by default not using robust standard errors, set to 1 to use them
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options: 
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed to 5, or to 3 without an analytical gradient, with a message,
%   where the optimizer keeps none that gives valid standard errors: numerical gradient, ConstVarActive = 1, L-BFGS, a stop by OutputFcn, a free parameter that is exactly 0, a Hessian of another point after a failed line search,
%   weights with a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once, 
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian: many evaluations of the log-likelihood with extrapolation, slow, 
% o	4 - use analytical Hessian,
% o	5 - use central differences at the solution, of the analytical gradient or, where MXL has none (Dist = 3, 5-7 or ExpB), of the log-likelihood; changed to 3 with Dist = 2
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
% Results.diagnostics.Simulator holds the simulator's own checks: the effective
% number of draws per respondent (Kish's 1/sum(w^2) over the weights the draws
% enter each respondent's likelihood with - median, 5th percentile, minimum and
% how many respondents are below 10) and the draw-set check, which rotates the
% respondents' draw blocks by half the sample and reports how far the estimate
% would move, in standard errors. More than 5% of respondents below 10 effective
% draws, or a move above one standard error, raises a warning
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
% o	7 - modified Latin hypercube (MLHS, Hess, Train and Polak 2006; as in Biogeme)
% •	AlignDraws; 1 = the draws of every respondent are turned so that the first Sobol dimensions lie where his or her choices depend on the coefficients
%     most (mxl_align_draws.m, DRAWS.md), the default with Draws = 6, SobolLayout = 'respondent' and 7 or more random coefficients; 0 = the draws of versions up to 1.2.0
% •	NRep = 1024; Sobol default (1000 for other rules); specify no. of draws for numerical simulation
% •	RealMin = 0; 1 raises a probability below realmin to realmin (2 and 3 replace points without a likelihood by a penalty)
% •	MaxAbsB = 1000; a trial point with a parameter above it in absolute value is rejected, starting values above it are an error: rescale the attribute or increase it
% •	Drawskeep = 0; 1 returns the draws in Results.err
% •	NSdSim = 1e4; number of draws for the standard errors of the effective moments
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
%    Results.MXL = MXL(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org 
% Website: http://czaj.org/#

% save tmp_MXL
% return

tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];

if exist('dceSEBound','file') ~= 2 % needed after the estimation
    error('DCE:ToolsVersion','MXL needs a newer version of the Tools library: update it together with DCE (https://github.com/czaj/Tools).')
end
if nargin < 3 % check no. of inputs
    error('Too few input arguments for MXL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % MXL(INPUT,EstimOpt,OptimOpt)
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

NVarA = EstimOpt.NVarA;
NSdSim = EstimOpt.NSdSim;


%% Check data and inputs


disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','MXL model...\n');
else
    disp('Estimating MXL model ...')
end

if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if ~isfield(EstimOpt,'WTP_space')
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0
    EstimOpt.WTP_matrix = [];
end

if EstimOpt.FullCov == 0
    disp('with non-correlated random parameters ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space ...')
    else
        disp('in preference-space ...')
    end
else
    disp('with correlated random parameters ...')
    if EstimOpt.WTP_space > 0
        disp('in WTP-space ...')
    else
        disp('in preference-space ...')
    end
end

if isfield(EstimOpt,'NLTVariables') && ~isempty(EstimOpt.NLTVariables)
    EstimOpt.NLTVariables = EstimOpt.NLTVariables(:);
    EstimOpt.NVarNLT = length(unique(EstimOpt.NLTVariables));
    if ~all(ismember(EstimOpt.NLTVariables,1:NVarA)) || EstimOpt.NVarNLT < numel(EstimOpt.NLTVariables)
        error('Incorrect non-linear variable(s) specification')
    end
    if isfield(EstimOpt,'NLTType') == 0
        cprintf(rgb('DarkOrange'),'WARNING: Assuming Box-Cox transformation \n')
        EstimOpt.NLTType = 1;
    elseif EstimOpt.NLTType == 1
        disp('with Box-Cox transformed variable(s).')
    elseif EstimOpt.NLTType == 2
        disp('with Yeo-Johnson transformed variable(s)')
    else
        error('Incorrect transformation type')
    end
    if EstimOpt.NLTType == 1
        if any(INPUT.Xa(:,EstimOpt.NLTVariables) < 0,'all')
            cprintf(rgb('DarkOrange'),'WARNING: Values of Box-Cox transformed variables < 0 \n')
        elseif any(INPUT.Xa(:,EstimOpt.NLTVariables) == 0,'all') % not sure if this is stil necessary
            cprintf(rgb('DarkOrange'),'WARNING: Values of Box-Cox transformed variables including zeros shifted by 0.00001 \n')
            for i = 1:EstimOpt.NVarNLT
                if any(INPUT.Xa(:,EstimOpt.NLTVariables(i)) == 0)
                    INPUT.Xa(:,EstimOpt.NLTVariables(i)) = INPUT.Xa(:,EstimOpt.NLTVariables(i)) + 0.00001;
                end
            end
        end
    end
else
    EstimOpt.NVarNLT = 0;
    EstimOpt.NLTVariables = [];
    EstimOpt.NLTType = [];
end

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,NVarA);
    if EstimOpt.WTP_space == 0
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality \n')
    else
        cprintf(rgb('DarkOrange'),'WARNING: distributions for random parameters not specified - assuming normality (monetary parameters assumed log-normal) \n')
        EstimOpt.Dist(end-EstimOpt.WTP_space+1:end) = 1; % cost in WTP-space models log-normally distributed
    end
else
    if length(EstimOpt.Dist) == 1
        EstimOpt.Dist = EstimOpt.Dist.*ones(1,NVarA); %needed?
    elseif length(EstimOpt.Dist) == NVarA
        EstimOpt.Dist = EstimOpt.Dist(:)';
    else
        error('Incorrect no. of random parameters'' distributions provided')
    end
end
if any(~ismember(EstimOpt.Dist,[-1:7 9:17]))
    error('MXL:Dist','EstimOpt.Dist has values that MXL does not know: %s. Available: -1 (constant), 0-7 and 9-17, see the header of MXL.',mat2str(unique(EstimOpt.Dist(~ismember(EstimOpt.Dist,[-1:7 9:17])))))
end
if any(EstimOpt.Dist == 3) && isfield(EstimOpt,'Triang') && ~isempty(EstimOpt.Triang) && ~any(length(EstimOpt.Triang) == [1,sum(EstimOpt.Dist == 3)])
    error('MXL:Triang','EstimOpt.Triang needs one value, or one for each of the %d attributes with Dist = 3; it has %d.',sum(EstimOpt.Dist == 3),length(EstimOpt.Triang))
end
if isfield(EstimOpt,'Triang') == 0 || ~any(length(EstimOpt.Triang) == [1,sum(EstimOpt.Dist == 3,2)]) % Needed only if any parameter has triangular distribution
    EstimOpt.Triang = zeros(1,sum(EstimOpt.Dist == 3,2));
elseif length(EstimOpt.Triang) == 1
    EstimOpt.Triang = EstimOpt.Triang*ones(1,sum(EstimOpt.Dist == 3,2));
else
    EstimOpt.Triang = EstimOpt.Triang(:)';
end


EstimOpt.Johnson = sum(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 7);


if (sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17) > 0 && any(find(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17) > sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17))) && EstimOpt.FullCov == 1
    cprintf(rgb('DarkOrange'),'WARNING: It is recommended to put variables with random parameters with Triangular/Weibull/Sinh-Arcsinh/Uni-Log(Reciprocal)/Pareto/Lomax/Logistic/Log-Logistic/Gumbel/Cauchy/Rayleigh/Exponential distribution first \n')
end

disp(['Random parameters distributions: ',num2str(EstimOpt.Dist),' (-1 - constant, 0 - normal, 1 - lognormal, 2 - spike, 3 - Triangular, 4  - Weibull, 5 - Sinh-Arcsinh, 6 - Johnson Sb, 7 - Johnson Su, 9 - Uni-Log (Reciprocal), 10 - Pareto, 11 - Lomax, 12 - Logistic, 13 - Log-Logistic, 14 - Gumbel, 15 - Cauchy, 16 - Rayleigh, 17 - Exponential)'])


if EstimOpt.WTP_space > 0 && sum(EstimOpt.Dist(end-EstimOpt.WTP_space+1:end)==1) > 0 && any(mean(INPUT.Xa(:,end-EstimOpt.WTP_space+1:end)) >= 0)
    cprintf(rgb('DarkOrange'),'WARNING: Cost attributes with log-normally distributed parameters should enter utility function with a ''-'' sign \n')
end

if isfield(INPUT,'Xs') == 0
    INPUT.Xs = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarS = size(INPUT.Xs,2); % Number of covariates of scale
if isfield(INPUT,'Xm') == 0
    INPUT.Xm = zeros(size(INPUT.Y,1),0);
end
EstimOpt.NVarM = size(INPUT.Xm,2); % Number of covariates of means of random parameters

% This does not currently work:
% if isfield(INPUT, 'Xv') == 0
%     INPUT.Xv = zeros(size(INPUT.Y,1),0);
% end
% EstimOpt.NVarV = size(INPUT.Xv,2); % Number of covariates of variances of random parameters

if EstimOpt.WTP_space > 0
    if isfield(EstimOpt,'WTP_matrix') == 0 || isempty(EstimOpt.WTP_matrix)
        WTP_att = (NVarA-EstimOpt.WTP_space)/EstimOpt.WTP_space;
        if rem(WTP_att,1) ~= 0
            error('EstimOpt.WTP_matrix associating attributes with cost parameters not provided')
        else
            if EstimOpt.WTP_space > 1
                disp(['EstimOpt.WTP_matrix associating attributes with cost parameters not provided - assuming equal shares for each of the ',num2str(EstimOpt.WTP_space),' monetary attributes'])
            end
            EstimOpt.WTP_matrix = NVarA - EstimOpt.WTP_space + kron(1:EstimOpt.WTP_space,ones(1,WTP_att));
        end
    elseif numel(EstimOpt.WTP_matrix) ~= NVarA - EstimOpt.WTP_space
        error('Dimensions of EstimOpt.WTP_matrix not correct - for each non-monetary attribute provide no. of attribute to multiply it with')
    else
        EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(:)';
    end
end

if isfield(EstimOpt,'Scores') == 0 || isempty(EstimOpt.Scores)
    EstimOpt.Scores = 0;
end

if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= NVarA
    EstimOpt.NamesA = (1:NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end

[EstimOpt,NVarSpike] = spikeOptions(EstimOpt); % estimated probability masses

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

NVar = (~EstimOpt.FullCov)*(NVarA*2 + EstimOpt.NVarM*NVarA + EstimOpt.NVarS + EstimOpt.NVarNLT + 2*EstimOpt.Johnson)+EstimOpt.FullCov*(NVarA*(1+EstimOpt.NVarM) + sum(1:NVarA) + EstimOpt.NVarS + EstimOpt.NVarNLT + 2*EstimOpt.Johnson);
if ~isfield(EstimOpt,'ExpB')
    EstimOpt.ExpB = [];
elseif ~isempty(EstimOpt.ExpB)
    EstimOpt.ExpB = EstimOpt.ExpB(:);
    if NVarSpike > 0 && size(EstimOpt.ExpB,1) == NVar+NVarSpike
        if any(EstimOpt.ExpB(NVar+1:end))
            error('MXL:SpikeSpecification','EstimOpt.ExpB does not apply to the logits of the probability masses (EstimOpt.Spike)')
        end
        EstimOpt.ExpB(NVar+1:end) = [];
    end
    if any((EstimOpt.ExpB ~= 0) & (EstimOpt.ExpB ~= 1))
        error('ExpB must only include logical (0 or 1) values')
    elseif size(EstimOpt.ExpB,1) == 1
        EstimOpt.ExpB = EstimOpt.ExpB.*ones(NVar,1);
    elseif size(EstimOpt.ExpB,1) ~= NVar
        error('Dimensions of ExpB not correct - provide ExpB indicator for each parameter in B')
    end
    EstimOpt.ExpB = (1:NVar)'.* EstimOpt.ExpB;
    EstimOpt.ExpB(EstimOpt.ExpB == 0) = [];
end

%% Starting values

% NVar parameters of MXL, followed by the logits of the probability masses
if EstimOpt.FullCov == 0, name = 'MXL_d'; else, name = 'MXL'; end
[bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,NVar+[0 NVarSpike],name,Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
[Results_old,massOld] = splitMasses(Results_old);
massStart = NaN(NVarSpike,1);

if EstimOpt.FullCov == 0
    if isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'b0') % starting values provided
        Results_old.MXL_d.b0_old = Results_old.MXL_d.b0(:);
        Results_old.MXL_d = rmfield(Results_old.MXL_d,'b0');
        if ~any(length(Results_old.MXL_d.b0_old) == NVar+[0 NVarSpike])
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.MXL_d = rmfield(Results_old.MXL_d,'b0_old');
        else
            b0 = Results_old.MXL_d.b0_old(:);
            disp('Using provided MXL_d starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var') && NVarSpike > 0
        [bNested,massStart] = nestedStart(Results_old,massOld,'MXL_d',EstimOpt,NVar);
        if ~isempty(bNested), b0 = bNested; end
    end
    if ~exist('b0','var')
        disp('Using MNL results as starting values')
        if ~(isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat') && length(Results_old.MNL.bhat) == (NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT))
            EstimOpt_tmp = EstimOpt;
            EstimOpt_tmp.Display = 0;
            EstimOpt_tmp.BActive = []; % the constraints and ExpB refer to the parameters of MXL
            EstimOpt_tmp.ConstVarActive = 0;
            EstimOpt_tmp.ExpB = [];
            OptimOpt_tmp = optimoptions('fminunc');
            OptimOpt_tmp.Algorithm = 'quasi-newton';
            OptimOpt_tmp.GradObj = 'off';
            OptimOpt_tmp.Hessian = 'off';
            OptimOpt_tmp.Display = 'off';
            OptimOpt_tmp.FunValCheck= 'off';
            OptimOpt_tmp.Diagnostics = 'off';
            Results_old.MNL = dceWithoutBackup(@() MNL(INPUT,Results_old,EstimOpt_tmp,OptimOpt_tmp));
        end        
        Results_old.MNL.bhat = Results_old.MNL.bhat(:);
        % b0 = [length(EstimOpt.NVarA) first parameters; length(EstimOpt.NVarA) second
        % parameters; ?? (empty)]        
        b0 = [Results_old.MNL.bhat(1:NVarA);max(1,abs(Results_old.MNL.bhat(1:NVarA)));Results_old.MNL.bhat(NVarA+1:end)];
        b0(NVarA+find(EstimOpt.Dist == 1)) = 1; % the standard deviation of a logarithm has no units: not the size of the MNL coefficient
        b0 = mxl_lognormal_start(b0,NVarA,EstimOpt,INPUT);
        b0 = positiveStart(b0,EstimOpt);

        if sum(EstimOpt.Dist == -1) > 0 % Fixed
            indx = find(EstimOpt.Dist == -1);
            b0(indx+EstimOpt.NVarA) = 0;   % second parameters equal to 0 (variances as default)
        end
        
        if sum(EstimOpt.Dist == 3) > 0 % Triangular
            indx = find(EstimOpt.Dist == 3);
            b0([indx,indx+NVarA]) = [log(b0(indx) - EstimOpt.Triang');log(b0(indx) - EstimOpt.Triang')];
        end
        
        if sum(EstimOpt.Dist == 4) > 0 % Weibull
            indx = find(EstimOpt.Dist == 4);
            % first parameters = log(first parameters)
            % second parameters = 0            
            b0([indx,indx+NVarA]) = [log(b0(indx)),zeros(length(indx),1)];
        end

        if sum(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 7) > 0 % Johnson
            indx = find(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 7);
            tmp = [b0(indx);log(b0(indx+EstimOpt.NVarA))];
            b0([indx,indx+EstimOpt.NVarA]) = [zeros(length(indx),1);ones(length(indx),1)];
            b0 = [b0;tmp];
        end

        if sum(EstimOpt.Dist == 9) > 0 % Uni-Log
            indx = find(EstimOpt.Dist == 9);
            % first parameters = log(first parameters)
            % second parameters > first parameters
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),log(2*b0(indx))];
        end
        if sum(EstimOpt.Dist == 10) > 0 % Pareto
            indx = find(EstimOpt.Dist == 10);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1];
        end
        if sum(EstimOpt.Dist == 11) > 0 % Lomax
            indx = find(EstimOpt.Dist == 11);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1]; 
        end
        if sum(EstimOpt.Dist == 12) > 0 % Logistic
            indx = find(EstimOpt.Dist == 12);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1];
        end
        if sum(EstimOpt.Dist == 13) > 0 % Log-Logistic
            indx = find(EstimOpt.Dist == 13);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1];
        end
        if sum(EstimOpt.Dist == 14) > 0 % Gumbel
            indx = find(EstimOpt.Dist == 14);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1];
        end          
        if sum(EstimOpt.Dist == 15) > 0 % Cauchy
            indx = find(EstimOpt.Dist == 15);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)+0.1];
        end
        if sum(EstimOpt.Dist == 16) > 0 % Rayleigh
            indx = find(EstimOpt.Dist == 16);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)]; % zamiast 0 -> 0.001?
        end
        if sum(EstimOpt.Dist == 17) > 0 % Exponential
            indx = find(EstimOpt.Dist == 17);
            % first parameters = log(first parameters)
            b0([indx,indx+EstimOpt.NVarA]) = [log(b0(indx)),zeros(length(indx),1)]; % zamiast 0 -> 0.001?
        end
                
        
%         else
%             error('No starting values available - run MNL first')
    end
    
else % EstimOpt.FullCov == 1

    if isfield(Results_old,'MXL') && isfield(Results_old.MXL,'b0') % starting values provided
        Results_old.MXL.b0_old = Results_old.MXL.b0(:);
        Results_old.MXL = rmfield(Results_old.MXL,'b0');
        if ~any(length(Results_old.MXL.b0_old) == NVar+[0 NVarSpike])
            cprintf(rgb('DarkOrange'),'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.MXL = rmfield(Results_old.MXL,'b0_old');
        else
            b0 = Results_old.MXL.b0_old;
            disp('Using provided MXL starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if ~exist('b0','var') && NVarSpike > 0
        [bNested,massStart] = nestedStart(Results_old,massOld,'MXL',EstimOpt,NVar);
        if ~isempty(bNested), b0 = bNested; end
    end
    if ~exist('b0','var')
        if isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat') && length(Results_old.MXL_d.bhat) == ((2+EstimOpt.NVarM)*NVarA + EstimOpt.NVarS + EstimOpt.NVarNLT + 2*EstimOpt.Johnson)
            disp('Using MXL_d results as starting values')
            if NVarSpike > 0 && isfield(massOld,'MXL_d')
                massStart = massOld.MXL_d(EstimOpt.Spike == 1);
            end
            Results_old.MXL_d.bhat = Results_old.MXL_d.bhat(:);
            if sum(EstimOpt.Dist >= 3) > 0
                vc_tmp = Results_old.MXL_d.bhat(NVarA+1:NVarA*2);
                vc_tmp(EstimOpt.Dist < 3) = abs(vc_tmp(EstimOpt.Dist < 3)); % the diagonal of the Cholesky factor holds the standard deviations, as below
                vc_tmp = diag(vc_tmp);
            else
                vc_tmp = abs(diag(Results_old.MXL_d.bhat(NVarA+1:NVarA*2)));
            end
            b0 = [Results_old.MXL_d.bhat(1:NVarA);vc_tmp(tril(ones(size(vc_tmp))) == 1);Results_old.MXL_d.bhat(NVarA*2+1:end)];
        else
            disp('Using MNL results as starting values')
            if ~(isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat') && length(Results_old.MNL.bhat) == (NVarA*(1+EstimOpt.NVarM) + EstimOpt.NVarS + EstimOpt.NVarNLT))
                EstimOpt_tmp = EstimOpt;
                EstimOpt_tmp.Display = 0;         
                EstimOpt_tmp.BActive = []; % the constraints and ExpB refer to the parameters of MXL
                EstimOpt_tmp.ConstVarActive = 0;
                EstimOpt_tmp.ExpB = [];
                OptimOpt_tmp = optimoptions('fminunc');
                OptimOpt_tmp.Algorithm = 'quasi-newton';
                OptimOpt_tmp.GradObj = 'off';
                OptimOpt_tmp.Hessian = 'off';
                OptimOpt_tmp.Display = 'off';
                OptimOpt_tmp.FunValCheck= 'off';
                OptimOpt_tmp.Diagnostics = 'off';
                Results_old.MNL = dceWithoutBackup(@() MNL(INPUT,Results_old,EstimOpt_tmp,OptimOpt_tmp));
            end
            Results_old.MNL.bhat = Results_old.MNL.bhat(:);
            b0 = [Results_old.MNL.bhat(1:NVarA);zeros(sum(1:NVarA),1);Results_old.MNL.bhat(NVarA+1:end)];
            b0 = mxl_lognormal_start(b0,sum(1:NVarA),EstimOpt,INPUT);
            b0 = positiveStart(b0,EstimOpt);

            if sum(EstimOpt.Dist == 3) > 0 % Triangular
                b0(EstimOpt.Dist == 3) = log(b0(EstimOpt.Dist == 3) -EstimOpt.Triang');
            end
            if sum(EstimOpt.Dist == 4) > 0 % Weibull
                b0(EstimOpt.Dist == 4) = log(b0(EstimOpt.Dist == 4));
            end

            if sum(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 7) > 0 % Johnson
                indx = find(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 7);
                tmp = b0(indx);
                b0(indx) = zeros(length(indx),1);
                diagonal = NVarA+cumsum([1,NVarA:-1:2]);
                b0(diagonal(EstimOpt.Dist == 5)) = 1; % Sinh-Arcsinh starts from normal; at 0 the derivative of b^2 is zero
                b0 = [b0;tmp;zeros(length(indx),1)];
            end

            if sum(EstimOpt.Dist == 9) > 0 % Uni-Log
                b0(EstimOpt.Dist == 9) = log(b0(EstimOpt.Dist == 9));
            end
            if sum(EstimOpt.Dist == 10) > 0 % Pareto
                b0(EstimOpt.Dist == 10) = log(b0(EstimOpt.Dist == 10));
            end
            if sum(EstimOpt.Dist == 11) > 0 % Lomax
                b0(EstimOpt.Dist == 11) = log(b0(EstimOpt.Dist == 11));
            end
            if sum(EstimOpt.Dist == 12) > 0 % Logistic
                b0(EstimOpt.Dist == 12) = log(b0(EstimOpt.Dist == 12));
            end
            if sum(EstimOpt.Dist == 13) > 0 % Log-Logistic
                b0(EstimOpt.Dist == 13) = log(b0(EstimOpt.Dist == 13));
            end
            if sum(EstimOpt.Dist == 14) > 0 % Gumbel
                b0(EstimOpt.Dist == 14) = log(b0(EstimOpt.Dist == 14));
            end               
            if sum(EstimOpt.Dist == 15) > 0 % Cauchy
                b0(EstimOpt.Dist == 15) = log(b0(EstimOpt.Dist == 15));
            end
            if sum(EstimOpt.Dist == 16) > 0 % Rayleigh
                b0(EstimOpt.Dist == 16) = log(b0(EstimOpt.Dist == 16));
            end
            if sum(EstimOpt.Dist == 17) > 0 % Exponential
                b0(EstimOpt.Dist == 17) = log(b0(EstimOpt.Dist == 17));
            end         

%         else
%             error('No starting values available')
        end
    end
end

% Starting logits of the masses: the ones provided, otherwise the model is estimated
% from each share in EstimOpt.SpikeStart and the highest likelihood is kept, because
% a mass that starts low can stop at a local maximum at zero
b0Starts = b0(:);
massChosen = false(NVarSpike,1);
if NVarSpike > 0 && length(b0) == NVar
    massChosen = ~(abs(massStart(:)) < log(99)); % not given, or a mass that had vanished
    if any(massChosen)
        b0Starts = repmat([b0(:);massStart(:)],1,numel(EstimOpt.SpikeStart));
        b0Starts(NVar+find(massChosen),:) = repmat(log(EstimOpt.SpikeStart(:)'./(1-EstimOpt.SpikeStart(:)')),sum(massChosen),1);
    else
        b0Starts = [b0(:);massStart(:)];
    end
    b0 = b0Starts(:,1);
end

% Constant parameters (Dist == -1) have no dispersion: zero their standard
% deviations (FullCov == 0) or all Cholesky loadings in their rows and
% columns (FullCov == 1), whatever the source of the starting values.
if any(EstimOpt.Dist == -1)
    fixed = EstimOpt.Dist(:) == -1;
    if EstimOpt.FullCov == 0
        b0(NVarA+find(fixed)) = 0;
        b0Starts(NVarA+find(fixed),:) = 0;
    else
        fixedLoadings = tril(fixed | fixed');
        cholIdx = NVarA + find(fixedLoadings(tril(true(NVarA))));
        b0(cholIdx) = 0;
        b0Starts(cholIdx,:) = 0;
    end
end

%% Optimization Options

if ~ismember(EstimOpt.HessEstFix,0:5) % without this check an error after the estimation
    error('MXL:HessEstFix','EstimOpt.HessEstFix must be 0, 1, 2, 3, 4 or 5; it is %s.',mat2str(EstimOpt.HessEstFix))
end
if isfield(EstimOpt,'ConstVarActive') && ~isequal(EstimOpt.ConstVarActive,0) && ~isequal(EstimOpt.ConstVarActive,1)
    error('MXL:ConstVarActive','EstimOpt.ConstVarActive must be 0 or 1; it is %s.',mat2str(EstimOpt.ConstVarActive))
end

if isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
else
    EstimOpt.BActive = ones(1,length(b0));
end
if NVarSpike > 0
    if length(EstimOpt.BActive) == NVar % constraints on the parameters of MXL only
        EstimOpt.BActive = [EstimOpt.BActive,ones(1,NVarSpike)];
    end
    if ~isempty(EstimOpt.BActive) && any(massChosen(:)' & EstimOpt.BActive(NVar+1:end) == 0)
        error('MXL:SpikeSpecification','A probability mass held by EstimOpt.BActive needs its logit in the starting values (b0)')
    end
end

if sum(EstimOpt.Dist == -1) > 0
    if isfield(EstimOpt,'BActive') == 0 || isempty(EstimOpt.BActive)
        EstimOpt.BActive = ones(1,length(b0));
    end
    if EstimOpt.FullCov == 0
        EstimOpt.BActive(NVarA+find(EstimOpt.Dist == -1)) = 0;
    elseif EstimOpt.FullCov == 1
        Vt = tril(ones(NVarA));
        Vt(EstimOpt.Dist == -1,:) = 0;
        Vt(:,EstimOpt.Dist == -1) = 0;
        EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA)) = EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA)).*(Vt(tril(ones(size(Vt)))~=0)');
        fixed = EstimOpt.Dist(:) == -1;
        fixedLoadings = tril(fixed | fixed');
        cholActive = EstimOpt.BActive(NVarA+1:NVarA+sum(1:NVarA));
        assert(all(cholActive(fixedLoadings(tril(true(NVarA)))) == 0), ...
            'Fixed random parameters must have zero Cholesky loadings.')
    end
end
if EstimOpt.FullCov == 1 % which coefficients are correlated, and can the data determine that
    [EstimOpt,b0Starts,Results.CorrelationCheck] = mxl_correlated(INPUT,Results_old,EstimOpt,b0Starts,'MXL'); b0 = b0Starts(:,1);
end

if ~isempty(EstimOpt.ExpB) && EstimOpt.NumGrad == 0
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient off - ExpB not supported by analytical gradient \n')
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

%% Generate pseudo-random draws

EstimOpt = dceSimulationDefaults(EstimOpt);
if ~isfield(EstimOpt,'AlignDraws') || isempty(EstimOpt.AlignDraws), EstimOpt.AlignDraws = double(EstimOpt.Draws == 6 && strcmp(EstimOpt.SobolLayout,'respondent') && nnz(EstimOpt.Dist ~= -1) >= 7); end
validateattributes(EstimOpt.AlignDraws,{'numeric','logical'},{'scalar','binary'},'MXL','AlignDraws');
useIS = isfield(EstimOpt,'ImportanceSampling') && ~isempty(EstimOpt.ImportanceSampling);
if useIS
    mode = EstimOpt.ImportanceSampling;
    if ischar(mode) || isstring(mode)
        EstimOpt.ISMethod = validatestring(mode,{'adaptive','fixed','diagonal'},'MXL','ImportanceSampling');
    else
        validateattributes(mode,{'numeric','logical'},{'scalar','binary'},'MXL','ImportanceSampling');
        useIS = logical(mode);
        EstimOpt.ISMethod = 'adaptive';
    end
end
if useIS && NVarSpike > 0
    error('MXL:ISSpecification','IS does not support estimated probability masses (EstimOpt.Spike).');
end
if useIS && strcmp(EstimOpt.ISMethod,'adaptive') % the engine of HMXL
    if any(~ismember(EstimOpt.Dist,[-1 0 1])) || EstimOpt.NVarNLT || ~isempty(EstimOpt.ExpB) || ...
            (EstimOpt.WTP_space > 0 && any(~ismember(EstimOpt.WTP_matrix,EstimOpt.NVarA-EstimOpt.WTP_space+1:EstimOpt.NVarA)))
        error('MXL:ISSpecification',['EstimOpt.ImportanceSampling = 1 needs constant, normal or lognormal coefficients (EstimOpt.Dist -1, 0 or 1) ', ...
            'and does not work with transformed variables (NLTVariables) or parameters in logs (ExpB).']);
    end
    EstimOpt = importance_draws(EstimOpt,'MXL');
elseif useIS
    kept = repelem(~EstimOpt.MissingCT(:),EstimOpt.NAlt);
    if (EstimOpt.FullCov && strcmp(EstimOpt.ISMethod,'diagonal')) || any(~ismember(EstimOpt.Dist,[0 1])) || EstimOpt.WTP_space > 1 || ...
            EstimOpt.NVarM || EstimOpt.NVarS || EstimOpt.NVarNLT || ~isempty(EstimOpt.ExpB) || ...
            any(~EstimOpt.BActive) || any(EstimOpt.NCTMiss==0) || any(INPUT.MissingInd(kept)) || ...
            any(~isfinite(INPUT.Xa(kept,:)),'all') || any(~ismember(INPUT.Y(kept),[0 1])) || ...
            any(sum(reshape(INPUT.Y(kept),EstimOpt.NAlt,[]),1)~=1)
        error('MXL:ISSpecification',['This importance sampling requires complete observed choice sets and normal/lognormal mixing (''diagonal'' requires uncorrelated coefficients), ', ...
            'with free means and SDs, no covariates of means or scale, no utility transformations, ', ...
            'and at most one WTP cost coefficient. EstimOpt.ImportanceSampling = 1 has fewer restrictions.']);
    end
    if ~isfield(EstimOpt,'ISNRep') || isempty(EstimOpt.ISNRep), EstimOpt.ISNRep = EstimOpt.NRep; end
    if ~isfield(EstimOpt,'ISSeed') || isempty(EstimOpt.ISSeed)
        if strcmp(EstimOpt.ISMethod,'fixed'), EstimOpt.ISSeed = EstimOpt.Seed1; else, EstimOpt.ISSeed = 1234; end
    end
    validateattributes(EstimOpt.ISNRep,{'numeric'},{'real','scalar','finite','integer','>=',3},'MXL','ISNRep');
    validateattributes(EstimOpt.ISSeed,{'numeric'},{'real','scalar','integer','>=',0,'<=',2^32-1},'MXL','ISSeed');
    EstimOpt.ISNRep = double(EstimOpt.ISNRep);
    EstimOpt.ISSeed = double(EstimOpt.ISSeed);
end

callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % the draws are seeded with Seed1 (rng makes a new global stream): the caller's stream is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
    rng(EstimOpt.Seed1);
end
cprintf('Simulation with ');
cprintf('*blue',[num2str(EstimOpt.NRep) ' ']);

if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('draws \n');
    err_mtx = randn(EstimOpt.NP*EstimOpt.NRep,NVarA);
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n');
    err_mtx = lhsnorm(zeros((NVarA)*EstimOpt.NP,1),diag(ones((NVarA)*EstimOpt.NP,1)),EstimOpt.NRep);
    err_mtx = reshape(err_mtx,[EstimOpt.NRep*EstimOpt.NP,NVarA]);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,NVarA);
    %     err_mtx = err_mtx(:,2:NVarA+1);
    
    % Transform err_mtx to draws from standard normal    
    if EstimOpt.NP*EstimOpt.NRep < 3e+7
        err_mtx = icdf('Normal',err_mtx,0,1); %to be cut down later
    else % this is for very large number of draws * variables
        for i = 1:NVarA
            err_mtx(:,i) = icdf('Normal',err_mtx(:,i),0,1); %to be cut down later
        end
    end
end

% set column value to 0 for constant parameters
err_mtx(:,EstimOpt.Dist == -1) = 0;


%% Display Options


if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    OptimOpt.GradObj = 'on';
end

% if EstimOpt.NVarS > 0 && EstimOpt.NumGrad == 0 && any(isnan(INPUT.Xa(:)))
% 	EstimOpt.NumGrad = 1;
%     OptimOpt.GradObj = 'off';
% 	cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient off - covariates of scale not supported by analytical gradient \n')
% end


if any(EstimOpt.Dist > 1 & ~ismember(EstimOpt.Dist,[4 9:17])) && EstimOpt.NumGrad == 0 % one such coefficient is enough
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'off';
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient off - analytical gradient available for normally, lognormally, Weibull, Uni-Log (Reciprocal), Pareto, Lomax, Logistic, Log-Logistic, Gumbel, Cauchy, Rayleigh or Exponential distributed parameters only \n')
end


% This is not necessary any more (?)
% if any(var(EstimOpt.NAltMissInd)) ~= 0 && EstimOpt.NumGrad == 0 && EstimOpt.WTP_space > 1
%     EstimOpt.NumGrad = 1;
%     OptimOpt.GradObj = 'off';
%     cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient off - analytical gradient not available when the number of alternatives differs and WTP_space > 1  \n')
% end

if ((isfield(EstimOpt,'ConstVarActive') == 1 && EstimOpt.ConstVarActive == 1) || sum(EstimOpt.BActive == 0) > 0) && ~isequal(OptimOpt.GradObj,'on')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied gradient on - otherwise parameters'' constraints will be ignored - switch to constrained optimization instead (EstimOpt.ConstVarActive = 1) \n')
    EstimOpt.NumGrad = 1;
    OptimOpt.GradObj = 'on';
end

% if EstimOpt.NVarNLT > 0 && EstimOpt.NLTType == 2 && EstimOpt.NumGrad == 0
% 	EstimOpt.NumGrad = 1;
% 	if EstimOpt.Display ~= 0
%         cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied gradient to numerical - Yeo-Johnston transformation not supported by analytical gradient \n')
% 	end
% end

if (isfield(EstimOpt,'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    OptimOpt.Hessian = 'off';
end

% Compatibility overrides of the Hessian settings. Every one of them names the
% setting it changes and the value it had, because a silent change of
% EstimOpt.HessEstFix changes the reported standard errors. They turn off the
% exact Hessian the optimizer would be given (EstimOpt.ApproxHess) and keep the
% ex-post estimator the user asked for; only EstimOpt.HessEstFix = 4, which
% needs the analytical Hessian that is missing here, has to be replaced.

if EstimOpt.NumGrad == 1 && EstimOpt.ApproxHess == 0
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian only available if analythical gradient on',false);
end

if EstimOpt.NVarS > 0 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models with covariates of scale');
end

if EstimOpt.NVarM > 0 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models with covariates of means');
end

if EstimOpt.WTP_space > 0 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models in WTP-space');
end

if any(isnan(INPUT.Xa(:))) == 1 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available with missing data');
end

if any(EstimOpt.Dist ~= 0) && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian available for models with normally distributed parameters only');
end

if EstimOpt.NVarNLT > 0 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models with non-linear transformation(s) of variable(s)');
end

if ~isempty(EstimOpt.ExpB) && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models with ExpB');
end

if NVarSpike > 0 && (EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4)
    EstimOpt = hessSettingsOff(EstimOpt,'exact Hessian not available for models with estimated probability masses');
end

if EstimOpt.HessEstFix == 0 && (EstimOpt.ConstVarActive == 1 || (EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (any(INPUT.W ~= 1) && isequal(OptimOpt.Hessian,'user-supplied')))
    % With weights the matrix supplied to the optimizer (J'*J of the weighted scores) has them squared: good enough for the search, not for standard errors.
    % The Hessian the optimizer returns is not the observed one here: fmincon gives its quasi-Newton
    % approximation, fminunc differences a gradient that is itself a finite difference, and with L-BFGS it returns none.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization gives no valid standard errors with EstimOpt.ConstVarActive = 1, with a numerical gradient, with L-BFGS or with weights and a user-supplied Hessian \n',EstimOpt.HessEstFix)
end
% LL_mxl returns scores without an error also for the specifications it has none for
hasScores = isempty(EstimOpt.ExpB) && ~any(EstimOpt.Dist > 1 & ~ismember(EstimOpt.Dist,[4 9:17]));
if EstimOpt.HessEstFix == 5 && any(EstimOpt.Dist == 2)
    EstimOpt.HessEstFix = 3;
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 5 to 3 - the likelihood with Dist = 2 has kinks. The numerical Hessian is usually not positive definite and gives no standard errors; EstimOpt.HessEstFix = 1 (BHHH) gives them \n')
end
differences = 'ex-post calculated as central differences of the analytical gradient'; % HessEstFix = 5
if ~hasScores
    differences = 'ex-post calculated as central differences of the log-likelihood (hessianFromValues)';
end

if any(INPUT.W ~= 1) && ((EstimOpt.ApproxHess == 0 && EstimOpt.NumGrad == 0) || EstimOpt.HessEstFix == 4)
    error('MXL:WeightsWithAnalyticalHessian', ...
        ['Weights are not supported with the analytical Hessian (EstimOpt.ApproxHess = %d, ', ...
        'EstimOpt.NumGrad = %d, EstimOpt.HessEstFix = %d), and earlier versions silently set ', ...
        'all weights to 1 here. Keep the weights with EstimOpt.ApproxHess = 1 and ', ...
        'EstimOpt.HessEstFix = 5, or pass INPUT.W = ones(EstimOpt.NP,1) to drop them on purpose.'], ...
        EstimOpt.ApproxHess,EstimOpt.NumGrad,EstimOpt.HessEstFix);
end

if EstimOpt.RobustStd == 1 && (EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2)
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors, they do not matter for BHHH approximation of hessian \n')
end


if  any(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17) && EstimOpt.NVarM ~= 0
    error('Covariates of means do not work with triangular/weibull/sinh-arcsinh/uni-log(reciprocal)/pareto/lomax/logistic/log-logistic/gumbel/cauchy/rayleigh/exponential distributions')
end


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
        if EstimOpt.ApproxHess == 1
            cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ')
        else
            cprintf('Hessian: '); cprintf('*Black','user-supplied, analytical, ')
        end
    else
        cprintf('Hessian: '); cprintf('*Black',['built-in, ' optimHessianApproximation(OptimOpt), ', '])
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


%% Rescructure data


INPUT.XXa = reshape(INPUT.Xa,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP,NVarA]);
INPUT.XXa = permute(INPUT.XXa,[1 3 2]);
INPUT.YY = reshape(INPUT.Y,[EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);

% idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT,EstimOpt.NP])) == EstimOpt.NAlt;
% INPUT.YYY(idx(ones(EstimOpt.NAlt,1),:,:)) = NaN; % replace YYY in missing choice-tasks with NaN
% INPUT.YY = reshape(INPUT.YYY,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP)==1;
%INPUT.YY = reshape(INPUT.YYY,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP);


INPUT.XXm = reshape(INPUT.Xm',[EstimOpt.NVarM,EstimOpt.NAlt*EstimOpt.NCT,EstimOpt.NP]);
Xm_varies = false(EstimOpt.NVarM,EstimOpt.NP);
for n = 1:EstimOpt.NP
    for i = 1:EstimOpt.NVarM
        x = INPUT.XXm(i,~isnan(INPUT.YY(:,n)),n);
        Xm_varies(i,n) = ~isempty(x) && ~isequaln(x,repmat(x(1),size(x)));
    end
end
EstimOpt.mCT = any(Xm_varies(:)); % Test if Xm is choice-task specific

if EstimOpt.mCT == 0
    Xm_respondent = zeros(EstimOpt.NVarM,EstimOpt.NP);
    for n = 1:EstimOpt.NP
        first = find(~isnan(INPUT.YY(:,n)),1);
        if ~isempty(first), Xm_respondent(:,n) = INPUT.XXm(:,first,n); end
    end
    INPUT.XXm = Xm_respondent;
else
    INPUT.XXm = INPUT.Xm';
    if any(EstimOpt.Dist > 1) 
        error('Choice task specific Xm works only with normal and log-normal distributions.')
    end
end

err_mtx = err_mtx';
% change err_mtx from NRep*NP x NVarA to NP*NRep x NVarA (incrasing the no. of draws only adds new draws for each respondent, does not change all draws per individual)
% err_mtx = reshape(permute(reshape(err_mtx,EstimOpt.NP,EstimOpt.NRep,NVarA),[2,1,3]),EstimOpt.NP*EstimOpt.NRep,NVarA)';
% problem - look at the first NRep draws for NVarA=1... all are positive...
if EstimOpt.AlignDraws, err_mtx = mxl_align_draws(err_mtx,INPUT.YY,INPUT.XXa,EstimOpt); end
if isfield(EstimOpt,'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_mtx;
end

VC = tril(ones(NVarA));
VC(VC == 1) = (1:(NVarA*(NVarA-1)/2+NVarA))';
EstimOpt.DiagIndex = diag(VC);

% Creating indices for analitical gradient

EstimOpt.indx1 = [];
EstimOpt.indx2 = [];
if EstimOpt.FullCov == 1 % also with a numerical gradient: HessEstFix = 4 and 5 use the analytical one
    for i = 1:NVarA
        EstimOpt.indx1 = [EstimOpt.indx1,i:NVarA];
        EstimOpt.indx2 = [EstimOpt.indx2,i*ones(1,NVarA+1-i)];
    end
end

% save tmp2
% return

% if EstimOpt.ApproxHess == 0 || EstimOpt.HessEstFix == 4; %calculations needed for analitical Hessian
%     EstimOpt.XXX = permute(mmx('square',permute(INPUT.XXa,[2,4,1,3]),[]),[3,1,2,4])
%     EstimOpt.XXX = zeros(EstimOpt.NAlt*EstimOpt.NCT,NVarA,NVarA, EstimOpt.NP);
%     if EstimOpt.FullCov == 0
%         EstimOpt.VCx = zeros(NVarA,NVarA,EstimOpt.NRep,EstimOpt.NP);
%     else
%         EstimOpt.VCx = zeros(NVarA*(NVarA-1)/2+NVarA,NVarA*(NVarA-1)/2+NVarA,EstimOpt.NRep,EstimOpt.NP);
%     end
%     err_tmp = reshape(err_mtx,NVarA,EstimOpt.NRep,EstimOpt.NP);
%     for i = 1:EstimOpt.NP
%         for j = 1:EstimOpt.NAlt*EstimOpt.NCT
%             EstimOpt.XXX(j,:,:,i) = (INPUT.XXa(j,:,i)')*INPUT.XXa(j,:,i);
%         end
%         for j = 1:EstimOpt.NRep
%             if EstimOpt.FullCov == 0
%                 EstimOpt.VCx(:,:,j,i) = err_tmp(:,j,i)*err_tmp(:,j,i)';
%             else
%                 EstimOpt.VCx(:,:,j,i) = err_tmp(EstimOpt.indx2,j,i)*err_tmp(EstimOpt.indx2,j,i)';
%             end
%         end
%     end

% end


%% Estimation


% FunValCheck = 'on' would abort at the first trial point without a finite
% likelihood; without it the optimizer rejects the point and shortens the step.
OptimOpt.FunValCheck = 'off';
if ~isfield(EstimOpt,'MaxAbsB') || isempty(EstimOpt.MaxAbsB), EstimOpt.MaxAbsB = 1000; end % points with a parameter above it in absolute value are rejected as well
global MXL_OPT_STATE %#ok<GVMIS,TLEV>
MXL_OPT_STATE = struct(); % counters of this estimation only: LL_mxl_MATlike prints at most 10 messages

LLfun = @(B) LL_mxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,err_mtx,INPUT.W,EstimOpt,OptimOpt,B);

Best = struct('LL',Inf,'Starts',[]);
for s = 1:size(b0Starts,2) % several starts only for probability masses
    b0 = b0Starts(:,s);
    held = EstimOpt.BActive(:) == 0;
    if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them
        LLfun = @(B) LL_mxl_MATlike(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,err_mtx,INPUT.W,EstimOpt,OptimOpt,B.*~held+b0.*held);
    end
    if NVarSpike > 0
        disp(['Starting probability masses: ',num2str(1./(1+exp(-b0(NVar+1:end)')),'%8.3f')])
    end

    MXL_OPT_STATE.at_start = true; % non-finite starting values are an error
    MXL_OPT_STATE.n_rejected = 0;
    MXL_OPT_STATE.eval_count = 0;
    MXL_OPT_STATE.last_rejected = 0;
    if EstimOpt.ConstVarActive == 0
    
        if EstimOpt.HessEstFix == 0
            [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
        else
            [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
        end

        %         options_tmp = optimset('MaxFunEvals',1e100,'MaxIter',1e3,'TolFun',1e-6,'TolX',1e-6,'OutputFcn',@outputf);
        %
        %         [Results.beta, LL,Results.exitf,Results.output] = fminsearch(LLfun, b0,options_tmp);
        %
        %         save tmp1

        %     [x,fval,exitflag,output,lambda,grad,hessian] = knitromatlab(fun,x0,A,b,Aeq,beq,lb,ub,nonlcon,extendedFeatures,options,KNITROOptions)
        %     [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = knitromatlab(LLfun,b0,[],[],[],[],[],[],[],[],[],'knitro.opt'); %
        %     [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = knitromatlab(LLfun,b0,[],[],[],[],[],[],[],[],OptimOpt,'knitro.opt'); %

    elseif EstimOpt.ConstVarActive == 1 % equality constraints
        EstimOpt.CONS1 = diag(1 - EstimOpt.BActive);
        EstimOpt.CONS1(sum(EstimOpt.CONS1,1)==0,:) = [];
        EstimOpt.CONS2 = EstimOpt.CONS1*b0(:);
        %     EstimOpt.CONS1 = sparse(EstimOpt.CONS1);
        %     EstimOpt.CONS2 = sparse(EstimOpt.CONS2);
        if EstimOpt.HessEstFix == 0
            [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g,Results.hess] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
        else
            [Results.bhat,LL,Results.exitf,Results.output,Results.lambda,Results.g] = fmincon(LLfun,b0,[],[],EstimOpt.CONS1,EstimOpt.CONS2,[],[],[],OptimOpt);
        end
    end


    Results.RejectedEvaluations = MXL_OPT_STATE.n_rejected; % trial points without a finite likelihood
    stopped = MXL_OPT_STATE.last_rejected == Results.output.funcCount; % its last trial point; with HessEstFix = 0 the evaluations for the Hessian follow
    if NVarSpike > 0
        disp(['LL = ',num2str(-LL,'%.4f'),', probability masses: ',num2str(1./(1+exp(-Results.bhat(NVar+1:end)')),'%8.3f')])
        Best.Starts(s,:) = [1./(1+exp(-b0(NVar+1:end)')),-LL,Results.exitf,1./(1+exp(-Results.bhat(NVar+1:end)'))];
    end
    if s == 1 || isnan(Best.LL) || LL < Best.LL
        Best.LL = LL;
        Best.b0 = b0;
        Best.Results = Results;
        Best.Stopped = stopped;
    end
end
Results = Best.Results;
LL = Best.LL;
b0 = Best.b0;
if size(b0Starts,2) > 1
    keepBackup(Results.bhat(:))
end


%% Output


% save tmp1
% return

if ~isfinite(LL) || any(~isfinite(Results.g(:)))
    error('MXL:NonFiniteSolution','The optimizer returned a point at which the MXL log-likelihood or its gradient is not finite.')
end
if Results.RejectedEvaluations > 0
    cprintf(rgb('DarkOrange'),'WARNING: %d trial point(s) without a finite likelihood were rejected by the optimizer.\n',Results.RejectedEvaluations)
    if Best.Stopped
        cprintf(rgb('DarkOrange'),'WARNING: The optimizer stopped because its last steps had no finite likelihood - do not treat this solution as converged.\n')
    end
    atLimit = find(abs(Results.bhat(:)') > .99*EstimOpt.MaxAbsB);
    if ~isempty(atLimit)
        cprintf(rgb('DarkOrange'),'WARNING: Parameter(s) %s stopped at the limit EstimOpt.MaxAbsB = %g - do not treat this solution as converged: rescale the attributes or increase the limit.\n',num2str(atLimit),EstimOpt.MaxAbsB)
    end
end

Results.LL = -LL;
Results.b0_old = b0;

LLfun2 = @(B) LL_mxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,err_mtx,EstimOpt,B);

if EstimOpt.HessEstFix == 0 && (isempty(Results.hess) || any(~isfinite(Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1)),'all'))
    % The step with which fminunc differences is zero for a parameter that is exactly 0 (one without effect on the
    % likelihood that started there): NaN. No Hessian at all if an output function of the user stopped the optimizer.
    EstimOpt.HessEstFix = 3 + 2*(EstimOpt.NumGrad == 0);
    cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to %d - the Hessian retained from the optimization is missing or not finite, as happens when a parameter has no effect and stays at 0 \n',EstimOpt.HessEstFix)
end
if EstimOpt.HessEstFix == 0
    if hasScores
        [Results.LLdetailed,Results.jacobian] = LLfun2(Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
        if isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Algorithm,'quasi-newton') && ~hessian_at_solution(Results,sum(Results.jacobian,1),EstimOpt.BActive == 1)
            EstimOpt.HessEstFix = 5;
            Results.hess = hessianFromGradient(@(B) mxlGradient(LLfun2,INPUT.W,B),Results.bhat,EstimOpt.BActive);
            cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 0 to 5 - the last line search failed and the Hessian retained from the optimization is not that of the solution \n')
        end
    else
        Results.LLdetailed = LLfun2(Results.bhat);
        Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
elseif EstimOpt.HessEstFix == 1
    if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
        [Results.LLdetailed,Results.jacobian] = LLfun2(Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
    else
        Results.LLdetailed = LLfun2(Results.bhat);
        Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
    end
elseif EstimOpt.HessEstFix == 2
    Results.LLdetailed = LLfun2(Results.bhat);
    Results.jacobian = jacobianest(@(B) INPUT.W.*LLfun2(B),Results.bhat);
elseif EstimOpt.HessEstFix == 3
    Results.LLdetailed = LLfun2(Results.bhat);
    Results.hess = hessian(@(B) sum(INPUT.W.*LLfun2(B)),Results.bhat);
elseif EstimOpt.HessEstFix == 4
    [Results.LLdetailed,~,Results.hess] = LLfun2(Results.bhat);
    % no weighting?
elseif EstimOpt.HessEstFix == 5
    if hasScores
        [Results.LLdetailed,Results.jacobian] = LLfun2(Results.bhat);
        Results.jacobian = Results.jacobian.*INPUT.W;
        Results.hess = hessianFromGradient(@(B) mxlGradient(LLfun2,INPUT.W,B),Results.bhat,EstimOpt.BActive);
    else
        Results.LLdetailed = LLfun2(Results.bhat);
        Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LLfun2(B)),Results.bhat,EstimOpt.BActive);
    end
end
Results.LLdetailed = Results.LLdetailed.*INPUT.W;

if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
    Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
end
BActiveStart = EstimOpt.BActive;
EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % the rest of its row is rounding noise with HessEstFix = 3, and NaN from fminunc if another parameter is held at 0
if NVarSpike > 0
    EstimOpt.BLimit = EstimOpt.BLimit | massLimit(Results.bhat,EstimOpt,NVar); % a mass that vanished
end
EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
[Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'MXL',true);
Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

% Hessian quality diagnostics - the checklist of the standard error report of
% 14.11.2026. They only read the matrices computed above and never change the
% estimate or its standard errors.
[Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'MXL',LLfun2,EstimOpt.RobustStd == 1);
if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
    Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
    Results.HessDiagnostics.ValidInference = false;
end

% Simulator diagnostics: how many of its draws each respondent's likelihood
% actually uses, and whether the reported optimum survives an equally valid
% assignment of the draw blocks to respondents. One gradient evaluation.
LLfunE = @(B,E) LL_mxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,E,EstimOpt,B); plain = err_mtx;
if EstimOpt.AlignDraws % the draws of another respondent have to be aligned with the choices of this one
    plain = mxl_align_draws(err_mtx,INPUT.YY,INPUT.XXa,EstimOpt,true); LLfunE = @(B,E) LL_mxl(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,mxl_align_draws(E,INPUT.YY,INPUT.XXa,EstimOpt),EstimOpt,B);
end
[Results.diagnostics.Simulator,SimDiagnosticsTail] = dceSimDiagnostics(Results,EstimOpt, ...
    INPUT.W,'MXL',plain,LLfunE,@() mxl_drawESS(INPUT,EstimOpt,err_mtx,Results.bhat)); clear plain LLfunE
[Results.diagnostics.SEBound,rows] = dceSEBound(Results,EstimOpt,INPUT.W,'MXL'); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % smallest possible standard errors, SD/sqrt(N)
rows = mxl_correlated_rows(Results,EstimOpt); SimDiagnosticsTail = [SimDiagnosticsTail;rows]; % which coefficients are correlated, and the check before the estimation

if EstimOpt.RobustStd == 1
    if ~isfield(Results,'jacobian')
        if EstimOpt.NumGrad == 0
            [~,Results.jacobian] = LLfun2(Results.bhat);
            Results.jacobian = Results.jacobian.*INPUT.W(:,ones(1,size(Results.jacobian,2)));
        else
            Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        end        
    end
    % save tmp1
    % RobJacob = zeros(EstimOpt.NP,size(Results.jacobian,2));
    % RobJacob(1,:) = sum(Results.jacobian(1:EstimOpt.NCTMiss(1),:),1);
    % for i = 2:EstimOpt.NP
    %     RobJacob(i,:) = sum(Results.jacobian(sum(EstimOpt.NCTMiss(1:(i-1)))+1:sum(EstimOpt.NCTMiss(1:i)),:),1);
    % end
    RobustHess = Results.jacobian'*Results.jacobian;
    Results.ihess = Results.ihess*RobustHess*Results.ihess;
end

Results.std = sqrt(diag(Results.ihess));
Results.std(EstimOpt.BActive == 0) = NaN;
Results.std(EstimOpt.BLimit == 1) = NaN;
Results.std(imag(Results.std) ~= 0) = NaN;

if any(INPUT.MissingInd == 1) % In case of some missing data
    idx = sum(reshape(INPUT.MissingInd,[EstimOpt.NAlt,EstimOpt.NCT*EstimOpt.NP])) == EstimOpt.NAlt;
    idx = sum(reshape(idx,[EstimOpt.NCT,EstimOpt.NP]),1)'; % no. of missing NCT for every respondent
    idx = EstimOpt.NCT - idx;
    R2 = mean(exp(-Results.LLdetailed./idx),1);
    Results.CrossEntropy = mean(Results.LLdetailed./idx,1);
else
    R2 = mean(exp(-Results.LLdetailed/EstimOpt.NCT),1);
    Results.CrossEntropy = mean(Results.LLdetailed./EstimOpt.NCT,1);
end

if EstimOpt.Scores ~= 0
    if NVarSpike > 0
        [Results.Scores,Results.SpikeScores] = BayesScoresMXL(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,err_mtx,EstimOpt,Results.bhat);
    else
        Results.Scores = BayesScoresMXL(INPUT.YY,INPUT.XXa,INPUT.XXm,INPUT.Xs,err_mtx,EstimOpt,Results.bhat);
    end
end

% save out_MXL1
% return

[Results,Table] = reportMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,R2,differences,DiagnosticsTail,SimDiagnosticsTail,NVar,NVarSpike,Best.Starts);
if useIS
    if strcmp(EstimOpt.ISMethod,'adaptive')
        EstimOpt.BActive = BActiveStart;
        Results.IS = importanceMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_mtx,NVar);
    else
        Results.IS = refitMXL(Results,Table,err_mtx);
    end
end
end

function [Results,Table] = reportMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,R2,differences,DiagnosticsTail,SimDiagnosticsTail,NVar,NVarSpike,Starts)
% Tables, fit statistics, the printed output and the results file of an estimated model. Table: what refitMXL needs to print a table of the same form.
NVarA = EstimOpt.NVarA; NSdSim = EstimOpt.NSdSim;

% The tables show the parameters of the model: exp(b) for those estimated in logs (EstimOpt.ExpB),
% with delta-method standard errors, as for Dist 3, 4 and 9-17. bhat, std and ihess keep the logs.
estimated = struct('bhat',Results.bhat,'std',Results.std,'ihess',Results.ihess);
if ~isempty(EstimOpt.ExpB)
    dExp = ones(numel(Results.bhat),1);
    dExp(EstimOpt.ExpB) = exp(Results.bhat(EstimOpt.ExpB));
    Results.bhat(EstimOpt.ExpB) = dExp(EstimOpt.ExpB);
    Results.std = dExp.*Results.std;
    Results.ihess = dExp.*Results.ihess.*dExp';
end

if EstimOpt.FullCov == 0
    Results.DetailsA(1:NVarA,1) = Results.bhat(1:NVarA);
    Results.DetailsA(1:NVarA,3:4) = [Results.std(1:NVarA),pv(Results.bhat(1:NVarA),Results.std(1:NVarA))];
    Results.DetailsV(1:NVarA,1) = abs(Results.bhat(NVarA+1:NVarA*2));
    Results.DetailsV(1:NVarA,3:4) = [Results.std(NVarA+1:NVarA*2),pv(Results.bhat(NVarA+1:NVarA*2),Results.std(NVarA+1:NVarA*2))];

    if EstimOpt.NVarM > 0
        Results.DetailsM = [];
        for i=1:EstimOpt.NVarM
            Results.DetailsM(1:EstimOpt.NVarA,4*i-3) = Results.bhat(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i));
            Results.DetailsM(1:EstimOpt.NVarA,4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)), pv(Results.bhat(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)), Results.std(EstimOpt.NVarA*(2+i-1)+1:EstimOpt.NVarA*(2+i)))];
        end
    end
 
    %     if any(EstimOpt.Dist == 1) %     transform normal to lognormal for display (delta):
    %         log_idx = find(EstimOpt.Dist==1);
    %         Results.DetailsA(log_idx,1) = exp(Results.DetailsA(log_idx,1) + Results.DetailsV(log_idx,1).^2./2);
    %         Results.std_lognormal = Results.std;
    %         for i = 1:size(log_idx,2)
    %             Results.std_lognormal(log_idx(i)) = (exp(2*Results.bhat(log_idx(i)) + Results.DetailsV(log_idx(i),1).^2).*...
    %                 (Results.ihess(log_idx(i),log_idx(i)) + Results.DetailsV(log_idx(i),1).*(2.*Results.ihess(log_idx(i),NVarA + log_idx(i)) + Results.DetailsV(log_idx(i),1).*Results.ihess(NVarA + log_idx(i),NVarA + log_idx(i)))))^0.5;
    %             Results.std_lognormal(NVarA + log_idx(i)) = exp(-1 + 2*abs(Results.bhat(log_idx(i))) + 2*Results.DetailsV(log_idx(i),1).^2).*...
    %                 (Results.ihess(log_idx(i),log_idx(i)) + Results.DetailsV(log_idx(i),1).*(4.*Results.ihess(log_idx(i),NVarA + log_idx(i)) + 4.*Results.DetailsV(log_idx(i),1).*Results.ihess(NVarA + log_idx(i),NVarA + log_idx(i)))).^2;
    %         end
    %         Results.DetailsA(log_idx,3:4) = [Results.std_lognormal(log_idx),pv(Results.DetailsA(log_idx,1),Results.std_lognormal(log_idx))];
    %         Results.DetailsV(log_idx,1) = ((exp(Results.DetailsV(log_idx,1).^2) - 1).*exp(2.*Results.bhat(log_idx) + Results.DetailsV(log_idx,1).^2)).^0.5;
    %         Results.DetailsV(log_idx,3:4) = [Results.std_lognormal(NVarA + log_idx),pv(Results.DetailsV(log_idx,1),Results.std_lognormal(NVarA + log_idx))];
    %     end
    
    if isfield(EstimOpt,'EffectiveMoments') && EstimOpt.EffectiveMoments == 1
        if any(EstimOpt.Dist == 1) %     transform normal to lognormal for display (simulation):
        	Results.DetailsA_underlying = Results.DetailsA;
            Results.DetailsV_underlying = Results.DetailsV;

            if EstimOpt.NVarM > 0
                Results.DetailsM_underlying = Results.DetailsM;
            end        

            log_idx = find(EstimOpt.Dist==1);
            try % in case Results.ihess is not positive semidefinite (avoid mvnrnd error)

                bhat_sim = mvnrnd(Results.bhat(1:EstimOpt.NVarA*(2+EstimOpt.NVarM)), Results.ihess(1:EstimOpt.NVarA*(2+EstimOpt.NVarM),1:EstimOpt.NVarA*(2+EstimOpt.NVarM)),NSdSim)';
                 if EstimOpt.NVarM > 0
                    BM_i = permute(reshape(bhat_sim(EstimOpt.NVarA*2+1:EstimOpt.NVarA*2+EstimOpt.NVarA*EstimOpt.NVarM,:), [EstimOpt.NVarA,EstimOpt.NVarM,NSdSim]),[3,1,2]);
                    bhat_new = zeros(NSdSim,5*EstimOpt.NVarA);
                    bhatM_new = zeros(NSdSim,5*EstimOpt.NVarA*EstimOpt.NVarM);
                    parfor i = 1:NSdSim
                        bhat_i = bhat_sim(:,i);
                        B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)', diag(bhat_i(EstimOpt.NVarA+1:EstimOpt.NVarA*2).^2), NSdSim);
                        B0exp_i = B0_i;
                        B0exp_i(:,log_idx) = exp(B0exp_i(:,log_idx));
                        bhat_new(i,:) = [mean(B0exp_i),median(B0exp_i), std(B0exp_i),quantile(B0exp_i, 0.025),quantile(B0exp_i,0.975)];
                        B0M_i = repmat(BM_i(i,:,:),[NSdSim,1,1]); % effects of the covariates in this draw of the parameters
                        B0M_i(:,log_idx,:) = exp(B0M_i(:,log_idx,:) + B0_i(:,log_idx)) - B0exp_i(:,log_idx);
                        bhatM_new(i,:) = reshape([mean(B0M_i,1),median(B0M_i,1),std(B0M_i,0,1),quantile(B0M_i,0.025,1),quantile(B0M_i,0.975,1)],1,[]);
                    end
                 else
                    bhat_new = zeros(NSdSim,5*EstimOpt.NVarA);
                    parfor i = 1:NSdSim
                        bhat_i = bhat_sim(:,i);
                        B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)', diag(bhat_i(EstimOpt.NVarA+1:EstimOpt.NVarA*2).^2), NSdSim);
                        %     b0v = bhat_i(EstimOpt.NVarA+1:end)';
                        %     VC = tril(ones(EstimOpt.NVarA));
                        %     VC(VC==1) = b0v;
                        %     VC = VC*VC';
                        %     B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)',VC,sim2);
                        B0_i(:,log_idx) = exp(B0_i(:,log_idx));
                        bhat_new(i,:) = [mean(B0_i),median(B0_i),std(B0_i), quantile(B0_i,0.025),quantile(B0_i,0.975)];
                    end
                 end

                Results.DistStats_Coef = reshape(median(bhat_new,1),[NVarA,5]);
                Results.DistStats_Std = reshape(std(bhat_new,[],1),[NVarA,5]);
                % by formula in every draw of the parameters: the moments of NSdSim simulated coefficients add their own variance
                Results.DistStats_Std(log_idx,[1 3]) = lognormalMomentsSE(bhat_sim(log_idx,:),bhat_sim(EstimOpt.NVarA+log_idx,:).^2);
                Results.DistStats_Q025 = reshape(quantile(bhat_new,0.025),[NVarA,5]);
                Results.DistStats_Q975 = reshape(quantile(bhat_new,0.975),[NVarA,5]);
                Results.DetailsA(log_idx,1) = exp(Results.DetailsA(log_idx,1) + Results.DetailsV(log_idx,1).^2./2); % We use analytical formula instead of simulated moment
                Results.DetailsA(log_idx,3:4) = [Results.DistStats_Std(log_idx,1),pv(Results.DetailsA(log_idx,1),Results.DistStats_Std(log_idx,1))];
                Results.DetailsV(log_idx,1) = ((exp(Results.DetailsV(log_idx,1).^2) - 1).*exp(2.*Results.bhat(log_idx) + Results.DetailsV(log_idx,1).^2)).^0.5; % We use analytical formula instead of simulated moment
                Results.DetailsV(log_idx,3:4) = [Results.DistStats_Std(log_idx,3),pv(Results.DetailsV(log_idx,1),Results.DistStats_Std(log_idx,3))];
                if EstimOpt.NVarM > 0
                    Results.DistStatsM_Coef = reshape(median(bhatM_new,1),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Std = reshape(std(bhatM_new,[],1),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Q025 = reshape(quantile(bhatM_new,0.025),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Q975 = reshape(quantile(bhatM_new,0.975),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    %                 Results.DetailsM(log_idx,1) = Results.DistStatsM_Coef(log_idx,1);
                    for m = 1:EstimOpt.NVarM
                        Results.DetailsM(log_idx,4*m-3) = exp(Results.DetailsA_underlying(log_idx,1) + Results.DetailsM(log_idx,4*m-3) + Results.DetailsV_underlying(log_idx,1).^2./2) - Results.DetailsA(log_idx,1); % We use analytical formula instead of simulated moments
                        Results.DetailsM(log_idx,4*m-1:4*m) = [Results.DistStatsM_Std(log_idx,1,m), pv(Results.DetailsM(log_idx,4*m-3), Results.DistStatsM_Std(log_idx,1,m))];
                    end
                end
            catch % theErrorInfo
                Results.DetailsA(log_idx,[1,3:4]) = NaN;
                Results.DetailsV(log_idx,[1,3:4]) = NaN;
            end
            if isfield(Results,'Weak'), Results = withoutSE(Results,EstimOpt,log_idx); end % importance sampling
        end
    end
    
    if sum(EstimOpt.Dist == 3) > 0
        Results.DetailsA(EstimOpt.Dist == 3,1) = exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang';
        Results.DetailsA(EstimOpt.Dist == 3,3:4) = [exp(Results.bhat(EstimOpt.Dist == 3)).*Results.std(EstimOpt.Dist == 3),pv(exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang',exp(Results.bhat(EstimOpt.Dist == 3)).*Results.std(EstimOpt.Dist == 3))];
        btmp = Results.bhat(NVarA+1:NVarA*2);
        stdx = zeros(sum(EstimOpt.Dist == 3),1);
        g = [exp(Results.bhat(EstimOpt.Dist == 3)),exp(btmp(EstimOpt.Dist == 3))];
        indx = find(EstimOpt.Dist == 3);
        for i = 1:sum(EstimOpt.Dist == 3)
            stdx(i) = sqrt(g(i,:)*Results.ihess([indx(i),indx(i)+NVarA],[indx(i),indx(i)+NVarA])*g(i,:)');
        end
        %Results.DetailsV(EstimOpt.Dist == 3,1) = exp(btmp(EstimOpt.Dist == 3));
        Results.DetailsV(EstimOpt.Dist == 3,1) = exp(btmp(EstimOpt.Dist == 3)) + exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang';
        %Results.DetailsV(EstimOpt.Dist == 3,3:4) = [stdx(EstimOpt.Dist == 3),pv(exp(btmp(EstimOpt.Dist == 3)),stdx(EstimOpt.Dist == 3))];
        Results.DetailsV(EstimOpt.Dist == 3,3:4) = [stdx,pv(exp(btmp(EstimOpt.Dist == 3))+ exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang',stdx)];
    end
    if sum(EstimOpt.Dist == 4) > 0
        Results.DetailsA(EstimOpt.Dist == 4,1) = exp(Results.bhat(EstimOpt.Dist == 4));
        Results.DetailsA(EstimOpt.Dist == 4,3:4) = [exp(Results.bhat(EstimOpt.Dist == 4)).*Results.std(EstimOpt.Dist == 4),pv(exp(Results.bhat(EstimOpt.Dist == 4)),exp(Results.bhat(EstimOpt.Dist == 4)).*Results.std(EstimOpt.Dist == 4))];
        btmp = Results.bhat(NVarA+1:NVarA*2);
        stdx = exp(btmp).*Results.std(NVarA+1:NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 4,1) = exp(btmp(EstimOpt.Dist == 4));
        Results.DetailsV(EstimOpt.Dist == 4,3:4) = [stdx(EstimOpt.Dist == 4),pv(exp(btmp(EstimOpt.Dist == 4)),stdx(EstimOpt.Dist == 4))];
    end
    if sum(EstimOpt.Dist == 5) > 0
        btmp = Results.bhat(NVarA+1:NVarA*2);
        stdx = 2*abs(btmp).*Results.std(NVarA+1:NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 5,1) = btmp(EstimOpt.Dist == 5).^2;
        Results.DetailsV(EstimOpt.Dist == 5,3:4) = [stdx(EstimOpt.Dist == 5),pv(btmp(EstimOpt.Dist == 5).^2,stdx(EstimOpt.Dist == 5))];
    end

    if sum(EstimOpt.Dist == 9) > 0  % parameters with Uni-Log distribution
        Results.DetailsA(EstimOpt.Dist == 9,1) = exp(Results.bhat(EstimOpt.Dist == 9));
        Results.DetailsA(EstimOpt.Dist == 9,3:4) = [exp(Results.bhat(EstimOpt.Dist == 9)).*Results.std(EstimOpt.Dist == 9), pv(exp(Results.bhat(EstimOpt.Dist == 9)), exp(Results.bhat(EstimOpt.Dist == 9)).*Results.std(EstimOpt.Dist == 9))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 9,1) = exp(btmp(EstimOpt.Dist == 9));
        Results.DetailsV(EstimOpt.Dist == 9,3:4) = [stdx(EstimOpt.Dist == 9),pv(exp(btmp(EstimOpt.Dist == 9)),stdx(EstimOpt.Dist == 9))];
    end

    if sum(EstimOpt.Dist == 10) > 0  % parameters with Pareto distribution
        Results.DetailsA(EstimOpt.Dist == 10,1) = exp(Results.bhat(EstimOpt.Dist == 10));
        Results.DetailsA(EstimOpt.Dist == 10,3:4) = [exp(Results.bhat(EstimOpt.Dist == 10)).*Results.std(EstimOpt.Dist == 10), pv(exp(Results.bhat(EstimOpt.Dist == 10)), exp(Results.bhat(EstimOpt.Dist == 10)).*Results.std(EstimOpt.Dist == 10))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 10,1) = exp(btmp(EstimOpt.Dist == 10));
        Results.DetailsV(EstimOpt.Dist == 10,3:4) = [stdx(EstimOpt.Dist == 10),pv(exp(btmp(EstimOpt.Dist == 10)),stdx(EstimOpt.Dist == 10))];
    end
    
    if sum(EstimOpt.Dist == 11) > 0  % parameters with Lomax distribution
        Results.DetailsA(EstimOpt.Dist == 11,1) = exp(Results.bhat(EstimOpt.Dist == 11));
        Results.DetailsA(EstimOpt.Dist == 11,3:4) = [exp(Results.bhat(EstimOpt.Dist == 11)).*Results.std(EstimOpt.Dist == 11), pv(exp(Results.bhat(EstimOpt.Dist == 11)), exp(Results.bhat(EstimOpt.Dist == 11)).*Results.std(EstimOpt.Dist == 11))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 11,1) = exp(btmp(EstimOpt.Dist == 11));
        Results.DetailsV(EstimOpt.Dist == 11,3:4) = [stdx(EstimOpt.Dist == 11),pv(exp(btmp(EstimOpt.Dist == 11)),stdx(EstimOpt.Dist == 11))];
    end
    
    if sum(EstimOpt.Dist == 12) > 0  % parameters with Logistic distribution
        Results.DetailsA(EstimOpt.Dist == 12,1) = exp(Results.bhat(EstimOpt.Dist == 12));
        Results.DetailsA(EstimOpt.Dist == 12,3:4) = [exp(Results.bhat(EstimOpt.Dist == 12)).*Results.std(EstimOpt.Dist == 12), pv(exp(Results.bhat(EstimOpt.Dist == 12)), exp(Results.bhat(EstimOpt.Dist == 12)).*Results.std(EstimOpt.Dist == 12))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 12,1) = exp(btmp(EstimOpt.Dist == 12));
        Results.DetailsV(EstimOpt.Dist == 12,3:4) = [stdx(EstimOpt.Dist == 12),pv(exp(btmp(EstimOpt.Dist == 12)),stdx(EstimOpt.Dist == 12))];
    end
    
    if sum(EstimOpt.Dist == 13) > 0  % parameters with Log-Logistic distribution
        Results.DetailsA(EstimOpt.Dist == 13,1) = exp(Results.bhat(EstimOpt.Dist == 13));
        Results.DetailsA(EstimOpt.Dist == 13,3:4) = [exp(Results.bhat(EstimOpt.Dist == 13)).*Results.std(EstimOpt.Dist == 13), pv(exp(Results.bhat(EstimOpt.Dist == 13)), exp(Results.bhat(EstimOpt.Dist == 13)).*Results.std(EstimOpt.Dist == 13))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 13,1) = exp(btmp(EstimOpt.Dist == 13));
        Results.DetailsV(EstimOpt.Dist == 13,3:4) = [stdx(EstimOpt.Dist == 13),pv(exp(btmp(EstimOpt.Dist == 13)),stdx(EstimOpt.Dist == 13))];
    end
    
    if sum(EstimOpt.Dist == 14) > 0  % parameters with Gumbel distribution
        Results.DetailsA(EstimOpt.Dist == 14,1) = exp(Results.bhat(EstimOpt.Dist == 14));
        Results.DetailsA(EstimOpt.Dist == 14,3:4) = [exp(Results.bhat(EstimOpt.Dist == 14)).*Results.std(EstimOpt.Dist == 14), pv(exp(Results.bhat(EstimOpt.Dist == 14)), exp(Results.bhat(EstimOpt.Dist == 14)).*Results.std(EstimOpt.Dist == 14))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 14,1) = exp(btmp(EstimOpt.Dist == 14));
        Results.DetailsV(EstimOpt.Dist == 14,3:4) = [stdx(EstimOpt.Dist == 14),pv(exp(btmp(EstimOpt.Dist == 14)),stdx(EstimOpt.Dist == 14))];
    end   
    
    if sum(EstimOpt.Dist == 15) > 0  % parameters with Cauchy distribution
        Results.DetailsA(EstimOpt.Dist == 15,1) = exp(Results.bhat(EstimOpt.Dist == 15));
        Results.DetailsA(EstimOpt.Dist == 15,3:4) = [exp(Results.bhat(EstimOpt.Dist == 15)).*Results.std(EstimOpt.Dist == 15), pv(exp(Results.bhat(EstimOpt.Dist == 15)), exp(Results.bhat(EstimOpt.Dist == 15)).*Results.std(EstimOpt.Dist == 15))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        Results.DetailsV(EstimOpt.Dist == 15,1) = exp(btmp(EstimOpt.Dist == 15));
        Results.DetailsV(EstimOpt.Dist == 15,3:4) = [stdx(EstimOpt.Dist == 15),pv(exp(btmp(EstimOpt.Dist == 15)),stdx(EstimOpt.Dist == 15))];
    end
    if sum(EstimOpt.Dist == 16) > 0  % parameters with Rayleigh distribution
        Results.DetailsA(EstimOpt.Dist == 16,1) = exp(Results.bhat(EstimOpt.Dist == 16));
        Results.DetailsA(EstimOpt.Dist == 16,3:4) = [exp(Results.bhat(EstimOpt.Dist == 16)).*Results.std(EstimOpt.Dist == 16), pv(exp(Results.bhat(EstimOpt.Dist == 16)), exp(Results.bhat(EstimOpt.Dist == 16)).*Results.std(EstimOpt.Dist == 16))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        %Results.DetailsV(EstimOpt.Dist == 16,1) = exp(btmp(EstimOpt.Dist == 16));
        %Results.DetailsV(EstimOpt.Dist == 16,3:4) = ...
            %[stdx(EstimOpt.Dist == 16),pv(exp(btmp(EstimOpt.Dist == 16)),stdx(EstimOpt.Dist == 16))];
    end
    if sum(EstimOpt.Dist == 17) > 0  % parameters with Exponential distribution
        Results.DetailsA(EstimOpt.Dist == 17,1) = exp(Results.bhat(EstimOpt.Dist == 17));
        Results.DetailsA(EstimOpt.Dist == 17,3:4) = [exp(Results.bhat(EstimOpt.Dist == 17)).*Results.std(EstimOpt.Dist == 17), pv(exp(Results.bhat(EstimOpt.Dist == 17)), exp(Results.bhat(EstimOpt.Dist == 17)).*Results.std(EstimOpt.Dist == 17))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        stdx = exp(btmp).*Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*2);
        %Results.DetailsV(EstimOpt.Dist == 17,1) = exp(btmp(EstimOpt.Dist == 17));
        %Results.DetailsV(EstimOpt.Dist == 17,3:4) = ...
            %[stdx(EstimOpt.Dist == 17),pv(exp(btmp(EstimOpt.Dist == 17)),stdx(EstimOpt.Dist == 17))];
    end
    
    Results.R = [Results.DetailsA,Results.DetailsV];
    if EstimOpt.NVarM > 0
        Results.R = [Results.R,Results.DetailsM];
    end
    if EstimOpt.NVarNLT > 0
        Results.DetailsNLT = [];
        for i=1:EstimOpt.NVarNLT
            Results.DetailsNLT(i,1) = Results.bhat(NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+i);
            Results.DetailsNLT(i,3:4) = [Results.std(NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+i),pv(Results.bhat(NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+i),Results.std(NVarA*(2+EstimOpt.NVarM)+EstimOpt.NVarS+i))];
        end
        Results.DetailsNLT0 = NaN(NVarA,4);
        Results.DetailsNLT0(EstimOpt.NLTVariables,:) = Results.DetailsNLT;
        Results.R = [Results.R,Results.DetailsNLT0];
    end
    if EstimOpt.Johnson > 0
        Results.ResultsJ = NaN(NVarA,8);
        % Location parameters
        Results.DetailsJL(:,1) = Results.bhat((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson));
        Results.DetailsJL(:,3) = Results.std((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson));
        Results.DetailsJL(:,4) = pv(Results.bhat((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson)),Results.std((end - 2*EstimOpt.Johnson+1):(end - EstimOpt.Johnson)));
        % Scale parameters
        Results.DetailsJS(:,1) = exp(Results.bhat((end-EstimOpt.Johnson+1):end));
        Results.DetailsJS(:,3) = exp(Results.bhat((end-EstimOpt.Johnson+1):end)).*Results.std((end-EstimOpt.Johnson+1):end);
        Results.DetailsJS(:,4) = pv(exp(Results.bhat((end-EstimOpt.Johnson+1):end)),exp(Results.bhat((end-EstimOpt.Johnson+1):end)).*Results.std((end-EstimOpt.Johnson+1):end));
        Results.ResultsJ(EstimOpt.Dist > 4 & EstimOpt.Dist <= 7,1:4) = Results.DetailsJL;
        Results.ResultsJ(EstimOpt.Dist > 4 & EstimOpt.Dist <= 7,5:8) = Results.DetailsJS;
        Results.R = [Results.R,Results.ResultsJ];
    end
    if EstimOpt.NVarS > 0
        Results.DetailsS = [];
        for i=1:EstimOpt.NVarS
            Results.DetailsS(i,1) = Results.bhat(NVarA*(2+EstimOpt.NVarM)+i);
            Results.DetailsS(i,3:4) = [Results.std(NVarA*(2+EstimOpt.NVarM)+i),pv(Results.bhat(NVarA*(2+EstimOpt.NVarM)+i),Results.std(NVarA*(2+EstimOpt.NVarM)+i))];
        end
        DetailsS0 = NaN(EstimOpt.NVarS,4);
        DetailsS0(1:EstimOpt.NVarS,1:4) = Results.DetailsS;
        
        if EstimOpt.NVarS <= NVarA % will not work if NVarS > NVarA
            Results.R = [Results.R;[DetailsS0,NaN(size(DetailsS0,1),size(Results.R,2)-size(DetailsS0,2))]];
        end
    end
    
elseif EstimOpt.FullCov == 1
    Results.DetailsA(1:NVarA,1) = Results.bhat(1:NVarA);
    Results.DetailsA(1:NVarA,3:4) = [Results.std(1:NVarA),pv(Results.bhat(1:NVarA),Results.std(1:NVarA))];
    [Results.DetailsV,Results.LatentCorrelations] = sdtri(Results.bhat(NVarA+1:NVarA*(NVarA+3)/2),Results.ihess(NVarA+1:NVarA*(NVarA+3)/2,NVarA+1:NVarA*(NVarA+3)/2),EstimOpt);
    [Results.DetailsV,Results.LatentCorrelations] = importance_weak(Results.DetailsV,Results.LatentCorrelations,Results,EstimOpt);
    Results.DetailsV = [Results.DetailsV(:,1),zeros(NVarA,1),Results.DetailsV(:,2:3)];
    
    if EstimOpt.NVarM > 0
        Results.DetailsM = [];
        for i=1:EstimOpt.NVarM
            Results.DetailsM(1:EstimOpt.NVarA, 4*i-3) = Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i));
            Results.DetailsM(1:EstimOpt.NVarA, 4*i-1:4*i) = [Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)), pv(Results.bhat(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)), Results.std(EstimOpt.NVarA*(EstimOpt.NVarA/2+0.5+i)+1:EstimOpt.NVarA*(EstimOpt.NVarA/2+1.5+i)))];
        end
    end
   
    if isfield(EstimOpt,'EffectiveMoments') && EstimOpt.EffectiveMoments == 1
        if any(EstimOpt.Dist == 1) %     transform normal to lognormal for display (simulation):
            Results.DetailsA_underlying = Results.DetailsA;
            Results.DetailsV_underlying = Results.DetailsV;
            if EstimOpt.NVarM > 0
                Results.DetailsM_underlying = Results.DetailsM;
            end
            log_idx = find(EstimOpt.Dist==1);
            try % in case Results.ihess is not positive semidefinite (avoid mvnrnd error)
                bhat_sim = mvnrnd(Results.bhat,Results.ihess,NSdSim)';
                if EstimOpt.NVarM > 0
                    BM_i = permute(reshape(bhat_sim(EstimOpt.NVarA+sum(1:EstimOpt.NVarA)+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA)+EstimOpt.NVarA*EstimOpt.NVarM,:),[EstimOpt.NVarA,EstimOpt.NVarM,NSdSim]),[3,1,2]);
                    bhat_new = zeros(NSdSim,5*EstimOpt.NVarA);
                    bhatM_new = zeros(NSdSim,5*EstimOpt.NVarA*EstimOpt.NVarM);
                    parfor i = 1:NSdSim
                        bhat_i = bhat_sim(:,i);
                        b0v = bhat_i(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA))';
                        VC = tril(ones(EstimOpt.NVarA));
                        VC(VC == 1) = b0v;
                        VC = VC*VC';
                        B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)',VC,NSdSim);
                        B0exp_i = B0_i;
                        B0exp_i(:,log_idx) = exp(B0exp_i(:,log_idx));
                        bhat_new(i,:) = [mean(B0exp_i),median(B0exp_i), std(B0exp_i),quantile(B0exp_i,0.025), quantile(B0exp_i,0.975)];
                        
                        B0M_i = repmat(BM_i(i,:,:),[NSdSim,1,1]); % effects of the covariates in this draw of the parameters
                        B0M_i(:,log_idx,:) = exp(B0M_i(:,log_idx,:) + B0_i(:,log_idx)) - B0exp_i(:,log_idx);
                        bhatM_new(i,:) = reshape([mean(B0M_i,1),median(B0M_i,1),std(B0M_i,0,1),quantile(B0M_i,0.025,1),quantile(B0M_i,0.975,1)],1,[]);
                    end
                else
                    bhat_new = zeros(NSdSim,5*EstimOpt.NVarA);
                    parfor i = 1:NSdSim
                        bhat_i = bhat_sim(:,i);
                        %             B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)',diag(bhat_i(EstimOpt.NVarA+1:EstimOpt.NVarA*2).^2),NSdSim);
                        b0v = bhat_i(EstimOpt.NVarA+1:EstimOpt.NVarA+sum(1:EstimOpt.NVarA))';
                        VC = tril(ones(EstimOpt.NVarA));
                        VC(VC == 1) = b0v;
                        VC = VC*VC';
                        B0_i = mvnrnd(bhat_i(1:EstimOpt.NVarA)',VC,NSdSim);
                        B0_i(:,log_idx) = exp(B0_i(:,log_idx));
                        bhat_new(i,:) = [mean(B0_i),median(B0_i),std(B0_i), quantile(B0_i,0.025),quantile(B0_i,0.975)];
                    end
                end
                
                Results.DistStats_Coef = reshape(median(bhat_new,1),[NVarA,5]);
                Results.DistStats_Std = reshape(std(bhat_new,[],1),[NVarA,5]);
                % by formula in every draw of the parameters: the moments of NSdSim simulated coefficients add their own variance
                [row,~] = find(tril(ones(EstimOpt.NVarA))); % row of each element of the Cholesky factor
                Results.DistStats_Std(log_idx,[1 3]) = lognormalMomentsSE(bhat_sim(log_idx,:),double(log_idx(:) == row')*bhat_sim(EstimOpt.NVarA+(1:numel(row)),:).^2);
                Results.DistStats_Q025 = reshape(quantile(bhat_new,0.025),[NVarA,5]);
                Results.DistStats_Q975 = reshape(quantile(bhat_new,0.975),[NVarA,5]);
                Results.DetailsA(log_idx,1) = exp(Results.DetailsA(log_idx,1) + Results.DetailsV(log_idx,1).^2./2); % We use analytical formula instead of simulated moment
                Results.DetailsA(log_idx,3:4) = [Results.DistStats_Std(log_idx,1),pv(Results.DetailsA(log_idx,1),Results.DistStats_Std(log_idx,1))];
                Results.DetailsV(log_idx,1) = ((exp(Results.DetailsV(log_idx,1).^2) - 1).*exp(2.*Results.bhat(log_idx) + Results.DetailsV(log_idx,1).^2)).^0.5; % We use analytical formula instead of simulated moment
                Results.DetailsV(log_idx,3:4) = [Results.DistStats_Std(log_idx,3),pv(Results.DetailsV(log_idx,1),Results.DistStats_Std(log_idx,3))];
                if EstimOpt.NVarM > 0
                    Results.DistStatsM_Coef = reshape(median(bhatM_new,1),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Std = reshape(std(bhatM_new,[],1),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Q025 = reshape(quantile(bhatM_new,0.025),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    Results.DistStatsM_Q975 = reshape(quantile(bhatM_new,0.975),[EstimOpt.NVarA,5,EstimOpt.NVarM]);
                    %                 Results.DetailsM(log_idx,1) = Results.DistStatsM_Coef(log_idx,1);
                    for m = 1:EstimOpt.NVarM
                        Results.DetailsM(log_idx,4*m-3) = exp(Results.DetailsA_underlying(log_idx,1) + Results.DetailsM(log_idx,4*m-3) + Results.DetailsV_underlying(log_idx,1).^2./2) - Results.DetailsA(log_idx,1); % We use analytical formula instead of simulated moments
                        Results.DetailsM(log_idx,4*m-1:4*m) = [Results.DistStatsM_Std(log_idx,1,m), pv(Results.DetailsM(log_idx,4*m-3), Results.DistStatsM_Std(log_idx,1,m))];
                    end
                end
            catch % theErrorInfo
                Results.DetailsA(log_idx,[1,3:4]) = NaN;
                Results.DetailsV(log_idx,[1,3:4]) = NaN;
            end
            if isfield(Results,'Weak'), Results = withoutSE(Results,EstimOpt,log_idx); end % importance sampling
        end
    end
    if sum(EstimOpt.Dist == 3) > 0
        Results.DetailsA(EstimOpt.Dist == 3,1) = exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang';
        Results.DetailsA(EstimOpt.Dist == 3,3:4) = [exp(Results.bhat(EstimOpt.Dist == 3)).*Results.std(EstimOpt.Dist == 3),pv(exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang',exp(Results.bhat(EstimOpt.Dist == 3)).*Results.std(EstimOpt.Dist == 3))];
        btmp = Results.bhat(NVarA+1:NVarA*(NVarA-1)/2+2*NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = zeros(sum(EstimOpt.Dist == 3),1);
        g = [exp(Results.bhat(EstimOpt.Dist == 3)),exp(btmp(EstimOpt.Dist == 3))];
        indx = find(EstimOpt.Dist == 3);
        DiagIndex = EstimOpt.DiagIndex(EstimOpt.Dist == 3);
        for i = 1:sum(EstimOpt.Dist == 3)
            stdx(i) = sqrt(g(i,:)*Results.ihess([indx(i),DiagIndex(i)+NVarA],[indx(i),DiagIndex(i)+NVarA])*g(i,:)');
        end
        Results.DetailsV(EstimOpt.Dist == 3,1) = exp(btmp(EstimOpt.Dist == 3)) + exp(Results.bhat(EstimOpt.Dist == 3)) + EstimOpt.Triang';
        Results.DetailsV(EstimOpt.Dist == 3,3:4) = [stdx,pv(exp(btmp(EstimOpt.Dist == 3))+exp(Results.bhat(EstimOpt.Dist == 3))+EstimOpt.Triang',stdx)];
    end
    if sum(EstimOpt.Dist == 4) > 0
        Results.DetailsA(EstimOpt.Dist == 4,1) = exp(Results.bhat(EstimOpt.Dist == 4));
        Results.DetailsA(EstimOpt.Dist == 4,3:4) = [exp(Results.bhat(EstimOpt.Dist == 4)).*Results.std(EstimOpt.Dist == 4),pv(exp(Results.bhat(EstimOpt.Dist == 4)),exp(Results.bhat(EstimOpt.Dist == 4)).*Results.std(EstimOpt.Dist == 4))];
        btmp = Results.bhat(NVarA+1:NVarA*(NVarA-1)/2+2*NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(NVarA+1:NVarA*(NVarA-1)/2+2*NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 4,1) = exp(btmp(EstimOpt.Dist == 4));
        Results.DetailsV(EstimOpt.Dist == 4,3:4) = [stdx(EstimOpt.Dist == 4),pv(exp(btmp(EstimOpt.Dist == 4)),stdx(EstimOpt.Dist == 4))];
    end
    if sum(EstimOpt.Dist == 5) > 0
        btmp = Results.bhat(NVarA+1:NVarA*(NVarA-1)/2+2*NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdtmp = Results.std(NVarA+1:NVarA*(NVarA-1)/2+2*NVarA);
        stdtmp = stdtmp(EstimOpt.DiagIndex);
        Results.DetailsV(EstimOpt.Dist == 5,1) = btmp(EstimOpt.Dist == 5).^2;
        Results.DetailsV(EstimOpt.Dist == 5,3:4) = [2*abs(btmp(EstimOpt.Dist == 5)).*stdtmp(EstimOpt.Dist == 5),pv(btmp(EstimOpt.Dist == 5).^2,2*abs(btmp(EstimOpt.Dist == 5)).*stdtmp(EstimOpt.Dist == 5))];
    end
    
    if sum(EstimOpt.Dist == 9) > 0
        Results.DetailsA(EstimOpt.Dist == 9,1) = exp(Results.bhat(EstimOpt.Dist == 9));
        Results.DetailsA(EstimOpt.Dist == 9,3:4) = [exp(Results.bhat(EstimOpt.Dist == 9)).*Results.std(EstimOpt.Dist == 9), pv(exp(Results.bhat(EstimOpt.Dist == 9)), exp(Results.bhat(EstimOpt.Dist == 9)).*Results.std(EstimOpt.Dist == 9))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 9,1) = exp(btmp(EstimOpt.Dist == 9));
        Results.DetailsV(EstimOpt.Dist == 9,3:4) = [stdx(EstimOpt.Dist == 9),pv(exp(btmp(EstimOpt.Dist == 9)),stdx(EstimOpt.Dist == 9))];
    end
    if sum(EstimOpt.Dist == 10) > 0
        Results.DetailsA(EstimOpt.Dist == 10,1) = exp(Results.bhat(EstimOpt.Dist == 10));
        Results.DetailsA(EstimOpt.Dist == 10,3:4) = [exp(Results.bhat(EstimOpt.Dist == 10)).*Results.std(EstimOpt.Dist == 10), pv(exp(Results.bhat(EstimOpt.Dist == 10)), exp(Results.bhat(EstimOpt.Dist == 10)).*Results.std(EstimOpt.Dist == 10))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 10,1) = exp(btmp(EstimOpt.Dist == 10));
        Results.DetailsV(EstimOpt.Dist == 10,3:4) = [stdx(EstimOpt.Dist == 10),pv(exp(btmp(EstimOpt.Dist == 10)),stdx(EstimOpt.Dist == 10))];
    end    
    if sum(EstimOpt.Dist == 11) > 0
        Results.DetailsA(EstimOpt.Dist == 11,1) = exp(Results.bhat(EstimOpt.Dist == 11));
        Results.DetailsA(EstimOpt.Dist == 11,3:4) = [exp(Results.bhat(EstimOpt.Dist == 11)).*Results.std(EstimOpt.Dist == 11), pv(exp(Results.bhat(EstimOpt.Dist == 11)), exp(Results.bhat(EstimOpt.Dist == 11)).*Results.std(EstimOpt.Dist == 11))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 11,1) = exp(btmp(EstimOpt.Dist == 11));
        Results.DetailsV(EstimOpt.Dist == 11,3:4) = [stdx(EstimOpt.Dist == 11),pv(exp(btmp(EstimOpt.Dist == 11)),stdx(EstimOpt.Dist == 11))];
    end
    if sum(EstimOpt.Dist == 12) > 0
        Results.DetailsA(EstimOpt.Dist == 12,1) = exp(Results.bhat(EstimOpt.Dist == 12));
        Results.DetailsA(EstimOpt.Dist == 12,3:4) = [exp(Results.bhat(EstimOpt.Dist == 12)).*Results.std(EstimOpt.Dist == 12), pv(exp(Results.bhat(EstimOpt.Dist == 12)), exp(Results.bhat(EstimOpt.Dist == 12)).*Results.std(EstimOpt.Dist == 12))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 12,1) = exp(btmp(EstimOpt.Dist == 12));
        Results.DetailsV(EstimOpt.Dist == 12,3:4) = [stdx(EstimOpt.Dist == 12),pv(exp(btmp(EstimOpt.Dist == 12)),stdx(EstimOpt.Dist == 12))];
    end
    if sum(EstimOpt.Dist == 13) > 0
        Results.DetailsA(EstimOpt.Dist == 13,1) = exp(Results.bhat(EstimOpt.Dist == 13));
        Results.DetailsA(EstimOpt.Dist == 13,3:4) = [exp(Results.bhat(EstimOpt.Dist == 13)).*Results.std(EstimOpt.Dist == 13), pv(exp(Results.bhat(EstimOpt.Dist == 13)), exp(Results.bhat(EstimOpt.Dist == 13)).*Results.std(EstimOpt.Dist == 13))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 13,1) = exp(btmp(EstimOpt.Dist == 13));
        Results.DetailsV(EstimOpt.Dist == 13,3:4) = [stdx(EstimOpt.Dist == 13),pv(exp(btmp(EstimOpt.Dist == 13)),stdx(EstimOpt.Dist == 13))];
    end
    if sum(EstimOpt.Dist == 14) > 0
        Results.DetailsA(EstimOpt.Dist == 14,1) = exp(Results.bhat(EstimOpt.Dist == 14));
        Results.DetailsA(EstimOpt.Dist == 14,3:4) = [exp(Results.bhat(EstimOpt.Dist == 14)).*Results.std(EstimOpt.Dist == 14), pv(exp(Results.bhat(EstimOpt.Dist == 14)), exp(Results.bhat(EstimOpt.Dist == 14)).*Results.std(EstimOpt.Dist == 14))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 14,1) = exp(btmp(EstimOpt.Dist == 14));
        Results.DetailsV(EstimOpt.Dist == 14,3:4) = [stdx(EstimOpt.Dist == 14),pv(exp(btmp(EstimOpt.Dist == 14)),stdx(EstimOpt.Dist == 14))];
    end
    if sum(EstimOpt.Dist == 15) > 0
        Results.DetailsA(EstimOpt.Dist == 15,1) = exp(Results.bhat(EstimOpt.Dist == 15));
        Results.DetailsA(EstimOpt.Dist == 15,3:4) = [exp(Results.bhat(EstimOpt.Dist == 15)).*Results.std(EstimOpt.Dist == 15), pv(exp(Results.bhat(EstimOpt.Dist == 15)), exp(Results.bhat(EstimOpt.Dist == 15)).*Results.std(EstimOpt.Dist == 15))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        Results.DetailsV(EstimOpt.Dist == 15,1) = exp(btmp(EstimOpt.Dist == 15));
        Results.DetailsV(EstimOpt.Dist == 15,3:4) = [stdx(EstimOpt.Dist == 15),pv(exp(btmp(EstimOpt.Dist == 15)),stdx(EstimOpt.Dist == 15))];
    end
    if sum(EstimOpt.Dist == 16) > 0
        Results.DetailsA(EstimOpt.Dist == 16,1) = exp(Results.bhat(EstimOpt.Dist == 16));
        Results.DetailsA(EstimOpt.Dist == 16,3:4) = [exp(Results.bhat(EstimOpt.Dist == 16)).*Results.std(EstimOpt.Dist == 16), pv(exp(Results.bhat(EstimOpt.Dist == 16)), exp(Results.bhat(EstimOpt.Dist == 16)).*Results.std(EstimOpt.Dist == 16))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        %Results.DetailsV(EstimOpt.Dist == 16,1) = exp(btmp(EstimOpt.Dist == 16));
        %Results.DetailsV(EstimOpt.Dist == 16,3:4) = ...
            %[stdx(EstimOpt.Dist == 16),pv(exp(btmp(EstimOpt.Dist == 16)),stdx(EstimOpt.Dist == 16))];
    end
    if sum(EstimOpt.Dist == 17) > 0
        Results.DetailsA(EstimOpt.Dist == 17,1) = exp(Results.bhat(EstimOpt.Dist == 17));
        Results.DetailsA(EstimOpt.Dist == 17,3:4) = [exp(Results.bhat(EstimOpt.Dist == 17)).*Results.std(EstimOpt.Dist == 17), pv(exp(Results.bhat(EstimOpt.Dist == 17)), exp(Results.bhat(EstimOpt.Dist == 17)).*Results.std(EstimOpt.Dist == 17))];
        btmp = Results.bhat(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        btmp = btmp(EstimOpt.DiagIndex);
        stdx = Results.std(EstimOpt.NVarA+1:EstimOpt.NVarA*(EstimOpt.NVarA-1)/2+2*EstimOpt.NVarA);
        stdx = stdx(EstimOpt.DiagIndex);
        stdx = exp(btmp).*stdx;
        %Results.DetailsV(EstimOpt.Dist == 17,1) = exp(btmp(EstimOpt.Dist == 17));
        %Results.DetailsV(EstimOpt.Dist == 17,3:4) = ...
            %[stdx(EstimOpt.Dist == 17),pv(exp(btmp(EstimOpt.Dist == 17)),stdx(EstimOpt.Dist == 17))];
    end

    Results.R = [Results.DetailsA,Results.DetailsV];
    if EstimOpt.NVarM > 0
%         Results.DetailsM = [];
        Results.R = [Results.R,Results.DetailsM];
    end
    if EstimOpt.NVarNLT > 0
        Results.DetailsNLT = [];
        for i=1:EstimOpt.NVarNLT
            Results.DetailsNLT(i,1) = Results.bhat(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+i);
            Results.DetailsNLT(i,3:4) = [Results.std(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+i),pv(Results.bhat(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+i),Results.std(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+EstimOpt.NVarS+i))];
        end
        Results.DetailsNLT0 = NaN(NVarA,4);
        Results.DetailsNLT0(EstimOpt.NLTVariables,:) = Results.DetailsNLT;
        Results.R = [Results.R,Results.DetailsNLT0];
    end
    if EstimOpt.Johnson > 0
        Results.ResultsJ = NaN(NVarA,8);
        % Location parameters
        Results.DetailsJL(:,1) = Results.bhat((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson));
        Results.DetailsJL(:,3) = Results.std((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson));
        Results.DetailsJL(:,4) = pv(Results.bhat((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson)),Results.std((end-2*EstimOpt.Johnson+1):(end-EstimOpt.Johnson)));
        % Scale parameters
        Results.DetailsJS(:,1) = exp(Results.bhat((end-EstimOpt.Johnson+1):end));
        Results.DetailsJS(:,3) = exp(Results.bhat((end-EstimOpt.Johnson+1):end)).*Results.std((end-EstimOpt.Johnson+1):end);
        Results.DetailsJS(:,4) = pv(exp(Results.bhat((end - EstimOpt.Johnson+1):end)),exp(Results.bhat((end-EstimOpt.Johnson+1):end)).*Results.std((end-EstimOpt.Johnson+1):end));
        Results.ResultsJ(EstimOpt.Dist > 4 & EstimOpt.Dist <= 7,1:4) = Results.DetailsJL;
        Results.ResultsJ(EstimOpt.Dist > 4 & EstimOpt.Dist <= 7,5:8) = Results.DetailsJS;
        Results.R = [Results.R,Results.ResultsJ];
    end
    if EstimOpt.NVarS > 0
        Results.DetailsS = [];
        for i=1:EstimOpt.NVarS
            Results.DetailsS(i,1) = Results.bhat(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+i);
            Results.DetailsS(i,3:4) = [Results.std(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+i),pv(Results.bhat(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+i),Results.std(NVarA*(NVarA/2+1.5+EstimOpt.NVarM)+i))];
        end
        DetailsS0 = NaN(EstimOpt.NVarS,4);
        DetailsS0(1:EstimOpt.NVarS,1:4) = Results.DetailsS;
        if EstimOpt.NVarS <= NVarA % will not work if NVarS > NVarA
            Results.R = [Results.R;[DetailsS0,NaN(size(DetailsS0,1),size(Results.R,2)-size(DetailsS0,2))]];
        end
    end
    Results.chol = [Results.bhat(NVarA+1:NVarA*(NVarA/2+1.5)),Results.std(NVarA+1:NVarA*(NVarA/2+1.5)),pv(Results.bhat(NVarA+1:NVarA*(NVarA/2+1.5)),Results.std(NVarA+1:NVarA*(NVarA/2+1.5)))];
    Results.DetailsVcov = tril(ones(NVarA));
    choltmp = Results.chol(:,1);

    if sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17) > 0
        choltmp(EstimOpt.DiagIndex(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17)) = 1;
    end
    Results.DetailsVcov(Results.DetailsVcov == 1) = choltmp;
    if sum(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17) > 0
        choltmp = sqrt(sum(Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17,:).^2,2));
        Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17,:) = Results.DetailsVcov(EstimOpt.Dist >= 3 & EstimOpt.Dist <= 5 | EstimOpt.Dist == 9 | EstimOpt.Dist == 10 | EstimOpt.Dist == 11 | EstimOpt.Dist == 12 | EstimOpt.Dist == 13 | EstimOpt.Dist == 14 | EstimOpt.Dist == 15 | EstimOpt.Dist == 16 | EstimOpt.Dist == 17,:)./choltmp(:,ones(1,EstimOpt.NVarA));
    end

    Results.DetailsVcov = Results.DetailsVcov*Results.DetailsVcov';
    Results.DetailsVcor = corrcov(Results.DetailsVcov);
end
if ~isempty(EstimOpt.ExpB)
    Results.bhat = estimated.bhat;
    Results.std = estimated.std;
    Results.ihess = estimated.ihess;
end

if NVarSpike > 0
    [Results,SpikeTail] = spikeResults(Results,Results_old,EstimOpt,INPUT,NVar,Starts);
end

EstimOpt.params = numel(Results.bhat) - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1);
if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    LL0 = Results_old.MNL0.LL;
else
    LL0 = NaN; % no constants-only MNL in Results_old (DataCleanDCE returns it): the estimates are kept, the fit statistics are left out below
end
Results.stats = [Results.LL;LL0;1-Results.LL/LL0;R2;((2*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

%File Output
Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;
Results.INPUT = INPUT;
Results.Dist = transpose(EstimOpt.Dist);
EstimOpt.JSNVariables = find(EstimOpt.Dist > 4 & EstimOpt.Dist <= 7);


%% Tworzebnie templatek do printu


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

if EstimOpt.NVarNLT > 0
    Template1 = [Template1,'DetailsNLT0'];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'DetailsNLT0'};
    Template2 = [Template2;Temp];
    if EstimOpt.NLTType == 1
        Heads.DetailsNLT0 = {'Box-Cox transformation parameters';'tb'};
    elseif EstimOpt.NLTType == 2
        Heads.DetailsNLT0 = {'Yeo-Johnson transformation parameters';'tb'};
    end
end

if EstimOpt.Johnson > 0
    Heads.ResultsJ = {'Johnson location parameters';'Johnson scale parameters';'tb'}; %heads need to be written vertically
    Template1 = [Template1,'ResultsJ'];
    Temp = cell(1,size(Template2,2));
    Temp(1,1) = {'ResultsJ'};
    Template2 = [Template2;Temp];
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
    ST = {'DetailsS'};
end


if NVarSpike > 0
    Template1{end+1,1} = 'DetailsSpike';
    Template2{end+1,1} = 'DetailsSpike';
    Names.DetailsSpike = EstimOpt.NamesA(EstimOpt.Spike == 1);
    Heads.DetailsSpike = {'Probability masses';'tb'};
    ST{end+1} = 'DetailsSpike';
    EstimOpt.NoSigRows.DetailsSpike = Inf; % a mass of zero is on the boundary: no stars, see the LR test
end

if EstimOpt.FullCov
    pairs = Results.LatentCorrelations;
    normal = ismember(EstimOpt.Dist(:),[0 1]);
    show = normal(pairs(:,1)) & normal(pairs(:,2));
    if any(show)
        Results.DetailsCor = [pairs(show,3),zeros(nnz(show),1),pairs(show,4:5)];
        names = string(EstimOpt.NamesA(:));
        Names.DetailsCor = cellstr(names(pairs(show,1))+" / "+names(pairs(show,2)));
        Heads.DetailsCor = {'Latent correlations';'tb'};
        Template1{end+1,1} = 'DetailsCor';
        Template2{end+1,1} = 'DetailsCor';
        ST{end+1} = 'DetailsCor';
    end
end

%% Tworzenie naglowka


Head = cell(1,2);
if EstimOpt.FullCov == 0
    Head(1,1) = {'MXL (no correlations)'};
    EstimOpt.OutputModelName = 'MXL_d'; % in the name of the results file, as GMXL_d, LCMXL_d, HMXL_d
else
    Head(1,1) = {'MXL (with correlations)'}; if isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated), Head{1,1} = sprintf('MXL (with correlations of %d of %d coefficients)',nnz(EstimOpt.Correlated),nnz(EstimOpt.Dist ~= -1)); end
    EstimOpt.OutputModelName = 'MXL';
end
if NVarSpike > 0
    Head{1,1} = [Head{1,1}(1:end-1),', probability masses)'];
    EstimOpt.OutputModelName = [EstimOpt.OutputModelName,'_spike'];
end
if isfield(Results,'NDraws'), EstimOpt.OutputModelName = [EstimOpt.OutputModelName,'_IS']; end

if EstimOpt.WTP_space > 0
    Head(1,2) = {'in WTP-space'};
else
    Head(1,2) = {'in preference-space'};
end


%% Tworzenie stopki


Tail = cell(17,2);
Tail(2,1) = {'Model diagnostics'};
Tail(3:17,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';'';'Estimation method';'Simulation with';'Optimization method';'Gradient';'Hessian'};

if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    Tail(3:11,2) = num2cell(Results.stats);
end

if any(INPUT.W ~= 1)
    Tail(13,2) = {'weighted simulated maximum likelihood'};
else
    Tail(13,2) = {'simulated maximum likelihood'};
end

importance = isfield(Results,'NDraws'); % the second estimation, importanceMXL
if importance, Tail{13,2} = [Tail{13,2} ' with importance sampling']; Head{1,1} = [Head{1,1},', importance sampling']; end

switch EstimOpt.Draws*~importance
    case 0
        Tail(14,2) = {sprintf('%d or more for each respondent, scrambled Sobol nets with random shifts',Results.NRep)};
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
if EstimOpt.AlignDraws && ~importance, Tail{14,2} = [Tail{14,2} '; aligned (AlignDraws = 1)']; end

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
if importance, Tail{15,2} = Results.Optimizer; Tail{16,2} = 'analytical'; Tail{17,2} = Results.HessianMethod; end

% Hessian quality diagnostics printed next to the 'Hessian' row and saved in
% the .xlsx output; the same numbers are in Results.diagnostics
if exist('DiagnosticsTail','var') && ~isempty(DiagnosticsTail)
    Tail = [Tail; DiagnosticsTail];
end
if exist('SimDiagnosticsTail','var') && ~isempty(SimDiagnosticsTail)
    Tail = [Tail; SimDiagnosticsTail];
end
if NVarSpike > 0
    Tail = [Tail; SpikeTail];
end


%% Tworzenie ResultsOut, drukowanie na ekran i do pliku .xlsx


if EstimOpt.Display~=0
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
        [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    else % older Tools
        Results.R_out = genOutput(EstimOpt,Results,Head,Tail,Names,Template1,Template2,Heads,ST);
    end
end
Table = struct('EstimOpt',EstimOpt,'Head',{Head},'Tail',{Tail},'Names',{Names},'Template1',{Template1},'Template2',{Template2},'Heads',{Heads},'ST',{ST});
end

function IS = importanceMXL(Results,Results_old,EstimOpt,OptimOpt,INPUT,err_mtx,NVar)
% The model estimated again with importance-sampled draws (Hybrid/hybrid_importance.m), with a table and a results file of its own.
tic
if EstimOpt.Display ~= 0
    disp(' '); disp('Estimating MXL again with draws made for each respondent (importance sampling) ...');
end
try
    fit = mxl_importance(INPUT,EstimOpt,Results.bhat,err_mtx,struct('NRep',EstimOpt.ISNRep,'MaxDraws',EstimOpt.ISNRepMax,'Seed',EstimOpt.ISSeed,'Display',EstimOpt.Display));
catch ME
    if ~strcmp(ME.identifier,'HMXL:ISFit'), rethrow(ME); end
    IS = struct('success',false,'message',ME.message);
    warning('MXL:ISFit','The estimation with importance sampling failed: %s The results with ordinary draws are available.',ME.message);
    return
end
[IS,EstimOpt,DiagnosticsTail,SimDiagnosticsTail] = importance_results(fit,EstimOpt,INPUT.W,'MXL',[],Results.bhat);
rows = mxl_correlated_rows(Results,EstimOpt); SimDiagnosticsTail = [SimDiagnosticsTail;rows];
R2 = mean(exp(-IS.LLdetailed./EstimOpt.NCTMiss(:)),1);
if isfield(EstimOpt,'OutputFilePrefix') && ~isempty(EstimOpt.OutputFilePrefix), EstimOpt.OutputFilePrefix = ['IS_',char(string(EstimOpt.OutputFilePrefix))]; end
IS = reportMXL(IS,Results_old,EstimOpt,OptimOpt,INPUT,R2,IS.HessianMethod,DiagnosticsTail,SimDiagnosticsTail,NVar,0,[]);
IS = rmfield(IS,'INPUT'); % the same as Results.INPUT
end

function fit = refitMXL(Results,Table,err_mtx)
% The refits of mxl_is_refit.m, with frozen coefficient values ('fixed' and 'diagonal'), and their table
EstimOpt = Table.EstimOpt;
try
    [fit,isDiagnostics] = mxl_is_refit(Results,EstimOpt,err_mtx);
catch ME
    if ~strcmp(ME.identifier,'MXL:ISFit'), rethrow(ME); end
    fit = struct('success',false,'message',ME.message);
    warning('MXL:ISFit','IS refit failed: %s The ordinary SML result is available.',ME.message);
    return
end
if EstimOpt.Display ~= 0
    isTail = Table.Tail(1:17,:); Head = Table.Head; Names = Table.Names; Template1 = Table.Template1; Template2 = Table.Template2; Heads = Table.Heads; ST = Table.ST;
    isTail(3:11,2) = num2cell(fit.stats);
    isTail(13:17,2) = {[fit.Method ' importance-sampled MXL']; ...
        sprintf('%d round(s) of %d draws per respondent, seed %u',numel(fit.Rounds),fit.NRep,fit.Seed); ...
        'quasi-newton, fixed proposal within each round';'analytical mixing-density score'; ...
        'observed final Hessian, model-based SE'};
    Head{1} = 'MXL IS (underlying means and SDs)';
    EstimOpt.OutputModelName = [EstimOpt.OutputModelName,'_IS'];
    if isfield(EstimOpt,'OutputFilePrefix') && ~isempty(EstimOpt.OutputFilePrefix)
        EstimOpt.OutputFilePrefix = ['IS_' char(EstimOpt.OutputFilePrefix)];
    end
    if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the path of the log
        [fit.R_out,fit.OutputFile,fit.OutputLog] = genOutput(EstimOpt,fit,Head,[isTail;isDiagnostics],Names,Template1,Template2,Heads,ST);
    else % older Tools
        [fit.R_out,fit.OutputFile] = genOutput(EstimOpt,fit,Head,[isTail;isDiagnostics],Names,Template1,Template2,Heads,ST);
    end
end
end

function label = optimHessianApproximation(OptimOpt)
if isprop(OptimOpt,'HessianApproximation')
    label = OptimOpt.HessianApproximation;
elseif isprop(OptimOpt,'HessUpdate') % fminunc of older versions of MATLAB
    label = OptimOpt.HessUpdate;
else
    label = OptimOpt.Hessian;
end
if iscell(label), label = sprintf('%s(%d)',label{1},label{2}); else, label = char(label); end
end

function b0 = positiveStart(b0,EstimOpt)
% The starting values of Dist 3, 4 and 9-17 are logarithms of the MNL coefficients (of
% the distance from EstimOpt.Triang for 3): a coefficient that is not positive gets an
% arbitrary value, as for lognormal coefficients. Before, its logarithm was complex and
% stopped the optimizer.
D = EstimOpt.Dist(:);
lower = zeros(numel(D),1);
lower(D == 3) = EstimOpt.Triang;
low = find((D == 3 | D == 4 | (D >= 9 & D <= 17)) & b0(1:numel(D)) <= lower);
if ~isempty(low)
    cprintf(rgb('DarkOrange'),['WARNING: MNL estimates of attribute(s) ',num2str(low'),' are not above the lower limit that their distribution (EstimOpt.Dist) needs - using arbitrary starting values (this may not solve the problem - sign of the attribute may need to be reversed) \n'])
    b0(low) = lower(low)+1.01;
end
end

function Results = withoutSE(Results,EstimOpt,log_idx)
% Results with importance sampling: the moments of a lognormal coefficient have no standard errors where the mean or the standard deviation of its
% logarithm has none. A standard deviation that is not told from zero (Results.Vanishing) is held, and that of the mean is calculated given it.
none = isnan([Results.DetailsA_underlying(log_idx,3),Results.DetailsV_underlying(log_idx,3)]); held = reshape(Results.Vanishing(log_idx),[],1);
mean_ = log_idx(none(:,1) | (none(:,2) & ~held)); any_ = log_idx(any(none,2));
Results.DetailsA(mean_,3:4) = NaN; Results.DetailsV(any_,3:4) = NaN;
for f = {'DistStats_Std','DistStats_Q025','DistStats_Q975'}, if isfield(Results,f{1}), Results.(f{1})(any_,2:5) = NaN; Results.(f{1})(mean_,1) = NaN; end, end
if EstimOpt.NVarM > 0
    for m = 1:EstimOpt.NVarM, k = log_idx(isnan(Results.DetailsM_underlying(log_idx,4*m-1))); k = union(k,mean_); Results.DetailsM(k,4*m-1:4*m) = NaN; end
    for f = {'DistStatsM_Std','DistStatsM_Q025','DistStatsM_Q975'}, if isfield(Results,f{1}), Results.(f{1})(any_,2:5,:) = NaN; Results.(f{1})(mean_,1,:) = NaN; end, end
end
end

function se = lognormalMomentsSE(b,v)
% Standard errors of the mean and of the standard deviation of lognormal coefficients (one row for each): their standard
% deviations over draws from the asymptotic distribution of the estimates. b and v (coefficients x draws): mean and variance
% of the logarithm. NaN where the draws do not differ, because the parameters are held (BActive).
M = exp(b+v/2);
se = [std(M,0,2),std(M.*sqrt(exp(v)-1),0,2)];
se(se <= 1e-10*mean(M,2)) = NaN;
end

function [EstimOpt,NVarSpike] = spikeOptions(EstimOpt)
% Checks EstimOpt.Spike, SpikeAt and SpikeStart and expands them to NVarA elements.
NVarSpike = 0;
if ~isfield(EstimOpt,'Spike') || all(EstimOpt.Spike(:) == 0), return; end
K = EstimOpt.NVarA;
id = 'MXL:SpikeSpecification';
spike = double(EstimOpt.Spike(:)');
if numel(spike) ~= K || any(~ismember(spike,[0 1]))
    error(id,'EstimOpt.Spike needs one 0 or 1 for each of the %d attributes',K)
end
if ~isfield(EstimOpt,'SpikeAt') || isempty(EstimOpt.SpikeAt), EstimOpt.SpikeAt = 0; end
at = double(EstimOpt.SpikeAt(:)');
if isscalar(at), at = at*ones(1,K); end
if numel(at) ~= K || any(~isfinite(at(spike == 1)))
    error(id,'EstimOpt.SpikeAt needs one finite value, or one for each of the %d attributes',K)
end
if ~isfield(EstimOpt,'SpikeStart') || isempty(EstimOpt.SpikeStart), EstimOpt.SpikeStart = [.05 .2 .5]; end
if ~all(EstimOpt.SpikeStart(:) > 0 & EstimOpt.SpikeStart(:) < 1)
    error(id,'EstimOpt.SpikeStart lists starting shares between 0 and 1')
end
if any(~ismember(EstimOpt.Dist,[-1 0 1]))
    error(id,'EstimOpt.Spike works only when all coefficients are constant, normal or lognormal (EstimOpt.Dist -1, 0 or 1)')
end
if any(EstimOpt.Dist(spike == 1) == -1)
    error(id,'A probability mass needs a normal or lognormal coefficient (EstimOpt.Dist 0 or 1), not a constant one')
end
if EstimOpt.NVarNLT > 0
    error(id,'EstimOpt.Spike does not work with transformed variables (EstimOpt.NLTVariables)')
end
W = EstimOpt.WTP_space;
if W > 0 && any(spike(K-W+1:K))
    error(id,'In WTP-space the cost coefficient scales the utility and cannot have a probability mass (EstimOpt.Spike)')
end
NVarSpike = sum(spike);
EstimOpt.Spike = spike;
EstimOpt.SpikeAt = at;
names = cellstr(string(EstimOpt.NamesA(:)));
for k = find(spike)
    fprintf('with an estimated probability mass at %g: %s\n',at(k),strtrim(names{k}));
end
if NVarSpike > 4
    warning('MXL:SpikePatterns','%d probability masses: each likelihood evaluation sums over %d patterns.',NVarSpike,2^NVarSpike);
end
if W == 0 && spike(K) == 1 && at(K) == 0
    warning('MXL:SpikeCost',['The last attribute (%s) has a probability mass at 0. If it is the cost, WTP is not ', ...
        'defined for that share of respondents.'],strtrim(names{K}));
end
if isfield(EstimOpt,'GPU') && (isequal(EstimOpt.GPU,1) || strcmpi(string(EstimOpt.GPU),'gpu'))
    cprintf(rgb('DarkOrange'),'WARNING: Using the CPU - estimated probability masses are not supported by the GPU path \n')
end
end

function [Results_old,mass] = splitMasses(Results_old)
% Earlier MXL results with probability masses: bhat keeps the parameters of MXL,
% mass.(model) the logits by attribute (NaN without a mass).
mass = struct();
for model = {'MXL_d','MXL'}
    name = model{1};
    if ~isfield(Results_old,name) || ~all(isfield(Results_old.(name),{'bhat','EstimOpt'})), continue; end
    idx = mxl_spike_setup(Results_old.(name).EstimOpt);
    if isempty(idx), continue; end
    b = Results_old.(name).bhat(:);
    mass.(name) = NaN(Results_old.(name).EstimOpt.NVarA,1);
    mass.(name)(idx) = b(end-numel(idx)+1:end);
    Results_old.(name).bhat = b(1:end-numel(idx));
end
end

function [b,massStart] = nestedStart(Results_old,massOld,name,EstimOpt,NVar)
% Starting values from an earlier estimate of the same MXL, with or without masses.
b = [];
massStart = NaN(sum(EstimOpt.Spike),1);
if ~isfield(Results_old,name) || ~all(isfield(Results_old.(name),{'bhat','EstimOpt'})), return; end
old = Results_old.(name);
if numel(old.bhat) ~= NVar || ~isempty(differentSetting(old.EstimOpt,EstimOpt,{'FullCov','Dist','WTP_space','WTP_matrix','NVarM','NVarS','ExpB'}))
    return
end
b = old.bhat(:);
disp(['Using ',name,' results as starting values'])
if isfield(massOld,name), massStart = massOld.(name)(EstimOpt.Spike == 1); end
end

function atLimit = massLimit(b,EstimOpt,NVar)
% Masses below 0.1%: no curvature to speak of, so no standard error; the rest of
% the Hessian is inverted without them, as for the other parameters at a limit.
atLimit = false(1,numel(b));
names = cellstr(string(EstimOpt.NamesA(EstimOpt.Spike == 1)));
share = 1./(1+exp(-b(NVar+1:end)));
for j = 1:numel(share)
    if share(j) < .001 && EstimOpt.BActive(NVar+j) == 1
        atLimit(NVar+j) = true;
        warning('MXL:SpikeAtZero',['The probability mass of %s went to zero (%.2g): the data do not support it. ', ...
            'It is reported without a standard error.'],strtrim(names{j}),share(j));
    elseif share(j) > .999
        warning('MXL:SpikeAtOne',['The probability mass of %s is %.4f: its mean and standard deviation describe almost ', ...
            'no respondents and are not identified.'],strtrim(names{j}),share(j));
    end
end
end

function [Results,Tail] = spikeResults(Results,Results_old,EstimOpt,INPUT,NVar,Starts)
% Shares with delta-method standard errors, intervals through the logit and the
% likelihood ratio test against the MXL without masses.
[idx,at] = mxl_spike_setup(EstimOpt);
J = numel(idx);
rows = NVar+(1:J);
logit = Results.bhat(rows);
se = Results.std(rows);
share = 1./(1+exp(-logit));
z = norminv(.975);
bounds = 1./(1+exp(-[logit-z*se,logit+z*se]));
Results.DetailsSpike = [share,zeros(J,1),share.*(1-share).*se,NaN(J,1)];
Results.Spike = struct('Attribute',idx(:),'At',at(:),'Share',share,'SE',Results.DetailsSpike(:,3), ...
    'CI95',bounds,'Logit',logit,'LogitSE',se,'Starts',array2table(Starts(:,[1:J,J+3:end,J+1,J+2]), ...
    'VariableNames',[compose('Start%d',1:J),compose('Share%d',1:J),{'LL','ExitFlag'}]));
names = strtrim(cellstr(string(EstimOpt.NamesA(idx))));
Tail = {'','';'Probability masses','share of respondents with the coefficient exactly at the stated value; the means, standard deviations and correlations describe the other respondents'};
for j = 1:J
    if isnan(se(j))
        note = 'no standard error';
    else
        note = sprintf('s.e. %.4f, 95%% interval [%.4f, %.4f]',Results.DetailsSpike(j,3),bounds(j,:));
    end
    Tail(end+1,:) = {['  ',names{j}],sprintf('%.4f at %g (%s)',share(j),at(j),note)}; %#ok<AGROW>
end
name = 'MXL_d';
if EstimOpt.FullCov == 1, name = 'MXL'; end
Test = struct('LR',NaN,'df',J,'p',NaN,'LLNested',NaN,'Note','');
if ~isfield(Results_old,name) || ~all(isfield(Results_old.(name),{'LL','bhat','EstimOpt'}))
    Test.Note = ['estimate the same model without EstimOpt.Spike first and pass it as Results.',name];
else
    old = Results_old.(name);
    Test.Note = differentModel(old,Results,EstimOpt,INPUT,NVar);
    if isempty(Test.Note)
        Test.LLNested = old.LL;
        Test.LR = 2*(Results.LL-old.LL);
        if Test.LR <= 0
            Test.p = 1;
        elseif J == 1
            Test.p = .5*chi2cdf(Test.LR,1,'upper');
        else
            Test.p = .5*chi2cdf(Test.LR,J-1,'upper')+.5*chi2cdf(Test.LR,J,'upper');
        end
        if Results.LL < old.LL-1e-4
            warning('MXL:SpikeBelowNested',['LL %.4f is below %.4f of the same model without the probability masses: ', ...
                'a local maximum. Try other starting values (b0 or EstimOpt.SpikeStart).'],Results.LL,old.LL);
        end
    end
end
Results.Spike.Test = Test;
if isempty(Test.Note)
    stars = star_sig_cell(Test.p);
    text = sprintf('LR = %.4f, p = %.4f%s, null distribution 0.5*chi2(%d)+0.5*chi2(%d)',Test.LR,Test.p,strtrim(stars{1}),J-1,J);
    if J > 1, text = [text,' (conservative)']; end
    if any(INPUT.W ~= 1), text = [text,'; approximate with weights']; end
else
    text = ['not available - ',Test.Note];
end
Tail(end+1,:) = {'LR test, no masses',text};
end

function note = differentModel(old,Results,EstimOpt,INPUT,NVar)
% Why an earlier MXL is not the same model without the masses; '' if it is.
note = '';
if ~isempty(mxl_spike_setup(old.EstimOpt))
    note = 'the earlier model has probability masses itself';
    return
end
name = differentSetting(old.EstimOpt,EstimOpt,{'FullCov','Dist','WTP_space','WTP_matrix','NVarM','NVarS','ExpB', ...
    'NP','NObs','NRep','Draws','Seed1','HaltonSkip','HaltonLeap','HaltonShift','SobolLayout','AlignDraws','RealMin'});
if ~isempty(name)
    note = ['the model without masses has a different EstimOpt.',name];
    return
end
if isfield(old,'INPUT')
    name = differentSetting(old.INPUT,INPUT,{'Y','Xa','Xm','Xs','W'});
    if ~isempty(name)
        note = ['the model without masses has a different INPUT.',name];
        return
    end
end
free = EstimOpt.BActive == 1 | EstimOpt.BLimit == 1;
if ~all(free(NVar+1:end))
    note = 'some of the masses are not estimated';
    return
end
oldFree = old.EstimOpt.BActive == 1 | old.EstimOpt.BLimit == 1;
if ~isequal(oldFree,free(1:NVar)) || any(abs(old.bhat(~oldFree)-Results.bhat([~oldFree,false(1,numel(free)-NVar)])) > 0)
    note = 'the model without masses has different constraints';
end
end

function name = differentSetting(A,B,fields)
% First of the fields that is not the same in both structures.
for k = 1:numel(fields)
    name = fields{k};
    if isfield(A,name) ~= isfield(B,name) || (isfield(A,name) && ~isequaln(A.(name),B.(name))), return; end
end
name = '';
end

function g = mxlGradient(LLfun,W,b)
% Analytical gradient of the weighted negative simulated log-likelihood.
[~,j] = LLfun(b);
g = sum(j.*W,1)';
end

function EstimOpt = hessSettingsOff(EstimOpt,reason,fixHessEstFix)
% Turns off the exact Hessian for a specification that does not have one, and
% names every setting it changes. EstimOpt.ApproxHess only concerns what the
% optimizer is given, so the ex-post estimator the user asked for is kept;
% EstimOpt.HessEstFix = 4 is the one value that cannot be kept here, because it
% is the missing analytical Hessian, and becomes the default, 5.
if nargin < 3 || isempty(fixHessEstFix)
    fixHessEstFix = true;
end
parts = {};
if EstimOpt.ApproxHess ~= 1
    parts{end+1} = sprintf('EstimOpt.ApproxHess from %d to 1',EstimOpt.ApproxHess);
    EstimOpt.ApproxHess = 1;
end
if fixHessEstFix && EstimOpt.HessEstFix == 4
    HessEstFixNew = 5;
    parts{end+1} = sprintf('EstimOpt.HessEstFix from 4 to %d',HessEstFixNew);
    EstimOpt.HessEstFix = HessEstFixNew;
end
if ~isempty(parts)
    cprintf(rgb('DarkOrange'),'WARNING: Changing %s - %s \n',strjoin(parts,' and '),reason)
end
end

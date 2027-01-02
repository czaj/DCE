function Results = LML(INPUT,Results_old,EstimOpt,OptimOpt)
% LML creates Mixed Logit with a Flexible Mixing Distribution Model.
%
% Syntax:   LML(INPUT,EstimOpt,OptimOpt)
%           LML(INPUT,Results_old,EstimOpt,OptimOpt)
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
% LML is a model with a flexible distribution of WTPs and the price/scale coefficient.
%
% •	Dist = 0; distribution of random parameters, by default set to approximate normal. Set in a vector of numbers, each corresponding to specific distribution:
% o	0 - approximate normal,
% o	1 - approximate lognormal,
% o	2 - Legendre polynomial (normal),
% o	3 - Legendre polynomial (log-normal),
% o	4 - Step function,
% o	5 - Linear Spline,
% o	6 - Cubic Spline: cubic cardinal splines cut to the two segments next to their knot (kinks at the knots),
% o	7 - Piece-wise quadratic,
% o	8 - Piece-wise Cubic Hermite Interpolating Spline: piecewise cubic with zero slope at the knots
% •	NOrder = 3; auxiliary variable for distributions of random parameters:
% o	dist=0 or dist=1 - for approximate it is Order of approximation,
% o	dist=2 or dist=3 - for Legendre polynomial(s) it is their order,
% o	dist=4 - for step function it is number of step function segments,
% o	dist=5,6,7,8 - number of knots between the bounds: NOrder + 2 knots with the bounds, NOrder + 1 parameters for each attribute (the height at the upper bound is zero)
% •	NGrid = 1000; number of points of the grid between the bounds
% •	Bounds – NVarA x 2, [lower upper] for each coefficient; default: mean -/+ 2 standard deviations of the MXL or MXL_d in Results_old (in the same
%   space), otherwise of an MXL_d that LML estimates for it. A 2 x 2 matrix is read as [lower lower; upper upper]
% •	FullCov = 0; set to 1 for one correlation term for each pair of attributes
% •	StepFun – user defined functions: takes the NVarA x n matrix of coefficients, returns one row for each additional parameter
% •	PlotIndx = 0; not drawing plot, set to 1 to draw it
% •	NoOutput = 0; set to 1 to skip the output (standard errors included)
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – 1; shows output; 0 hides it, and then no results table and no results file are produced
% •	ProjectName – Name of the project/model
% •	WTP_space – 0; LML in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
%
% Numbers of variables are set automatically; you can check them in the following fields:
% o	NVarA - Number of attributes
%
%
% Parameters options:
% •	BActive = vector of 1; set an entry to 0 to fix that parameter at its starting value
% •	ConstVarActive = 0; set to 1 before DataCleanDCE to hold the parameters with BActive = 0 through constrained optimization (fmincon)
%
%
% Modelling options from DataCleanDCE:
% •	ApproxHess = 1; no other value has an effect: a Hessian supplied to the optimizer (OptimOpt.Hessian = 'user-supplied') is always BHHH
% •	RobustStd – not available in LML
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options:
% o	0 - use the Hessian of the optimizer (the default until December 2026; with fminunc finite differences at the solution). It is changed to 5, or to 3 without an analytical gradient, with a message,
%   where the optimizer keeps none that gives valid standard errors: numerical gradient, ConstVarActive = 1, L-BFGS, a stop by OutputFcn, a free parameter that is exactly 0, a Hessian of another point after a failed line search,
%   weights with a user-supplied Hessian. With trust-region and a user-supplied Hessian it is the BHHH matrix,
% o	1 - use jacobian-based (BHHH) Hessian, in which weights enter once,
% o	2 - use high-precision jacobian-based (BHHH) Hessian,
% o	3 - use numerical Hessian: many evaluations of the log-likelihood with extrapolation, slow,
% o	4 - use analytical Hessian (not available for LML: changed to 3),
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
%    Results.LML = LML(INPUT,Results,EstimOpt,OptimOpt);
%
% Author: Mikolaj Czajkowski, Professor
% University of Warsaw, Faculty of Economic Sciences
% email address: mik@czaj.org
% Website: http://czaj.org/#

% save tmp_LML
% return


tic

Results.bhat = [];
Results.R = [];
Results.R_out = {};
Results.stats = [];

if nargin < 3 % check no. of inputs
    error('Too few input arguments for LML(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % LML(INPUT,EstimOpt,OptimOpt), without earlier results
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

NVarA = EstimOpt.NVarA;
% NSdSim = EstimOpt.NSdSim;
NRep = EstimOpt.NRep;
NP = EstimOpt.NP;
NAlt = EstimOpt.NAlt;
NCT = EstimOpt.NCT;
NCTMiss = EstimOpt.NCTMiss;
NAltMiss = EstimOpt.NAltMiss;


%% Check data and inputs


disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;

if any(INPUT.W ~= 1)
    cprintf('Black','Estimating '); cprintf('*Black','weighted '); cprintf('Black','LML model...\n');
else
    disp('Estimating LML model ...')
end

if isfield(EstimOpt,'FullCov') == 0
    EstimOpt.FullCov = 0;
end
if EstimOpt.FullCov ~= 0 && isfield(EstimOpt,'Correlated') && ~isempty(EstimOpt.Correlated)
    error('LML:Correlated','Correlations of some of the coefficients only (EstimOpt.Correlated) are possible in MXL and HMXL with EstimOpt.FullCov = 1.')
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

if isfield(EstimOpt,'Dist') == 0 || isempty(EstimOpt.Dist)
    EstimOpt.Dist = zeros(1,NVarA);
    if EstimOpt.WTP_space == 0
        cprintf(rgb('DarkOrange'), 'WARNING: distributions for random parameters not specified - assuming approximate normality \n')
    else
        cprintf(rgb('DarkOrange'), 'WARNING: distributions for random parameters not specified - assuming approximate normality (monetary parameter(s) assumed approximate log-normal) \n')
        EstimOpt.Dist(end-EstimOpt.WTP_space+1:end) = 1; % cost in WTP-space models log-normally distributed
    end
else
    if ~isvector(EstimOpt.Dist)
        error('EstimOpt.Dist must be a vector')
    elseif length(EstimOpt.Dist) == 1
        EstimOpt.Dist = EstimOpt.Dist.*ones(1,NVarA);
    elseif length(EstimOpt.Dist) == NVarA
        EstimOpt.Dist = EstimOpt.Dist(:)';
    else
        error('Incorrect no. of random parameters'' distributions provided')
    end
end

if any(~ismember(EstimOpt.Dist,0:8))
    cprintf(rgb('DarkOrange'), 'WARNING: EstimOpt.Dist other than 0-8 - these parameters get no approximating function of their own: they are uniformly distributed between their bounds \n')
end

if ~isfield(EstimOpt,'NOrder')
    EstimOpt.NOrder = 3;
end

disp(['Random parameters distributions: ', num2str(EstimOpt.Dist),' (0 - approximate normal, 1 - approximate lognormal, 2 - Legendre polynomial (normal), 3 - Legendre polynomial (log-normal), 4 - Step function, 5 - Linear Spline, 6 - Cubic Spline (cut to two segments), 7 - Piece-wise quadratic, 8 - Piece-wise Cubic Hermite Interpolating Spline)'])
if any(EstimOpt.Dist == 0 | EstimOpt.Dist == 1)
    cprintf('Order of approximation for normal / lognormal distribution(s): ');
    cprintf('*blue',[num2str(EstimOpt.NOrder) ' ']);
    cprintf(' \n');
end
if any(EstimOpt.Dist == 2 | EstimOpt.Dist == 3)
    cprintf('Order of Legendre polynomial(s): ');
    cprintf('*blue',[num2str(EstimOpt.NOrder) ' ']);
    cprintf(' \n');
end
if any(EstimOpt.Dist == 4)
    cprintf('Number of step function segments: ');
    cprintf('*blue',[num2str(EstimOpt.NOrder) ' ']);
    cprintf(' \n');
end

if any(EstimOpt.Dist == 5 | EstimOpt.Dist == 6 | EstimOpt.Dist == 7 | EstimOpt.Dist == 8)
    cprintf('Number of spline knots (including bounds): ');
    cprintf('*blue',[num2str(EstimOpt.NOrder+2) ' ']);
    cprintf(' \n');
end

if (isfield(INPUT,'Xm') && ~isempty(INPUT.Xm)) || (isfield(INPUT,'Xs') && ~isempty(INPUT.Xs))
    cprintf(rgb('DarkOrange'), 'WARNING: Covariates of means (INPUT.Xm) and of scale (INPUT.Xs) are not available in the LML model and are not used \n')
end

if EstimOpt.WTP_space > 0 && sum(EstimOpt.Dist(end-EstimOpt.WTP_space+1:end)==1 | EstimOpt.Dist(end-EstimOpt.WTP_space+1:end)==3) > 0 && any(mean(INPUT.Xa(:,end-EstimOpt.WTP_space+1:end)) >= 0)
    cprintf(rgb('DarkOrange'), 'WARNING: Cost attributes with log-normally distributed parameters should enter utility function with a ''-'' sign \n')
end

if EstimOpt.WTP_space > 0
    if isfield(EstimOpt, 'WTP_matrix') == 0
        WTP_att = (NVarA-EstimOpt.WTP_space)/EstimOpt.WTP_space;
        if rem(WTP_att,1) ~= 0
            error('EstimOpt.WTP_matrix associating attributes with cost parameters not provided')
        else
            if EstimOpt.WTP_space > 1
                disp(['EstimOpt.WTP_matrix associating attributes with cost parameters not provided - assuming equal shares for each of the ',num2str(EstimOpt.WTP_space),' monetary attributes'])
            end
            EstimOpt.WTP_matrix = NVarA - EstimOpt.WTP_space + kron(1:EstimOpt.WTP_space,ones(1,WTP_att));
            %         tic; EstimOpt.WTP_matrix = 1:EstimOpt.WTP_space;...
            %         EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(floor((0:size(EstimOpt.WTP_matrix,2)*WTP_att-1)/WTP_att)+1); toc
        end
        %     elseif ~isequal(size(EstimOpt.WTP_matrix),[NVarA-EstimOpt.WTP_space,EstimOpt.WTP_space])
    elseif size(EstimOpt.WTP_matrix,2) ~= NVarA - EstimOpt.WTP_space
        error('Dimensions of EstimOpt.WTP_matrix not correct - for each non-monetary attribute provide no. of attribute to multiply it with')
    else
        EstimOpt.WTP_matrix = EstimOpt.WTP_matrix(:)';
    end
end

if isfield(EstimOpt,'NGrid') == 0
    NGrid = 1000; % Train uses 1000
    EstimOpt.NGrid = NGrid;
else
    NGrid = EstimOpt.NGrid;
end
% save tmp1
% return

if isfield(EstimOpt, 'StepFun') == 1
    EstimOpt.StepVar = size(EstimOpt.StepFun(ones(EstimOpt.NVarA,1)),1);
    cprintf(rgb('DarkOrange'), 'Adding step function defined by user \n')
else
    EstimOpt.StepVar = 0;
end

if isfield(EstimOpt, 'PlotIndx') == 0
    EstimOpt.PlotIndx = 0; % Do not draw a plot
end

if isfield(EstimOpt, 'NoOutput') == 0
    EstimOpt.NoOutput = 0; % Do not draw a plot
end


if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= NVarA
    EstimOpt.NamesA = (1:NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end
EstimOpt.NamesA = cellstr(EstimOpt.NamesA); % also names given as strings: the table of the distributions is a cell array

% gcp; % start paralell pool (commented out - we don't use it for now)


%% Starting values


NVar = sum((EstimOpt.Dist == 0 | EstimOpt.Dist == 1)*EstimOpt.NOrder + ...
    (EstimOpt.Dist == 2 | EstimOpt.Dist == 3)*EstimOpt.NOrder + ...
    (EstimOpt.Dist == 4)*(EstimOpt.NOrder-1) + ...
    (EstimOpt.Dist == 5 | EstimOpt.Dist == 6 | EstimOpt.Dist == 7 | EstimOpt.Dist == 8)*(EstimOpt.NOrder+1),2) + ...
    EstimOpt.StepVar;

if EstimOpt.FullCov == 0
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,NVar,'LML_d',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'LML_d') && isfield(Results_old.LML_d,'b0') % starting values provided
        Results_old.LML_d.b0_old = Results_old.LML_d.b0(:);
        Results_old.LML_d = rmfield(Results_old.LML_d,'b0');
        if length(Results_old.LML_d.b0_old) ~= NVar
            cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.LML_d = rmfield(Results_old.LML_d,'b0_old');
        else
            b0 = Results_old.LML_d.b0_old(:);
            disp('Using provided LML_d starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if  ~exist('b0','var')
        b0 = zeros(NVar,1);
    end
else
    [bBackup,EstimOpt.ContinuedFile] = startFromBackup(EstimOpt,NVar + NVarA*(NVarA-1)/2,'LML',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'LML') && isfield(Results_old.LML,'b0') % starting values provided
        Results_old.LML.b0_old = Results_old.LML.b0(:);
        Results_old.LML = rmfield(Results_old.LML,'b0');
        if length(Results_old.LML.b0_old) ~= NVar + NVarA*(NVarA-1)/2
            cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.LML = rmfield(Results_old.LML,'b0_old');
        else
            b0 = Results_old.LML.b0_old(:);
            disp('Using provided LML starting values')
        end
    end
    if ~exist('b0','var') && ~isempty(bBackup)
        b0 = bBackup;
    end
    if  ~exist('b0','var')
        if isfield(Results_old,'LML_d') && isfield(Results_old.LML_d,'bhat') && numel(Results_old.LML_d.bhat) == NVar && ... % LML_d of the same specification
                (~isfield(Results_old.LML_d,'EstimOpt') || (isequal(Results_old.LML_d.EstimOpt.NOrder,EstimOpt.NOrder) && isequal(Results_old.LML_d.EstimOpt.Dist(:),EstimOpt.Dist(:))))
            b0 = [Results_old.LML_d.bhat(1:NVar-EstimOpt.StepVar); zeros(NVarA*(NVarA-1)/2,1); Results_old.LML_d.bhat(NVar-EstimOpt.StepVar+1:end)]; % the correlation terms stand before the parameters of StepFun
        else
            b0 = zeros(NVar + NVarA*(NVarA-1)/2,1);
        end
    end
end
if any(~isfinite(b0)) % with EstimOpt.RealMin = 1 the likelihood has a floor there, too
    error('LML:NonFiniteStart','The LML starting values are not finite.')
end


%% Optimization Options


if  isfield(EstimOpt,'BActive')
    EstimOpt.BActive = EstimOpt.BActive(:)';
    if size(EstimOpt.BActive,2) ~= length(b0) % with FullCov = 1 this includes the correlation parameters
        cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of constraints - ignoring \n')
        EstimOpt.BActive = ones(1,length(b0));
    end
else
    EstimOpt.BActive = ones(1,length(b0));
end

if EstimOpt.ConstVarActive == 1
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        error('Are there any constraints on model parameters (EstimOpt.ConstVarActive)? Constraints not provided (EstimOpt.BActive).')
    elseif length(b0) ~= length(EstimOpt.BActive)
        error('Check no. of constraints')
    end
    disp(['Starting values: ' mat2str(b0',2)])
    disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
else
    if ~isfield(EstimOpt,'BActive') || isempty(EstimOpt.BActive) || sum(EstimOpt.BActive == 0) == 0
        EstimOpt.BActive = ones(1,length(b0));
        disp(['Starting values: ' mat2str(b0',2)])
    else
        if length(b0) ~= length(EstimOpt.BActive)
            error('Check no. of constraints')
        else
            disp(['Starting values: ' mat2str(b0',2)])
            disp(['Parameters with zeros are constrained to their initial values: ' mat2str(EstimOpt.BActive')])
        end
    end
end


%% Bounds


if ~(isfield(EstimOpt,'Bounds') == 0 || isempty(EstimOpt.Bounds))
    if size(EstimOpt.Bounds,1) == 1 && size(EstimOpt.Bounds,2) == 2
        EstimOpt.Bounds = EstimOpt.Bounds(ones(1,NVarA),:);
    elseif size(EstimOpt.Bounds,1) == 2 && size(EstimOpt.Bounds,2) == 1
        EstimOpt.Bounds = EstimOpt.Bounds(:,ones(1,NVarA))';
    elseif size(EstimOpt.Bounds,1) == 2 && size(EstimOpt.Bounds,2) == NVarA
        EstimOpt.Bounds = EstimOpt.Bounds';
    elseif size(EstimOpt.Bounds,1) == NVarA && size(EstimOpt.Bounds,2) == 2
        % Size ok. Do nothing. Test bounds later.
    else
        error('Incorrect no. of Bounds provided')
    end
else
    sameSpace = @(r) ~isfield(r.EstimOpt,'WTP_space') || isequal(r.EstimOpt.WTP_space,EstimOpt.WTP_space); % WTP are no bounds of coefficients in preference space, nor the other way round
    if isfield(Results_old,'MXL') && isfield(Results_old.MXL,'bhat') && ~isempty(Results_old.MXL.bhat) && ... % MXL exists
            (size(Results_old.MXL.bhat(:),1) == ((NVarA + sum(1:NVarA)) + Results_old.MXL.EstimOpt.NVarS)) &&  ... % MXL has correct no. of parameters
            all(Results_old.MXL.EstimOpt.Dist == 0 | Results_old.MXL.EstimOpt.Dist == 1) && sameSpace(Results_old.MXL) % all parameters were normally or log-normally distributed
        VC = tril(ones(NVarA));
        VC(VC == 1) = Results_old.MXL.bhat(NVarA+1:NVarA+sum(1:NVarA));
        VC = VC*VC';
        EstimOpt.Bounds = [Results_old.MXL.bhat(1:NVarA) - 2*sqrt(diag(VC)),Results_old.MXL.bhat(1:NVarA) + 2*sqrt(diag(VC))];
        EstimOpt.Bounds(Results_old.MXL.EstimOpt.Dist == 1,:) = exp(EstimOpt.Bounds(Results_old.MXL.EstimOpt.Dist == 1,:));
    elseif isfield(Results_old,'MXL_d') && isfield(Results_old.MXL_d,'bhat') && ~isempty(Results_old.MXL_d.bhat) && ... % MXL exists
            (size(Results_old.MXL_d.bhat(:),1) == (NVarA*2 + Results_old.MXL_d.EstimOpt.NVarS)) && ... % MXL_d has correct no. of parameters
            all(Results_old.MXL_d.EstimOpt.Dist == 0 | Results_old.MXL_d.EstimOpt.Dist == 1) && sameSpace(Results_old.MXL_d) % all parameters were normally or log-normally distributed
        EstimOpt.Bounds = [Results_old.MXL_d.bhat(1:NVarA) - 2*abs(Results_old.MXL_d.bhat(NVarA+1:NVarA*2)),Results_old.MXL_d.bhat(1:NVarA) + 2*abs(Results_old.MXL_d.bhat(NVarA+1:NVarA*2))];
        EstimOpt.Bounds(Results_old.MXL_d.EstimOpt.Dist == 1,:) = exp(EstimOpt.Bounds(Results_old.MXL_d.EstimOpt.Dist == 1,:)); %  median, not mean
    else % run quick MXL_d and use mean +/- 2*s.d.
        disp('Bounds not provided - using a quick MXL_d model to generate')
        EstimOpt_tmp = EstimOpt;
        EstimOpt_tmp.Display = 0; % no table and no file: it would replace the results file of the user's own MXL_d
        EstimOpt_tmp.NumGrad = 0;
        EstimOpt_tmp.NRep = 1e2;
        EstimOpt_tmp.Dist = [];
        EstimOpt_tmp.HessEstFix = 1;
        EstimOpt_tmp.FullCov = 0; % the bounds are read from the standard deviations of MXL_d
        EstimOpt_tmp.ConstVarActive = 0; % the constraints are on the parameters of LML
        EstimOpt_tmp = rmfield(EstimOpt_tmp,'BActive');
        EstimOpt_tmp.NLTVariables = []; % options of MXL that LML does not have
        EstimOpt_tmp.ExpB = [];
        EstimOpt_tmp.Spike = [];
        INPUT_tmp = INPUT;
        INPUT_tmp.Xm = zeros(size(INPUT.Y,1),0); % LML has no covariates of means and of scale: with them the bounds would be those of the intercepts
        INPUT_tmp.Xs = zeros(size(INPUT.Y,1),0);
        OptimOpt_tmp = optimoptions('fminunc');
        OptimOpt_tmp.Algorithm = 'quasi-newton';
        OptimOpt_tmp.GradObj = 'on';
        OptimOpt_tmp.Hessian = 'off';
        OptimOpt_tmp.Display = 'off';
        OptimOpt_tmp.FunValCheck= 'off';
        OptimOpt_tmp.Diagnostics = 'off';
        OptimOpt_tmp.OptimalityTolerance = 1e-3;
        OptimOpt_tmp.StepTolerance = 1e-3;
        Results_old.MXL_d = dceWithoutBackup(@() MXL(INPUT_tmp,Results_old,EstimOpt_tmp,OptimOpt_tmp)); % B_backup is for LML, not for MXL_d
        EstimOpt.Bounds = [Results_old.MXL_d.bhat(1:NVarA) - 2*abs(Results_old.MXL_d.bhat(NVarA+1:NVarA*2)),Results_old.MXL_d.bhat(1:NVarA) + 2*abs(Results_old.MXL_d.bhat(NVarA+1:NVarA*2))];
        if isfield(Results_old.MXL_d,'EstimOpt') && isfield(Results_old.MXL_d.EstimOpt,'Dist') && length(Results_old.MXL_d.EstimOpt.Dist) == NVarA
            % in WTP-space MXL makes the monetary parameter(s) log-normal: their bounds are those of the parameter, not of its log
            EstimOpt.Bounds(Results_old.MXL_d.EstimOpt.Dist == 1,:) = exp(EstimOpt.Bounds(Results_old.MXL_d.EstimOpt.Dist == 1,:));
        end
        disp(' ');
        disp('__________________________________________________________________________________________________________________');
        disp(' ');
    end
end

if any(EstimOpt.Bounds(EstimOpt.Dist == 1 | EstimOpt.Dist == 3,1) <= 0)
    cprintf(rgb('DarkOrange'),'WARNING: Lower bound of approximate log-normally distributed parameters must be > 0. Adjusting offending lower Bound(s) to realmin. \n')
    EstimOpt.Bounds((EstimOpt.Dist == 1 | EstimOpt.Dist == 3),1) = max(realmin,EstimOpt.Bounds((EstimOpt.Dist == 1 | EstimOpt.Dist == 3),1));
end

if any(EstimOpt.Bounds(:,1) >= EstimOpt.Bounds(:,2))
    error('Lower Bound(s) greater than upper Bound(s).')
end


%% Generate pseudo-random draws

EstimOpt = dceSimulationDefaults(EstimOpt);


callerStream = RandStream.getGlobalStream; putBack = onCleanup(@() RandStream.setGlobalStream(callerStream)); %#ok<NASGU> % the draws are seeded with Seed1 (rng makes a new global stream): the caller's stream is put back when the function ends
if isfield(EstimOpt,'Seed1') == 1
    rng(EstimOpt.Seed1);
end
cprintf('Simulation with ');
cprintf('*blue',[num2str(NRep) ' ']);

if EstimOpt.Draws == 1
    cprintf('*blue','Pseudo-random '); cprintf('draws \n');
    err_mtx = rand(NP*NRep,NVarA);
elseif EstimOpt.Draws == 2 % LHS
    cprintf('*blue','Latin Hypercube Sampling '); cprintf('draws \n');
    err_mtx = lhsdesign(NRep,NVarA*NP,'criterion','none'); % uniform: the draws select grid points (lhsnorm gives normal draws)
    err_mtx = reshape(err_mtx, NRep*NP, NVarA);
elseif EstimOpt.Draws >= 3 % Quasi random draws
    fprintf('QMC draws (type %d; skip = %g; leap = %g)\n',EstimOpt.Draws,EstimOpt.HaltonSkip,EstimOpt.HaltonLeap);
    err_mtx = dceQuasiDraws(EstimOpt,NVarA);
end

err_mtx = floor((NGrid).*err_mtx)' + 1;
GridMat = zeros(NVarA,NGrid);
for i = 1:NVarA
    GridMat(i,:) = EstimOpt.Bounds(i,1):((EstimOpt.Bounds(i,2) - EstimOpt.Bounds(i,1))/(NGrid-1)):EstimOpt.Bounds(i,2);
end

% if EstimOpt.WTP_space > 0
%     GridMat(1:end-EstimOpt.WTP_space,:) = GridMat(1:end-EstimOpt.WTP_space,:).*GridMat(EstimOpt.WTP_matrix,:);
% end

% b_GridMat = B_lml(GridMat,EstimOpt); % NV x NGrid
% b_mtx = zeros(NVarA,NP*NRep);
% for i = 1:size(b_GridMat,1)
%     mod(i,NVarA)
% %     b_mtx(i,:) = b_GridMat(i,err_mtx(mod(i,NVarA),:)); % NV x NP*NRep
% end

for i = 1:NVarA
    err_mtx(i,:) = GridMat(i,err_mtx(i,:));
end
b_mtx = B_lml(err_mtx,EstimOpt); % NV x NP*NRep % this is very fast too, so using elements from b_GridMat does not help much
% if EstimOpt.WTP_space > 0
%     err_mtx(1:end-EstimOpt.WTP_space,:) = err_mtx(1:end-EstimOpt.WTP_space,:).*err_mtx(EstimOpt.WTP_matrix,:);
% end
if isfield(EstimOpt, 'Drawskeep') && ~isempty(EstimOpt.Drawskeep) && EstimOpt.Drawskeep == 1
    Results.err = err_mtx;
end

if EstimOpt.StepVar > 0
    b_mtx = [b_mtx; EstimOpt.StepFun(err_mtx)];
end


%% Display Options
if EstimOpt.NoOutput == 1
    if EstimOpt.HessEstFix ~= 1
        cprintf(rgb('DarkOrange'),'WARNING: Setting HessEstFix to 1, output will not be generated anyway (EstimOpt.NoOutput = 1) \n')
    end
    EstimOpt.HessEstFix = 1;
end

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
differences = 'central differences of the analytical gradient'; % HessEstFix = 5
if ~(isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0)
    differences = 'central differences of the log-likelihood (hessianFromValues)';
end

if EstimOpt.NumGrad == 1 && EstimOpt.ApproxHess == 0
    cprintf(rgb('DarkOrange'),'WARNING: Setting user-supplied exact Hessian off - exact Hessian only available if analytical gradient on \n')
    EstimOpt.ApproxHess = 1;
end

if EstimOpt.RobustStd == 1 && (EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2)
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors, they do not matter for BHHH approximation of hessian \n')
end
if EstimOpt.RobustStd == 1
    EstimOpt.RobustStd = 0;
    cprintf(rgb('DarkOrange'),'WARNING: Setting off robust standard errors - LML does not compute them, the standard errors are from the inverse Hessian \n')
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


%% Rescructure data


INPUT.XXa = reshape(INPUT.Xa,[NAlt*NCT,NP,NVarA]);
INPUT.XXa = permute(INPUT.XXa, [1,3,2]);
INPUT.YY = reshape(INPUT.Y,[NAlt*NCT,NP]);

cprintf('Conducting pre-estimation calculations for ');
cprintf('*blue',[num2str(NGrid) ' ']);
cprintf('grid points. \n');
tocnote_00 = toc;

b_gird = reshape(err_mtx,[NVarA,NRep,NP]);
if EstimOpt.WTP_space > 0
    b_gird(1:end-EstimOpt.WTP_space,:,:) = b_gird(1:end-EstimOpt.WTP_space,:,:).*b_gird(EstimOpt.WTP_matrix,:,:);
end

GridProbs = zeros([NP,NRep]);
XXa = INPUT.XXa;
% parfor n = 1:NP
if ~any(isnan(XXa(:))) % faster version for complete dataset
    YYy = INPUT.YY==1;
    for n = 1:NP % switch parfor off for now and run Matlab in paralell processes instead
        U = reshape(XXa(:,:,n)*b_gird(:,:,n),[NAlt,NCT,NRep]);
        U = exp(U - max(U,[],1)); % rescale utility to avoid exploding
        U_sum = reshape(sum(U,1),[NCT,NRep]);
        YYy_n = YYy(:,n);
        U_selected = reshape(U(YYy_n(:,ones(NRep,1))),[NCT,NRep]);
        GridProbs(n,:) = prod(U_selected./U_sum,1);
    end
else
    for n = 1:NP % switch parfor off for now and run Matlab in paralell processes instead
        YnanInd = ~isnan(INPUT.YY(:,n));
        XXa_n = XXa(:,:,n);
        NAltCT = sum(reshape(YnanInd,[NAlt,NCT]),1); % alternatives in each choice task
        if any(NAltCT > 0 & NAltCT ~= max(NAltCT)) % not the same number: keep all rows of the answered tasks, without probability for the missing alternatives
            answered = repelem(NAltCT(:) > 0,NAlt);
            XXa_n(~YnanInd,:) = 0;
            U = XXa_n(answered,:)*b_gird(:,:,n);
            U(~YnanInd(answered),:) = -Inf;
            U = reshape(U,[NAlt,NCTMiss(n),NRep]);
            YnanInd = answered;
        else
            U = reshape(XXa_n(YnanInd,:)*b_gird(:,:,n),[NAltMiss(n),NCTMiss(n),NRep]);
        end
        U = exp(U - max(U,[],1)); % rescale utility to avoid exploding
        U_sum = reshape(sum(U,1),[NCTMiss(n),NRep]);
        YYy_n = INPUT.YY(:,n)==1;
        U_selected = reshape(U(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]);
        GridProbs(n,:) = prod(U_selected./U_sum,1);
    end
end
tocnote_01 = toc-tocnote_00;
cprintf(['Pre-estimation completed in ' num2str(tocnote_01) ' seconds ('  num2str(floor(tocnote_01/(60*60))) ' hours ' num2str(floor(rem(tocnote_01,60*60)/60)) ' minutes ' num2str(rem(tocnote_01,60)) ' seconds).\n\n']);


%% Estimation


LLfun = @(B) LL_lml_MATlike(GridProbs,b_mtx,INPUT.W,EstimOpt,OptimOpt,B);
held = EstimOpt.BActive(:) == 0;
if any(held) % the function given to the optimizer does not depend on the held parameters: no setting of the optimizer can move them away from their starting values
    LLfun = @(B) LL_lml_MATlike(GridProbs,b_mtx,INPUT.W,EstimOpt,OptimOpt,B.*~held+b0.*held);
end
if exist('hessian_at_solution','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end

if EstimOpt.ConstVarActive == 0
    if EstimOpt.HessEstFix == 0
        [Results.bhat,LL,Results.exitf,Results.output,Results.g,Results.hess] = fminunc(LLfun,b0,OptimOpt);
    else
        [Results.bhat,LL,Results.exitf,Results.output,Results.g] = fminunc(LLfun,b0,OptimOpt);
    end
    %     options_tmp = optimset('MaxFunEvals',1e100,'MaxIter',1e3,'TolFun',1e-6,'TolX',1e-6,'OutputFcn',@outputf);
    %     [Results.beta,LL,Results.exitf,Results.output] = fminsearch(LLfun,b0,options_tmp);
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


if isfield(Results_old,'MNL0') && isfield(Results_old.MNL0,'LL')
    LL0 = Results_old.MNL0.LL;
else
    LL0 = NaN; % no constants-only MNL in Results_old (DataCleanDCE returns it): the estimates are kept
end


%% Hessian calculations

if EstimOpt.NoOutput == 0

    LLfun2 = @(B) LL_lml(GridProbs,b_mtx,EstimOpt,B);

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

    if EstimOpt.HessEstFix == 0 % this will fail if there is no gradient available!
        try
            [Results.LLdetailed,Results.jacobian] = LLfun2(Results.bhat);
            Results.jacobian = Results.jacobian.*INPUT.W; % weighted once, like the jacobian of HessEstFix = 1
        catch % theErrorInfo
            Results.LLdetailed = LLfun2(Results.bhat);
            Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        end
    elseif EstimOpt.HessEstFix == 1
        if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
            [Results.LLdetailed,Results.jacobian] = LLfun2(Results.bhat);
            Results.jacobian = Results.jacobian.*INPUT.W(:,ones(1,size(Results.jacobian,2)));
        else
            Results.LLdetailed = LLfun2(Results.bhat);
            % the function differentiated is weighted: so is its value at bhat, and the result is not weighted again
            Results.jacobian = numdiff(@(B) INPUT.W.*LLfun2(B),INPUT.W.*Results.LLdetailed,Results.bhat,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
        end
    elseif EstimOpt.HessEstFix == 2
        [Results.LLdetailed] = LLfun2(Results.bhat);
        Results.jacobian = jacobianest(@(B) INPUT.W.*LLfun2(B),Results.bhat);
    elseif EstimOpt.HessEstFix == 3
        Results.LLdetailed = LLfun2(Results.bhat);
        Results.hess = hessian(@(B) sum(INPUT.W.*LLfun2(B)),Results.bhat);
    elseif EstimOpt.HessEstFix == 4
        cprintf(rgb('DarkOrange'),'WARNING: Changing EstimOpt.HessEstFix from 4 to 3 - analytical Hessian not available for LML \n')
        EstimOpt.HessEstFix = 3;
        Results.LLdetailed = LLfun2(Results.bhat);
        Results.hess = hessian(@(B) sum(INPUT.W.*LLfun2(B)),Results.bhat);
    elseif EstimOpt.HessEstFix == 5
        Results.LLdetailed = LLfun2(Results.bhat);
        if isequal(OptimOpt.GradObj,'on') && EstimOpt.NumGrad == 0
            Results.hess = hessianFromGradient(@(B) lmlGradient(LLfun2,INPUT.W,B),Results.bhat,EstimOpt.BActive);
        else
            [Results.hess,EstimOpt.HessEstFix] = hessianFromValues(@(B) sum(INPUT.W.*LLfun2(B)),Results.bhat,EstimOpt.BActive);
        end
    end
    R2 = mean(exp(-Results.LLdetailed./NCTMiss),1); % per choice task answered (NCTMiss = NCT without missing choice tasks)
    Results.LLdetailed = Results.LLdetailed.*INPUT.W;

    if EstimOpt.HessEstFix == 1 || EstimOpt.HessEstFix == 2
        Results.hess = bhhhHessian(Results.jacobian,INPUT.W);
    end
    EstimOpt.BLimit = (full(diag(Results.hess))' == 0 & EstimOpt.BActive == 1); % own curvature only: the cross terms are rounding noise in the numerical Hessian and NaN from fminunc for a parameter held at 0
    EstimOpt.BActive(EstimOpt.BLimit == 1) = 0; % zero curvature: report without SE, invert the rest
    Results.hess = Results.hess(EstimOpt.BActive == 1,EstimOpt.BActive == 1);
    [Results.ihess, Results.HessDiagnostics] = hessianInverse(Results.hess,'LML',true);
    Results.ihess = direcXpnd(Results.ihess,EstimOpt.BActive);
    Results.ihess = direcXpnd(Results.ihess',EstimOpt.BActive);

    % Hessian quality diagnostics (Tools/hessianDiagnostics): they only read the
    % matrices computed above and never change the estimate or its standard errors
    [Results.diagnostics,DiagnosticsTail] = dceHessDiagnostics(Results,EstimOpt,INPUT.W,'LML',LLfun2);
    if isfield(Results.diagnostics,'Identified') && isequal(Results.diagnostics.Identified,false) % the scores show that the small curvature is an error of the finite differences
        Results.ihess(:) = NaN; % not identified: no standard errors, as for a Hessian that is not positive definite
        Results.HessDiagnostics.ValidInference = false;
    end


    %% Output


    % save tmp11
    % return

    Results.LL = -LL;
    Results.b_mtx = b_mtx;
    Results.GridMat = GridMat;

    % Results.P = P_lml(Results.bhat,b_GridMat);
    err_tmp = unique(err_mtx','rows')';
    b_tmp = B_lml(err_tmp,EstimOpt);
    if EstimOpt.StepVar > 0
        b_tmp = [b_tmp; EstimOpt.StepFun(err_tmp)];
    end

    [Results.P,Results.DistStats,Results.GridPlot] = P_lml(b_tmp,Results.bhat,err_tmp,Results.ihess,EstimOpt);

    EstimOpt.params = length(b0) - sum(EstimOpt.BActive == 0) + sum(EstimOpt.BLimit == 1);
    Results.stats = [Results.LL;LL0;1-Results.LL/LL0;R2;((2*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

    %File Output
    Results.EstimOpt = EstimOpt;
    Results.OptimOpt = OptimOpt;
    Results.INPUT = INPUT;
    Results.Dist = EstimOpt.Dist';

    % return

    if EstimOpt.PlotIndx > 0
        EstimOpt.Plot = figure('units','normalized','outerposition',[0 0 1 1]);
        for i = 1:NVarA
    %         Grid_i = mean(reshape(GridMat(i,:), [10,NGrid/10]),1);
    %         P_tmp = sum(reshape(Results.P,[10,NGrid/10]),1);
            if rem(NVarA,2) == 0
                subplot(NVarA/2,2,i);
            else
                subplot(NVarA,1,i);
            end
    %         bar(Grid_i,P_tmp)
    %         tmp = sortrows([GridMat(i,:)',Results.P'])';
    %         plot(tmp(1,:),tmp(2,:))
            %plot(Results.GridPlot{i}',Results.P{i}')
            plot(Results.GridPlot(i,~isnan(Results.GridPlot(i,:)))',Results.P(i,~isnan(Results.P(i,:)))')
            title(EstimOpt.NamesA(i))
        end
        EstimOpt.Plot2 = gcf;
    end


    % save tmp2

    %% Output

    Template1 = {'Details'};
    Template2 = {'Details'};

    ST = {};
    Results.std = sqrt(diag(Results.ihess));
    Results.std(EstimOpt.BActive == 0) = NaN; % held parameters (and those without curvature) have no standard error
    % for i=1:length(Results.bhat)/EstimOpt.NVarA
    %     Results.(strcat('Details',num2str(i)))(1:NVarA,1) = Results.bhat(1+(i-1)*EstimOpt.NVarA:i*EstimOpt.NVarA);
    %     Results.(strcat('Details',num2str(i)))(1:NVarA,3:4) = [Results.std(1+(i-1)*EstimOpt.NVarA:i*EstimOpt.NVarA),pv(Results.bhat(1+(i-1)*EstimOpt.NVarA:i*EstimOpt.NVarA),Results.std(1+(i-1)*EstimOpt.NVarA:i*EstimOpt.NVarA))];
    %     Template1 = [Template1,{strcat('Details',num2str(i))}];
    %     Template2 = [Template2,{strcat('Details',num2str(i))}];
    %     Names.(strcat('Details',num2str(i))) = EstimOpt.NamesA;
    %     if i == 1 && length(Results.bhat)/EstimOpt.NVarA ~= 1
    %         Heads.(strcat('Details',num2str(i))) = {strcat('Segment ',num2str(i));'tc'};
    %     elseif i<length(Results.bhat)/EstimOpt.NVarA && length(Results.bhat)/EstimOpt.NVarA ~= 1
    %         Heads.(strcat('Details',num2str(i))) = {strcat('Segment ',num2str(i));'lc'};
    %     elseif i == length(Results.bhat)/EstimOpt.NVarA && length(Results.bhat)/EstimOpt.NVarA ~= 1
    %         Heads.(strcat('Details',num2str(i))) = {strcat('Segment ',num2str(i));'lb'};
    %     else
    %         Heads.(strcat('Details',num2str(i))) = {strcat('Segment ',num2str(i));'tb'};
    %     end
    % end
    Heads.Details = {};
    if any(EstimOpt.Dist == 0 | EstimOpt.Dist == 1)
        type = ' (dist. approx.)';
        CorNOrder = EstimOpt.NOrder;
    elseif any(EstimOpt.Dist == 2 | EstimOpt.Dist == 3)
        type = ' (Legendre poly)';
        CorNOrder = EstimOpt.NOrder;
    elseif any(EstimOpt.Dist == 4)
        type = ' (step function)';
        CorNOrder = EstimOpt.NOrder-1;
    elseif any(EstimOpt.Dist == 5 | EstimOpt.Dist == 6 | EstimOpt.Dist == 7 | EstimOpt.Dist == 8)
        type = ' (spline knots)';
        CorNOrder = EstimOpt.NOrder+1;
    else
        type = '';
    end

    % Results.bhat holds the parameters of the approximating functions by segment
    % (order) and, within a segment, by attribute, without the attributes whose
    % function has no parameter of that segment; then, with FullCov = 1, the
    % correlation terms of the pairs of attributes (2,1), (3,1), ..., (3,2), ...;
    % then the parameters of EstimOpt.StepFun. The table has a group of columns
    % for each segment, one for each second attribute of the pairs (the row is
    % the first attribute) and groups for StepFun (not related to the rows).
    % Cells without a parameter are NaN.
    NParA = (EstimOpt.Dist >= 0 & EstimOpt.Dist <= 3)*EstimOpt.NOrder + (EstimOpt.Dist == 4)*(EstimOpt.NOrder-1) + (EstimOpt.Dist >= 5 & EstimOpt.Dist <= 8)*(EstimOpt.NOrder+1);
    if length(unique((EstimOpt.Dist >= 0 & EstimOpt.Dist <= 1) + 2*(EstimOpt.Dist >= 2 & EstimOpt.Dist <= 3) + 3*(EstimOpt.Dist == 4) + 4*(EstimOpt.Dist >= 5 & EstimOpt.Dist <= 8))) > 1
        type = ''; % functions of different kinds: the column 'dist.' names the one of each attribute
    end
    TableRows = cell(1,0); % rows of each group of columns
    for i = 1:max(NParA)
        TableRows = [TableRows,{find(NParA >= i)}]; %#ok<AGROW>
        Heads.Details = [Heads.Details;{strcat('Segment ',num2str(i),type)}];
    end
    if EstimOpt.FullCov == 1
        for i = 1:NVarA-1
            TableRows = [TableRows,{i+1:NVarA}]; %#ok<AGROW>
            Heads.Details = [Heads.Details;{['Correlation with ',EstimOpt.NamesA{i}]}];
        end
    end
    for i = 1:ceil(EstimOpt.StepVar/NVarA)
        TableRows = [TableRows,{1:min(NVarA,EstimOpt.StepVar-(i-1)*NVarA)}]; %#ok<AGROW>
        Heads.Details = [Heads.Details;{['User''s step function ',num2str(i)]}];
    end
    Results.Details = NaN(NVarA,4*length(TableRows));
    Results.Details(:,2:4:end) = 0;
    k = 0;
    for i = 1:length(TableRows)
        par = k + (1:length(TableRows{i})); k = par(end);
        Results.Details(TableRows{i},i*4-3) = Results.bhat(par);
        Results.Details(TableRows{i},i*4-1:i*4) = [Results.std(par),pv(Results.bhat(par),Results.std(par))];
    end
    Heads.Details = [Heads.Details;{'tb'}];

    Names.Details = EstimOpt.NamesA;

    %% Tworzenie naglowka

    Head = cell(1,2);
    if EstimOpt.FullCov == 0
        Head(1,1) = {'LML_d'};
    else
        Head(1,1) = {'LML'};
    end

    if EstimOpt.WTP_space > 0
        Head(1,2) = {'in WTP-space'};
    else
        Head(1,2) = {'in preference-space'};
    end

    %% Tworzenie stopki

    Tail = cell(18,2);
    Tail(2,1) = {'Model diagnostics'};
    Tail(3:18,1) = {'LL at convergence';'LL at constant(s) only';strcat('McFadden''s pseudo-R',char(178));strcat('Ben-Akiva-Lerman''s pseudo-R',char(178));'AIC/n';'BIC/n';'n (observations)';'r (respondents)';'k (parameters)';'';'Estimation method';'Simulation with';'Grid points';'Optimization method';'Gradient';'Hessian'};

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

    Tail(15,2) = {num2str(NGrid)};
    Tail(16,2) = {OptimOpt.Algorithm};

    if strcmp(OptimOpt.GradObj,'on')
        if EstimOpt.NumGrad == 0
            Tail(17,2) = {'user-supplied, analytical'};
        else
            Tail(17,2) = {['user-supplied, numerical ',num2str(OptimOpt.FinDiffType)]};
        end
    else
        Tail(17,2) = {['built-in, ',num2str(OptimOpt.FinDiffType)]};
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
    Tail(18,2) = {outHessian};

    % Hessian quality diagnostics printed next to the 'Hessian' row and saved in
    % the .xlsx output; the same numbers are in Results.diagnostics
    if exist('DiagnosticsTail','var') && ~isempty(DiagnosticsTail)
        Tail = [Tail; DiagnosticsTail];
    end

    %% Statistics

    Statistics.Bounds = EstimOpt.Bounds;
    Statistics.Quantile = Results.DistStats(:,3:end,1);
    Statistics.Mean(:,1) = Results.DistStats(:,1,1);
    Statistics.Mean(:,3:4) = [Results.DistStats(:,1,2),pv(Results.DistStats(:,1,1),Results.DistStats(:,1,2))];
    Statistics.Sd(:,1) = Results.DistStats(:,2,1);
    Statistics.Sd(:,3:4) = [Results.DistStats(:,2,2),pv(Results.DistStats(:,2,1),Results.DistStats(:,2,2))];

    Names.Statistics = EstimOpt.NamesA;
    Heads.StatisticsQ = {'q0.025','q0.1','q0.25','q0.5','q0.75','q0.9','q0.975'};
    EstimOpt.StatTypes = ['b','b','m','m','m','m','m','m','m','m','q','q','q','q','q','q','q'];

    if EstimOpt.Display~=0

        Results.Dist = EstimOpt.Dist;

        if nargout('genOutput') >= 3 % Tools of 2026-12-24 or later: also the paths of the results file and the log
            [Results.R_out,Results.OutputFile,Results.OutputLog] = genOutput(EstimOpt, Results, Head, Tail, Names, Template1, Template2, Heads, ST, 'lml', Statistics);
        else % older Tools
            Results.R_out = genOutput(EstimOpt, Results, Head, Tail, Names, Template1, Template2, Heads, ST, 'lml', Statistics);
        end
    end
else
    Results.LL = -LL;
    Results.b_mtx = b_mtx;
    Results.GridMat = GridMat;
    EstimOpt.params = length(b0) - sum(EstimOpt.BActive == 0); % This may need a correction (Does not work when BLimit is ~= 0)
    Results.stats = [Results.LL;LL0;1-Results.LL/LL0;NaN;((2*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;((log(EstimOpt.NObs)*EstimOpt.params-2*Results.LL))/EstimOpt.NObs;EstimOpt.NObs;EstimOpt.NP;EstimOpt.params];

end

function g = lmlGradient(fun,W,b)
% Analytical gradient of the weighted negative log-likelihood.
[~,j] = fun(b);
g = sum(j.*W,1)';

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

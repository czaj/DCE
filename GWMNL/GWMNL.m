function Results = GWMNL(INPUT,Results_old,EstimOpt,OptimOpt)
% GWMNL creates Geographically Weighted Multinomial Logit Model.
%
% Syntax:   GWMNL(INPUT,EstimOpt,OptimOpt)
%           GWMNL(INPUT,Results_old,EstimOpt,OptimOpt)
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
% INPUT.Crds (required) - NP x 2, the coordinates of each respondent. For each location an MNL is estimated in which the respondents are weighted by
% distance. INPUT.Crds2 - further variables that weight the respondents (one row for each), with EstimOpt.BandVal2 (their bandwidths; BandIndx assigns the columns to them).
% All choice tasks have to be answered; INPUT.Xm, Xs and W are not used. There is no results table and no results file: use the fields of Results (bhat and
% std are NVarA x NP). Results of BandSearch: BandVal and CV, which is the AIC that the search minimises, not a cross-validation score.
%
% GWMNL uses bandwidth:
% •	BandType = 1; by default uses global bandwidth, set to 2 for spatially varying bandwidth, set to 3 for square root of spatially varying bandwidth
% •	BandSearch = 0; model uses fixed bandwidth as provided in BandVal; set to 1 to find optimal bandwidth value
% •	BandVal = 3; default bandwidth value
% •	BandLower = 0; bandwidth lower bound
% •	BandUpper = 5; bandwidth upper bound
% •	Clustered = 1; standard errors clustered by respondent, none for local models with fewer effective respondents than parameters + 1; 0 - from the inverse of the Hessian
% •	WeightSum = 1; no particular summing, set to 2 for summing to 1, set to 3 for summing to NP
% •	StartMatFull = 0; every local model starts from the estimates of the one before it (in WTP-space from its own maximum in preference space); 1 - from its own column of a
%   matrix NVarA x NP: Results.GWMNL.b0, the global B_backup or, in a second run, the estimates of the first one in Results
% •	BStrap = 0; set to 1 for bootstrapping (from MATLAB's random stream: set it with rng)
% o	NBStrap = 100; No of bootstrap replications
%
%
% General basics:
% •	DataFile – not read by the package (the demo scripts keep the name of their data file in it)
% •	Display – the progress is printed whatever its value
% •	WTP_space – 0; GWMNL in preference space. For WTP space the number of monetary attributes, which are the last columns of INPUT.Xa
% •	NCT - Number of choice tasks per person
% •	NAlt - Number of alternatives
% •	NP – Number of respondents
%
%
% Variables options:
% •	NamesA – Names of variables in list e.g. {'-Opt out';'-Cost (EUR)'}
% •	ConstVarActive and BActive – not available in GWMNL
%
%
% Modelling options from DataCleanDCE:
% •	NumGrad = 0; uses analytical gradient in calculations, set to 1 for numerical gradient
% •	HessEstFix = 5: how the Hessian for the standard errors is calculated. Options:
% o	5 - use central differences of the analytical gradient at the estimates of each local model; changed to 1 with a numerical gradient,
% o	1 - use the analytical Hessian (formula of Dekker, 2014),
% o	any other value - use the Hessian of the optimizer (0, the default until December 2026); changed to 1, with a message, with a numerical gradient, with L-BFGS, with a user-supplied Hessian and
%   when a parameter is exactly 0. If a failed line search left the Hessian of another point, it is calculated again for that location
%
% Example:
%    Results.GWMNL = GWMNL(INPUT,Results,EstimOpt,OptimOpt);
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
Results.stats = [];


%% Check data and inputs


if nargin < 3
    error('Too few input arguments for GWMNL(INPUT,EstimOpt,OptimOpt)')
elseif nargin == 3 % GWMNL(INPUT,EstimOpt,OptimOpt), without earlier results
    OptimOpt = EstimOpt;
    EstimOpt = Results_old;
    Results_old = struct();
end

warning off MATLAB:mir_warning_maybe_uninitialized_temporary

format shortG;
format compact;



disp(' ');
disp('__________________________________________________________________________________________________________________');
disp(' ');
disp('Estimating Geographically Weighted MNL model ...')
if isfield(EstimOpt, 'WTP_space') == 0
    EstimOpt.WTP_space = 0;
    EstimOpt.WTP_matrix = [];
elseif EstimOpt.WTP_space == 0;
	EstimOpt.WTP_matrix = [];
end
if EstimOpt.WTP_space > 0
    disp('in WTP-space ...')
else
    disp('in preference-space ...')
end
if EstimOpt.WTP_space > 0
	if isfield(EstimOpt, 'WTP_matrix') == 0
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
	end
end


if isfield(EstimOpt,'HessEstFix') == 0
    EstimOpt.HessEstFix = 5;
end

if isfield(EstimOpt,'NamesA') == 0 || isempty(EstimOpt.NamesA) || length(EstimOpt.NamesA) ~= EstimOpt.NVarA
    EstimOpt.NamesA = (1:EstimOpt.NVarA)';
    EstimOpt.NamesA = cellstr(num2str(EstimOpt.NamesA));
elseif size(EstimOpt.NamesA,1) ~= EstimOpt.NVarA
    EstimOpt.NamesA = EstimOpt.NamesA';
end


if isfield(EstimOpt, 'BandType') == 0
    EstimOpt.BandType =1; % global bandwidth
end

if isfield(EstimOpt, 'BandVal') == 0
    EstimOpt.BandVal =3; % global bandwidth value
end


if isfield(EstimOpt, 'BandSearch') == 0
    EstimOpt.BandSearch = 0; % Estimate model, without Bandwidth search
end
if EstimOpt.BandType == 1
    disp('with global bandwidth')
elseif EstimOpt.BandType == 2
    disp('with spatially varying bandwidth')
elseif EstimOpt.BandType == 3
    disp('with square root of spatially varying bandwidth')
end


if isfield(EstimOpt, 'Clustered') == 0
    EstimOpt.Clustered =1;
end
if isfield(EstimOpt, 'WeightSum') == 0
    EstimOpt.WeightSum =1; % no particular summing, 2 - summing to 1, 3- summing to NP
end
if isfield(EstimOpt, 'BandLower') == 0
    EstimOpt.BandLower =0; %
end
if isfield(EstimOpt, 'BandUpper') == 0
    EstimOpt.BandUpper = 5; %
end

if EstimOpt.Clustered == 1
    disp('with clustered standard errors')
end

if EstimOpt.BandSearch == 0
    disp(['Model estimated with fixed bandwidth value = ' ,num2str(EstimOpt.BandVal,'%2.4f')])
else
    disp('Multiple models will be estimated to find optimal bandwidth value')
end

if isfield(INPUT, 'Crds') == 0
   error('GWMNL:Crds','Coordinates are misspecified - INPUT.Crds is missing (%d x 2, one row for each respondent)',EstimOpt.NP)
elseif size(INPUT.Crds,1) ~= EstimOpt.NP || size(INPUT.Crds,2) ~= 2
   error('GWMNL:Crds','Coordinates are misspecified - INPUT.Crds must be %d x 2 (one row for each respondent), it is %d x %d',EstimOpt.NP,size(INPUT.Crds,1),size(INPUT.Crds,2))
end
if isfield(INPUT, 'Crds2') && ~isempty(INPUT.Crds2) && size(INPUT.Crds2,1) ~= EstimOpt.NP
   error('GWMNL:Crds2','INPUT.Crds2 (variables of the additional weights) must have %d rows (one for each respondent), it is %d x %d',EstimOpt.NP,size(INPUT.Crds2,1),size(INPUT.Crds2,2))
end
if any(all(isnan(reshape(INPUT.Y,EstimOpt.NAlt,[])),1))
   error('GWMNL:MissingData','GWMNL does not handle missing choice tasks - every respondent must have answered all of them')
end
if isfield(INPUT,'W') && any(INPUT.W ~= 1)
   cprintf(rgb('DarkOrange'), 'WARNING: INPUT.W (weights of the respondents) is not used by GWMNL - the local models are weighted by the kernel only \n')
end

if isfield(INPUT, 'Crds2') == 0 || size(INPUT.Crds2,1) ~= EstimOpt.NP
   disp('Only geographical weights included')
   EstimOpt.BandNo = 0;
else
   if isfield(EstimOpt, 'BandIndx') == 0 || length(EstimOpt.BandIndx)~= size(INPUT.Crds2,2)
       cprintf(rgb('DarkOrange'), 'WARNING: Incorrectly specified EstimOpt.BandIndx - assuming only one bandwidth parameter\n')
       EstimOpt.BandIndx = ones(1,size(INPUT.Crds2,2));
       EstimOpt.BandNo = length(unique(EstimOpt.BandIndx));
   else
       EstimOpt.BandIndx = EstimOpt.BandIndx(:)';
       EstimOpt.BandNo = length(unique(EstimOpt.BandIndx));
   end
   if isfield(EstimOpt, 'BandVal2') == 0 || length(EstimOpt.BandVal2)~= EstimOpt.BandNo
      error('Misspecified values of bandwidth parameters for additional weights')
   else
       EstimOpt.BandVal2 = EstimOpt.BandVal2(:);
   end
end

if EstimOpt.BandSearch == 1 && EstimOpt.BandNo > 0
   error('BandSearch does not work with additional bandwidth parameters')
end
if EstimOpt.BandType ~= 1 && EstimOpt.BandNo > 0
   error('GWMNL:BandType','EstimOpt.BandType = 2 and 3 (ranks of the locations) do not work with additional weights (INPUT.Crds2)')
end
if isfield(EstimOpt, 'BStrap') == 0
    EstimOpt.BStrap = 0; % No bootstraping
end

if isfield(EstimOpt, 'NBStrap') == 0
    EstimOpt.NBStrap = 100; % No of bootstrap replications
end
%% Starting values

if isfield(EstimOpt,'StartMatFull') && EstimOpt.StartMatFull == 1
    bBackup = startFromBackup(EstimOpt,{[EstimOpt.NVarA EstimOpt.NP]},'GWMNL',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'GWMNL') && isfield(Results_old.GWMNL,'b0') && ...
            isequal(size(Results_old.GWMNL.b0), [EstimOpt.NVarA, EstimOpt.NP])
        b0 = Results_old.GWMNL.b0;
        disp('Using provided GWMNL starting values')
    elseif ~isempty(bBackup)
        b0 = bBackup;
    else
        error('No starting values - use EstimOpt.StartMatFull = 0 and run MNL first, or EstimOpt.UseBackup = 1 to go on from the local models that an interrupted GWMNL has left in B_backup');
    end
    BNow = b0; % the estimates of the local models, kept in B_backup

else
    EstimOpt.StartMatFull = 0;
    bBackup = startFromBackup(EstimOpt,EstimOpt.NVarA,'GWMNL',Results_old,INPUT); % values in the global B_backup, [] if there are none to start from
    if isfield(Results_old,'GWMNL') && isfield(Results_old.GWMNL,'b0') && ...
            isvector(Results_old.GWMNL.b0) && numel(Results_old.GWMNL.b0) == EstimOpt.NVarA
        b0 = Results_old.GWMNL.b0(:);
        disp('Using provided GWMNL starting values')
    elseif ~isempty(bBackup)
        b0 = bBackup;
    elseif isfield(Results_old,'MNL') && isfield(Results_old.MNL,'bhat') && length(Results_old.MNL.bhat) == EstimOpt.NVarA  % MNL starting values provided
        disp('Using MNL results as starting values')
        Results_old.MNL.b0_old = Results_old.MNL.bhat;
        if length(Results_old.MNL.b0_old) ~= EstimOpt.NVarA
            cprintf(rgb('DarkOrange'), 'WARNING: Incorrect no. of starting values or model specification \n')
            Results_old.MNL = rmfield(Results_old.MNL,'b0_old');
        else
            b0 = Results_old.MNL.b0_old(:);
        end
    else
        error('No starting values - run MNL first');
    end
    BNow = b0(:, ones(EstimOpt.NP,1)); % the estimates of the local models, kept in B_backup

end
if any(~isfinite(b0(:))) % the likelihood has a floor there, too
    error('GWMNL:NonFiniteStart','The GWMNL starting values are not finite.')
end

%% Optimization Options

if (isfield(EstimOpt, 'ConstVarActive') == 0 || EstimOpt.ConstVarActive == 0) && isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied')
    if EstimOpt.Display ~= 0
        cprintf(rgb('DarkOrange'), 'WARNING: Setting user-supplied Hessian off - quasi-newton algorithm does not use it anyway \n')
    end
    OptimOpt.Hessian = 'off';
end
if (EstimOpt.HessEstFix == 5 && EstimOpt.NumGrad ~= 0) || (~any(EstimOpt.HessEstFix == [1 5]) && ((EstimOpt.NumGrad == 1 && isequal(OptimOpt.GradObj,'on')) || (isequal(OptimOpt.Algorithm,'quasi-newton') && strncmp(optimHessianApproximation(OptimOpt),'lbfgs',5)) || (~isequal(OptimOpt.Algorithm,'quasi-newton') && isequal(OptimOpt.Hessian,'user-supplied'))))
    % The Hessian the optimizer returns is not the observed one here: fminunc differences a gradient
    % that is itself a finite difference, with L-BFGS it returns none, and with the user-supplied Hessian
    % the outer product of the scores, which cannot stand on both sides of the clustered sandwich.
    cprintf(rgb('DarkOrange'), 'WARNING: Changing EstimOpt.HessEstFix from %d to 1 (Dekker (2014) formula) - the Hessian retained from the optimization gives no valid standard errors with a numerical gradient, with L-BFGS or with the user-supplied (BHHH) Hessian \n',EstimOpt.HessEstFix)
    EstimOpt.HessEstFix = 1;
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
        case 1
            cprintf('*Black','ex-post using Dekker (2014) formula \n')
        case 5
            cprintf('*Black','ex-post calculated as central differences of the analytical gradient \n')
        otherwise
            cprintf('*Black','retained from optimization \n')
    end
else
    if strcmp(OptimOpt.Hessian,'user-supplied')
        cprintf('Hessian: '); cprintf('*Black','user-supplied, BHHH, ')
    else
        cprintf('Hessian: '); cprintf('*Black',['built-in, ' optimHessianApproximation(OptimOpt) ', '])
    end
    switch EstimOpt.HessEstFix
        case 1
            cprintf('*Black','ex-post using Dekker (2014) formula \n')
        case 5
            cprintf('*Black','ex-post calculated as central differences of the analytical gradient \n')
        otherwise
            cprintf('*Black','retained from optimization \n')
    end
end


%% Weights computations and BandWidth search
OptimOpt.Diagnostics = 'off';
OptimOpt.Display = 'off';
OptimOpt.OutputFcn = {};

% finding set of unique coordinates
if EstimOpt.BandNo == 0
    Crds = unique(INPUT.Crds, 'rows');
    NoReg = size(Crds,1); % no. of local regressions to run
    CrdsVec = pdist(INPUT.Crds);
    CrdsMat = squareform(CrdsVec);
else
    Crds = unique([INPUT.Crds, INPUT.Crds2], 'rows');
    NoReg = size(Crds,1); % no. of local regressions to run
    CrdsVec = pdist(INPUT.Crds);
    CrdsMat = squareform(CrdsVec);
    CrdsMat2 = zeros(EstimOpt.NP,EstimOpt.NP,EstimOpt.BandNo);
    BandIndx = unique(EstimOpt.BandIndx);
    for i = 1:EstimOpt.BandNo
        CrdsVec2 = pdist(INPUT.Crds2(:,EstimOpt.BandIndx==BandIndx(i)));
        CrdsMat2(:,:, i) = squareform(CrdsVec2);
    end
end




if EstimOpt.BandSearch ~= 0
    tic
    disp(' ')
    disp('Starting Bandwidth search... ')
    disp(['in interval: [',num2str(EstimOpt.BandLower,'%3.4f'),', ',num2str(EstimOpt.BandUpper,'%3.4f'), ']' ])
    EstimOpt.b0 = b0;
    FunCV = @(B) BandSearch(INPUT.Y, INPUT.Xa,INPUT.Crds, Crds, CrdsMat ,NoReg, EstimOpt,OptimOpt,B);
    %[Results.BandVal, Results.CV, Results.exitfCV] = fminsearch(FunCV, EstimOpt.BandVal, optimset('OutputFcn',@outputf_gw));
    [Results.BandVal, Results.CV, Results.exitfCV] = fminbnd(FunCV, EstimOpt.BandLower,EstimOpt.BandUpper,  optimset('OutputFcn',@outputf_gw));
    disp(['Bandwidth value found = ',num2str(Results.BandVal,'%3.4f')])
    Results.tocnoteCV = toc;
    disp(['BandWidth search took ' num2str(Results.tocnoteCV) ' seconds ('  num2str(floor(Results.tocnoteCV/(60*60))) ' hours ' num2str(floor(rem(Results.tocnoteCV,60*60)/60)) ' minutes ' num2str(rem(Results.tocnoteCV,60)) ' seconds).']);
    disp(' ')
    disp('Proceeding with model estimation:')
    EstimOpt.BandVal = Results.BandVal;
end



if EstimOpt.BandType == 1 % global kernel
    Weights = exp(-0.5*(CrdsMat/EstimOpt.BandVal).^2);

else % spatially varying kernel
    CrdsVec2 = pdist(Crds);
    CrdsMat2 = squareform(CrdsVec2);
    Rij = zeros(EstimOpt.NP, EstimOpt.NP);
    for i = 1:NoReg

       [B,I] = sort(CrdsMat2(:,i));
       Rtmp = (0:NoReg-1)';
       %Rtmp = Rtmp(I);
       CrdsX = Crds(I,:);
       FindIndx = find(INPUT.Crds(:,1) == Crds(i,1) & INPUT.Crds(:,2) == Crds(i,2));
       for j =1:NoReg
           FindIndx2 = find(INPUT.Crds(:,1) == CrdsX(j,1) & INPUT.Crds(:,2) == CrdsX(j,2));
           Rij(FindIndx2, FindIndx) = Rtmp(j);
       end
    end
    Results.Rij = Rij;
    if EstimOpt.BandType == 2
        Weights = exp(-Rij/EstimOpt.BandVal);
    else
        Weights = exp(-(Rij.^0.5)/EstimOpt.BandVal);
    end
end
if EstimOpt.BandNo > 0
     for i = 1:EstimOpt.BandNo
        Weights = Weights.*exp(-0.5*(CrdsMat2(:,:,i)/EstimOpt.BandVal2(i)).^2);
     end
end
%% Estimation

HX = zeros(NoReg,1);
LLX = zeros(NoReg,1); % sum of LL from given location
LLXX = zeros(NoReg,1); % sum of all LL for every model
LLXXX = zeros(NoReg,1); % sum of all LL for every model, but weighted
%Ytmp = reshape(Y, EstimOpt.NAlt*EstimOpt.NCT, EstimOpt.NP);
%XXa = reshape(Xa, EstimOpt.NAlt*EstimOpt.NCT, EstimOpt.NP, EstimOpt.NVarA);
Xtmp = reshape(INPUT.Xa, EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP, EstimOpt.NVarA);
Xstar = Xtmp(2:end,:,:)- Xtmp(ones(EstimOpt.NAlt-1,1),:,:);
Xstar = reshape(Xstar, (EstimOpt.NAlt-1)*EstimOpt.NCT*EstimOpt.NP, EstimOpt.NVarA);
Xstar(isnan(Xstar)) = 0; % missing alternatives (the last ones, with probability 0)

LocNoX = zeros(NoReg,1); % no. of locations
NEff = Inf(NoReg,1); % effective no. of respondents of a local model (clustered standard errors)

tic
% OptimOpt.Algorithm = 'trust-region';
% OptimOpt.Hessian = 'off';

if exist('hessian_at_solution','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
b00 = b0; % the starting values given, before the local models change b0
if EstimOpt.BStrap == 0
    Results.bhat = zeros(EstimOpt.NVarA, EstimOpt.NP);
    Results.std = zeros(EstimOpt.NVarA, EstimOpt.NP);
    Results.ihess = zeros(EstimOpt.NVarA,EstimOpt.NVarA, EstimOpt.NP);
    Results.LL = zeros(EstimOpt.NP,1);
    Results.exitf = zeros(EstimOpt.NP,1);

    for n = 1:NoReg
        disp(['Estimating ', num2str(n,'%1.0f'), '/', num2str(NoReg, '%1.0f'), ' model'])
        if EstimOpt.BandNo == 0
            FindIndx = find(INPUT.Crds(:,1) == Crds(n,1) & INPUT.Crds(:,2) == Crds(n,2));
        else
            TmpX = INPUT.Crds(:,1) == Crds(n,1) & INPUT.Crds(:,2) == Crds(n,2);
            for aa = 1:size(INPUT.Crds2,2)
                TmpX = TmpX & INPUT.Crds2(:,aa) == Crds(n,2+aa);
            end
            FindIndx = find(TmpX);
        end
        LocNo = length(FindIndx);
        LocNoX(n) = LocNo;
        if EstimOpt.WeightSum == 1
            Weights_n = Weights(:,FindIndx(1));
        elseif EstimOpt.WeightSum == 2
            Weights_n = Weights(:,FindIndx(1))/sum(Weights(:,FindIndx(1)),1);
        elseif EstimOpt.WeightSum == 3
            Weights_n = Weights(:,FindIndx(1))/sum(Weights(:,FindIndx(1)),1)*EstimOpt.NP;
        end

        %Weights_n = ones(EstimOpt.NP,1);
       % Weights_n = ones(EstimOpt.NP,1)/4.34766037059130;
        LLfun = @(B) LL_gwmnl_MATlike(INPUT.Y, INPUT.Xa, Weights_n, EstimOpt,OptimOpt,B);
        if EstimOpt.StartMatFull == 1
            %[bhat, LL, exitf, output, g, hess] = fminunc(LLfun, b0(:,FindIndx(1)), OptimOpt);
            if any(EstimOpt.HessEstFix == [1 5])
                [bhat, LL, exitf] = fminunc(LLfun, b0(:,FindIndx(1)), OptimOpt);
            else
                [bhat, LL, exitf, ~, g, hess] = fminunc(LLfun, b0(:,FindIndx(1)), OptimOpt);
            end
        else
            if EstimOpt.WTP_space > 0 % not from the previous location: its WTP may be infinite, and the optimizer does not come back from there
                b0 = gwmnlStart(INPUT.Y,INPUT.Xa,Weights_n,EstimOpt,OptimOpt,b00);
            end
            %[bhat, LL, exitf, output, g, hess] = fminunc(LLfun, b0, OptimOpt);
            if any(EstimOpt.HessEstFix == [1 5])
                [bhat, LL, exitf] = fminunc(LLfun, b0, OptimOpt);
            else
                [bhat, LL, exitf, ~, g, hess] = fminunc(LLfun, b0, OptimOpt);
            end
            b0 = bhat;
        end
        if EstimOpt.HessEstFix == 5
            hess = hessianFromGradient(@(B) gwmnlGradient(LLfun,B),bhat);
        end
        if ~any(EstimOpt.HessEstFix == [1 5]) && any(~isfinite(hess(:)))
            % The step with which fminunc differences is zero for a parameter that is exactly 0 (one without effect on the
            % likelihood that started there): NaN.
            cprintf(rgb('DarkOrange'), 'WARNING: Changing EstimOpt.HessEstFix from %d to 1 (Dekker (2014) formula) for this and the following locations - the Hessian retained from the optimization is not finite, as happens when a parameter has no effect and stays at 0 \n',EstimOpt.HessEstFix)
            EstimOpt.HessEstFix = 1;
        end
        if ~any(EstimOpt.HessEstFix == [1 5]) && isequal(OptimOpt.GradObj,'on') && isequal(OptimOpt.Algorithm,'quasi-newton')
            [~,gSolution] = LLfun(bhat);
            if ~hessian_at_solution(struct('hess',hess,'g',g),gSolution,true(EstimOpt.NVarA,1))
                cprintf(rgb('DarkOrange'), 'WARNING: The last line search failed and the Hessian retained from the optimization is not that of the solution - it is calculated again as central differences of the gradient \n')
                hess = hessianFromGradient(@(B) gwmnlGradient(LLfun,B),bhat);
            end
        end
        Results.bhat(:, FindIndx) =bhat(:, ones(LocNo,1));
        [LL,J, probs, D] = LL_gwmnl_bs(INPUT.Y, INPUT.Xa,EstimOpt,bhat);
        if EstimOpt.WTP_space > 0 % in WTP-space the derivatives of utility with respect to the parameters take the place of the attributes
            Xtmp = reshape(D, EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP, EstimOpt.NVarA);
            Xstar = Xtmp(2:end,:,:)- Xtmp(ones(EstimOpt.NAlt-1,1),:,:);
            Xstar = reshape(Xstar, (EstimOpt.NAlt-1)*EstimOpt.NCT*EstimOpt.NP, EstimOpt.NVarA);
        end
        LL = reshape(LL, EstimOpt.NAlt, EstimOpt.NCT*EstimOpt.NP);
        LL = LL(2:end,:);
        Weights_tmp = Weights_n;
        Weights_n = reshape(Weights_n(:, ones(EstimOpt.NCT*(EstimOpt.NAlt-1),1))',EstimOpt.NCT*(EstimOpt.NAlt-1)*EstimOpt.NP,1) ;
        XXstar = Xstar.*sqrt(Weights_n(:, ones(EstimOpt.NVarA,1)));
        % To dodałem
        VXl = zeros(EstimOpt.NVarA, (EstimOpt.NAlt-1)*EstimOpt.NCT*EstimOpt.NP);
        for j = 1:EstimOpt.NCT*EstimOpt.NP
            Vloc = -LL(:,j)*LL(:,j)'+diag(LL(:,j));
            VXl(:, (j-1)*(EstimOpt.NAlt-1)+1:j*(EstimOpt.NAlt-1)) = XXstar((j-1)*(EstimOpt.NAlt-1)+1:j*(EstimOpt.NAlt-1),:)'*Vloc;
        end
        if EstimOpt.HessEstFix == 1 % use Dekker formula
            Omega = VXl*XXstar;
        else
           Omega = full(hess); % sparse with the built-in Hessian of the trust-region algorithm
        end
        Indx1 = [];
        Indx2 = [];
        for j = 1:length(FindIndx)
            Indx1 = [Indx1, (FindIndx(j)-1)*EstimOpt.NCT*(EstimOpt.NAlt-1)+1:FindIndx(j)*EstimOpt.NCT*(EstimOpt.NAlt-1)];
            Indx2 = [Indx2, (FindIndx(j)-1)*EstimOpt.NCT+1:FindIndx(j)*EstimOpt.NCT];
        end

        free = full(diag(Omega)) ~= 0; % a parameter without effect on the likelihood has no curvature: no standard error, the others keep theirs
        InvOmega = zeros(EstimOpt.NVarA);
        InvOmega(free,free) = inv(Omega(free,free));
        if EstimOpt.Clustered == 1
            J = J.*Weights_n(1:EstimOpt.NAlt-1:end,ones(EstimOpt.NVarA,1));
            J = reshape(J, EstimOpt.NCT, EstimOpt.NP, EstimOpt.NVarA);
            J = reshape(sum(J,1),[EstimOpt.NP,EstimOpt.NVarA]);
            U = J'*J;
            InvOmega = InvOmega*U*InvOmega;
        end

        %InvOm = Omega\(XXstar');
        stdx = sqrt(diag(InvOmega));
        stdx(~free) = NaN;
        Results.ihess(:,:,FindIndx) = InvOmega(:,:, ones(LocNo,1));
        Results.std(:, FindIndx) =stdx(:, ones(LocNo,1));
        HX(n) = trace(XXstar(Indx1,:)*InvOmega*VXl(:,Indx1));
        LLX(n) = sum(probs(Indx2));
        LLXX(n) = sum(probs);
        probs = reshape(probs, EstimOpt.NCT, EstimOpt.NP);
        LLXXX(n) = sum(sum(probs'.*Weights_tmp(:, ones(1,EstimOpt.NCT))));
        if EstimOpt.Clustered == 1
            % From G respondents the clustered covariance matrix has a rank of G-1 at most, because their weighted scores sum to
            % zero: it is singular for G <= NVarA, and zero for a respondent who is alone in his local model.
            NEff(n) = sum(Weights_tmp)^2/sum(Weights_tmp.^2);
            if NEff(n) < EstimOpt.NVarA+1
                Results.ihess(:,:,FindIndx) = NaN;
                Results.std(:,FindIndx) = NaN;
            end
        end
        %Results.LL(FindIndx) = -LL;
        Results.exitf(FindIndx) = exitf;

        BNow(:, FindIndx) = bhat(:, ones(LocNo,1));
        keepBackup(BNow)
    end
    if any(NEff < EstimOpt.NVarA+1)
        cprintf(rgb('DarkOrange'), 'WARNING: No standard errors for %d of %d local models - with the weights of the kernel they have fewer effective respondents (%.1f at least) than parameters + 1, too few for clustered standard errors. Use a larger bandwidth \n',sum(NEff < EstimOpt.NVarA+1),NoReg,min(NEff))
    end
    Results.AIC = -2*sum(LLX)/(EstimOpt.NCT*EstimOpt.NP)+(2*sum(HX)+1)/(EstimOpt.NCT*EstimOpt.NP-sum(HX)-2);
    Results.LL = LLX;
    Results.LL2 = LLXX;
    Results.LL3 = LLXXX;
    Results.LocNo = LocNoX;
    Results.Htrace = HX;
else
    Results.bhat = zeros(EstimOpt.NVarA, EstimOpt.NP);
    Results.bhatBS = zeros(EstimOpt.NVarA, EstimOpt.NP, EstimOpt.NBStrap);
    Results.std = zeros(EstimOpt.NVarA, EstimOpt.NP);
    %Results.ihess = zeros(EstimOpt.NVarA,EstimOpt.NVarA, EstimOpt.NP);
    Results.LL = zeros(EstimOpt.NP,1);
    Results.exitf = zeros(EstimOpt.NP,1);
    Results.Samples = zeros(EstimOpt.NP, EstimOpt.NBStrap);
    vec = (1:EstimOpt.NP)';
    for i = 1:EstimOpt.NBStrap
        Results.Samples(:,i) = randsample(vec, EstimOpt.NP, true);
    end
    Y = reshape(INPUT.Y, EstimOpt.NAlt*EstimOpt.NCT, EstimOpt.NP);
    Xa = reshape(INPUT.Xa, EstimOpt.NAlt*EstimOpt.NCT, EstimOpt.NP, EstimOpt.NVarA);
    disp(['Bootstrapped standard errors with ', num2str(EstimOpt.NBStrap,'%1.0f'), ' replications'])
    disp(' ')
    for n = 1:NoReg
        disp(['Estimating ', num2str(n,'%1.0f'), '/', num2str(NoReg, '%1.0f'), ' model'])

        if EstimOpt.BandNo == 0
            FindIndx = find(INPUT.Crds(:,1) == Crds(n,1) & INPUT.Crds(:,2) == Crds(n,2));
        else % a local model for each combination of coordinates and additional variables, as without the bootstrap
            TmpX = INPUT.Crds(:,1) == Crds(n,1) & INPUT.Crds(:,2) == Crds(n,2);
            for aa = 1:size(INPUT.Crds2,2)
                TmpX = TmpX & INPUT.Crds2(:,aa) == Crds(n,2+aa);
            end
            FindIndx = find(TmpX);
        end
        LocNo = length(FindIndx);
        Weights_n = Weights(:,FindIndx(1))/sum(Weights(:,FindIndx(1)),1)*EstimOpt.NP;

        LLfun = @(B) LL_gwmnl_MATlike(INPUT.Y, INPUT.Xa, Weights_n, EstimOpt,OptimOpt,B);
        if EstimOpt.StartMatFull == 1
            [bhat, LL, exitf] = fminunc(LLfun, b0(:,FindIndx(1)), OptimOpt);
        else
            if EstimOpt.WTP_space > 0 % as without the bootstrap
                b0 = gwmnlStart(INPUT.Y,INPUT.Xa,Weights_n,EstimOpt,OptimOpt,b00);
            end
            [bhat, LL, exitf] = fminunc(LLfun, b0, OptimOpt);
            b0 = bhat;
        end
        for j = 1:EstimOpt.NBStrap
            cprintf('.')
            WeightsBS = Weights_n(Results.Samples(:,j));
            YBS = Y(:, Results.Samples(:,j));
            XaBS = Xa(:,Results.Samples(:,j),:);
            YBS = reshape(YBS, EstimOpt.NAlt*EstimOpt.NCT*EstimOpt.NP,1);
            XaBS = reshape(XaBS, EstimOpt.NAlt*EstimOpt.NCT*EstimOpt.NP,EstimOpt.NVarA);
            LLfunBS = @(B) LL_gwmnl_MATlike(YBS, XaBS, WeightsBS, EstimOpt,OptimOpt,B);
            if EstimOpt.StartMatFull == 1
                bhatBS = fminunc(LLfunBS, b0(:,FindIndx(1)), OptimOpt);
            else
                bhatBS = fminunc(LLfunBS, gwmnlStart(YBS,XaBS,WeightsBS,EstimOpt,OptimOpt,b0), OptimOpt);
            end
            Results.bhatBS(:, FindIndx, j) = bhatBS(:, ones(LocNo,1));
        end
        cprintf('\n')
        Results.bhat(:, FindIndx) =bhat(:, ones(LocNo,1));
        stdx = reshape(Results.bhatBS(:, FindIndx(1), :),[EstimOpt.NVarA,EstimOpt.NBStrap]);
        stdx = std(stdx,0,2);
        Results.std(:, FindIndx) =stdx(:, ones(LocNo,1));
        Results.LL(FindIndx) = -LL;
        Results.exitf(FindIndx) = exitf;

        BNow(:, FindIndx) = bhat(:, ones(LocNo,1));
        keepBackup(BNow)
    end
end


Results.NoReg = NoReg;
Results.Weights = Weights;
Results.Crds = Crds;
Results.CrdsMat = CrdsMat;
%% Output

Results.EstimOpt = EstimOpt;
Results.OptimOpt = OptimOpt;

clocknote = clock;
tocnote = toc;
[~,DayName] = weekday(now,'long');

disp(['Estimation completed on ' DayName ', ' num2str(clocknote(1)) '-' sprintf('%02.0f',clocknote(2)) '-' sprintf('%02.0f',clocknote(3)) ' at ' sprintf('%02.0f',clocknote(4)) ':' sprintf('%02.0f',clocknote(5)) ':' sprintf('%02.0f',clocknote(6))])
disp(['Estimation took ' num2str(tocnote) ' seconds ('  num2str(floor(tocnote/(60*60))) ' hours ' num2str(floor(rem(tocnote,60*60)/60)) ' minutes ' num2str(rem(tocnote,60)) ' seconds).']);
disp(' ');



Results.clocknote = clocknote;
Results.tocnote = tocnote;

% save(EstimOpt.fnameout, 'Results')

end

function g = gwmnlGradient(LLfun,b)
% Gradient of the weighted negative log-likelihood of a local model.
[~,g] = LLfun(b);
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

function [f,g,h] = LL_mxl(YY,XXa,XXm,Xs,err,EstimOpt,b0)
% f is a vector of -log(P_ni), where P_ni is a simulated choice probability
% P for person 'n' and alternative 'i'
% It is summed in the calling function to get the SLL
%
% g is a matrix of size [NP,2*NVarA+NVarNLT+NVarS]
% It consists of gradients for each person.
% Each row is calculated as \frac{\partial ln(P*), \partial \THETA}
% where \THETA is a vector of parameters for each alternative.
% It is summed (in NP dimension) in the calling function to get the grad(SLL).
%
% err -- matrix of random draws from standard normal distribution
%
%     YY = gpuArray(YY);
%     XXa = gpuArray(XXa);
%     XXm = gpuArray(XXm);
%     Xs = gpuArray(Xs);
%     err = gpuArray(err);
%     b0 = gpuArray(b0);


% save LL_mxl
% return

% issues:
% - NLT, Johnson, nargout == 3 - still use squeeze, ones, bsxfun

NAlt = EstimOpt.NAlt;
NCT = EstimOpt.NCT;
NP = EstimOpt.NP;
NRep = EstimOpt.NRep;
NVarA = EstimOpt.NVarA;
NVarM = EstimOpt.NVarM;
NVarS = EstimOpt.NVarS;
Dist = EstimOpt.Dist;
WTP_space = EstimOpt.WTP_space;
WTP_matrix = EstimOpt.WTP_matrix;
FullCov = EstimOpt.FullCov;
DiagIndex = EstimOpt.DiagIndex;
Triang = EstimOpt.Triang;
NVarNLT = EstimOpt.NVarNLT;
NLTVariables = EstimOpt.NLTVariables;
NLTType = EstimOpt.NLTType;
Johnson = EstimOpt.Johnson;
NCTMiss = EstimOpt.NCTMiss;
NAltMiss = EstimOpt.NAltMiss;
NAltMissInd = EstimOpt.NAltMissInd;
NAltMissIndExp = EstimOpt.NAltMissIndExp;
%NCTMissIndExp = EstimOpt.NCTMissIndExp;
MissingCT = EstimOpt.MissingCT;
RealMin = EstimOpt.RealMin;
ExpB = EstimOpt.ExpB;
mCT = EstimOpt.mCT; % = 1 if Xm is CT or Alt specific

% if nargout == 3
%    XXX = permute(mmx('square',permute(XXa,[2,4,1,3]),[]),[3,1,2,4]);
% %    VCx = EstimOpt.VCx;
% end
if FullCov == 1 && nargout > 1
    indx1 = EstimOpt.indx1;
    indx2 = EstimOpt.indx2;
else
    indx1 = [];
    indx2 = [];
end

if ~isempty(ExpB)
    b0(ExpB) = exp(b0(ExpB));
end

%% First parameters of the distributions
b0a = b0(1:NVarA);  % first parameters of the distributions

% Additional variables for distributions other than normal
% Introduction of new variables requires zeroing the corresponding elements of the parameters vector
if any(Dist == 3)
    b0triang_c = exp(b0a(Dist == 3)) + Triang';
    b0a(Dist == 3) = 0;
end
if any(Dist == 4)
    b0weibA = exp(b0a(Dist == 4));
    b0a(Dist == 4) = 0;
end
if any(Dist == 5)
    b0sinhA = b0a(Dist == 5);
    b0a(Dist == 5) = 0;
end

if any(Dist == 9)   % Uni-Log distribution
    b0UniLogA = exp(b0a(Dist == 9));
    b0a(Dist == 9) = 0;
end

if any(Dist == 10)   % Pareto distribution
    b0ParetoA = exp(b0a(Dist == 10));
    b0a(Dist == 10) = 0;
end

if any(Dist == 11)   % Lomax distribution
    b0LomaxA = exp(b0a(Dist == 11));
    b0a(Dist == 11) = 0;
end

if any(Dist == 12)   % Logistic distribution
    b0LogA = exp(b0a(Dist == 12));
    b0a(Dist == 12) = 0;
end

if any(Dist == 13)   % Log-Logistic distribution
    b0LogLA = exp(b0a(Dist == 13));
    b0a(Dist == 13) = 0;
end

if any(Dist == 14)   % Gumbel distribution
    b0GumA = exp(b0a(Dist == 14));
    b0a(Dist == 14) = 0;
end

if any(Dist == 15)   % Cauchy distribution
    b0CaucA = exp(b0a(Dist == 15));
    b0a(Dist == 15) = 0;
end

if any(Dist == 16)   % Rayleigh distribution
    b0RayA = exp(b0a(Dist == 16));
    b0a(Dist == 16) = 0;
end

if any(Dist == 17)   % Exponential distribution
    b0ExpA = exp(b0a(Dist == 17));
    b0a(Dist == 17) = 0;
end


%% Second parameters of the distributions (std devs as default)
if FullCov == 0
    b0v = (b0(NVarA+1:NVarA*2));
    if any(Dist == 3)
        b0triang_b = exp(b0v(Dist == 3)) + b0triang_c;
        b0v(Dist == 3) = 1;
    end
    if any(Dist == 4)
        b0weibB = exp(-b0v(Dist == 4));
        b0v(Dist == 4) = 1;
    else
        b0weibA = [];
        b0weibB = [];
    end
    if any(Dist == 5)
        b0sinhB = b0v(Dist == 5).^2;
        b0v(Dist == 5) = 1;
    end
    
    
    if any(Dist == 9)   % Uni-Log
        b0UniLogB = exp(b0v(Dist == 9));
        b0v(Dist == 9) = 1;
    else
        b0UniLogA = [];  % initialize variable for parfor loop
        b0UniLogB = []; % initialize variable for parfor loop
    end
        
    if any(Dist == 10)   % Pareto
        b0ParetoB = exp(b0v(Dist == 10));
        b0v(Dist == 10) = 1;
    else
        b0ParetoA = [];  % initialize variable for parfor loop
        b0ParetoB = []; % initialize variable for parfor loop
    end
    
    if any(Dist == 11)   % Lomax
        b0LomaxB = exp(b0v(Dist == 11));
        b0v(Dist == 11) = 1;
    else
        b0LomaxA = [];  % initialize variable for parfor loop
        b0LomaxB = []; % initialize variable for parfor loop
    end
    
    if any(Dist == 12)   % Logistic
        b0LogB = exp(b0v(Dist == 12));
        b0v(Dist == 12) = 1;
    else
        b0LogA = [];  % initialize variable for parfor loop
        b0LogB = []; % initialize variable for parfor loop
    end
        
    if any(Dist == 13)   % Log-Logistic
        b0LogLB = exp(b0v(Dist == 13));
        b0v(Dist == 13) = 1;
    else
        b0LogLA = [];  % initialize variable for parfor loop
        b0LogLB = []; % initialize variable for parfor loop
    end

    if any(Dist == 14)   % Gumbel
        b0GumB = exp(b0v(Dist == 14));
        b0v(Dist == 14) = 1;
    else
        b0GumA = [];  % initialize variable for parfor loop
        b0GumB = []; % initialize variable for parfor loop
    end
    
    if any(Dist == 15)   % Cauchy
        b0CaucB = exp(b0v(Dist == 15));
        b0v(Dist == 15) = 1;
    else
        b0CaucA = [];  % initialize variable for parfor loop
        b0CaucB = []; % initialize variable for parfor loop
    end
        
    if any(Dist == 16)   % Rayleigh
        % b0RayB = exp(b0v(Dist == 16));
        b0v(Dist == 16) = 1;
    else
        b0RayA = [];  % initialize variable for parfor loop
        % b0RayB = []; % initialize variable for parfor loop
    end
    
    if any(Dist == 17)   % Exponential
        % b0ExpB = exp(b0v(Dist == 17));
        b0v(Dist == 17) = 1;
    else
        b0ExpA = [];  % initialize variable for parfor loop
        % b0ExpB = []; % initialize variable for parfor loop
    end
    
    
    %     b0v = b0v.^2;
    VC = diag(b0v);
    b0m = b0(NVarA*2+1:NVarA*(NVarM+2));
    b0m = reshape(b0m,[NVarA,NVarM]);
    b0s = b0(NVarA*(NVarM+2)+1:NVarA*(NVarM+2)+NVarS);
    b0t = b0(NVarA*(NVarM+2)+NVarS+1:NVarA*(NVarM+2)+NVarS+NVarNLT);
    b0j = b0(NVarA*(NVarM+2)+NVarS+NVarNLT+1:NVarA*(NVarM+2)+NVarS+NVarNLT+2*Johnson);
else
    b0v = b0(NVarA+1:NVarA+sum(1:NVarA));
    tmp = b0v(DiagIndex);
    
    b0v(DiagIndex(Dist >=3 & Dist <=5 | Dist == 9 | Dist == 10 | Dist == 11 | Dist == 12 | Dist == 13 | Dist == 14 | Dist == 15 | Dist == 16 | Dist == 17)) = 1;    % triangular, weibull, sinh-arcsinh, uni-log(reciprocal), pareto, lomax, logistic, log-logistic, gumbel, cauchy, rayleigh, exponential distributions

    if any(Dist == 3)
        b0triang_b = exp(tmp(Dist == 3)) + b0triang_c;
    end
    if any(Dist == 4)
        b0weibB = exp(-tmp(Dist == 4));
    else
        b0weibA = [];
        b0weibB = [];        
    end
    if any(Dist == 5)
        b0sinhB = tmp(Dist == 5).^2;
    end
    
    if any(Dist == 9)
        b0UniLogB = exp(tmp(Dist == 9));
    else
        b0UniLogA = [];
        b0UniLogB = [];
    end
    if any(Dist == 10)
        b0ParetoB = exp(tmp(Dist == 10));
    else
        b0ParetoA = [];
        b0ParetoB = [];
    end
    if any(Dist == 11)
        b0LomaxB = exp(tmp(Dist == 11));
    else
        b0LomaxA = [];
        b0LomaxB = [];
    end
    if any(Dist == 12)
        b0LogB = exp(tmp(Dist == 12));
    else
        b0LogA = [];
        b0LogB = [];
    end  
    if any(Dist == 13)
        b0LogLB = exp(tmp(Dist == 13));
    else
        b0LogLA = [];
        b0LogLB = [];
    end
    if any(Dist == 14)
        b0GumB = exp(tmp(Dist == 14));
    else
        b0GumA = [];
        b0GumB = [];
    end    
    if any(Dist == 15)
        b0CaucB = exp(tmp(Dist == 15));
    else
        b0CaucA = [];
        b0CaucB = [];
    end
    if any(Dist == 16)
        % b0RayB = exp(tmp(Dist == 16));
    else
        b0RayA = [];
        % b0RayB = [];
    end
    if any(Dist == 17)
        % b0ExpB = exp(tmp(Dist == 17));
    else
        b0ExpA = [];
        % b0ExpB = [];
    end
    
    
    VC = tril(ones(NVarA));
    VC(VC == 1) = b0v;
    VClength = sqrt(sum(VC(Dist == 4 | (Dist >= 9 & Dist <= 17),:).^2,2)); % for the gradient
    
    if any(Dist >= 3 & Dist <= 5 | Dist == 9 | Dist == 10 | Dist == 11 | Dist == 12 | Dist == 13 | Dist == 14 | Dist == 15 | Dist == 16 | Dist == 17)
        tmp = sqrt(sum(VC(Dist >= 3 & Dist <= 5 | Dist == 9 | Dist == 10 | Dist == 11 | Dist == 12 | Dist == 13 | Dist == 14 | Dist == 15 | Dist == 16 | Dist == 17,:).^2,2));
        VC(Dist >= 3 & Dist <= 5 | Dist == 9 | Dist == 10 | Dist == 11 | Dist == 12 | Dist == 13 | Dist == 14 | Dist == 15 | Dist == 16 | Dist == 17,:) = VC(Dist >= 3 & Dist <= 5 | Dist == 9 | Dist == 10 | Dist == 11 | Dist == 12 | Dist == 13 | Dist == 14 | Dist == 15 | Dist == 16 | Dist == 17,:)./tmp;
    end
    
    b0m = b0(NVarA*(NVarA/2+1.5)+1:NVarA*(NVarA/2+1.5+NVarM));
    b0m = reshape(b0m,[NVarA,NVarM]);
    b0s = b0(NVarA*(NVarA/2+1.5+NVarM)+1:NVarA*(NVarA/2+1.5+NVarM)+NVarS);
    b0t = b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+1:NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarNLT);
    b0j = b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarNLT+1:NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarNLT+2*Johnson);
end

spiked = mxl_spike_setup(EstimOpt);
if ~isempty(spiked) % estimated probability masses, EstimOpt.Spike
    if any(Dist < -1 | Dist > 1) || NVarNLT ~= 0 || Johnson ~= 0 || nargout > 2
        error('MXL:SpikeSpecification','EstimOpt.Spike needs normal, lognormal or constant coefficients, no transformed variables and no exact Hessian.')
    end
    nBase = NVarA*(1+NVarM)+NVarS+NVarA*(1+FullCov*(NVarA-1)/2);
    if numel(b0) ~= nBase+numel(spiked)
        error('MXL:SpikeParameters','The parameter vector has %d elements instead of %d: the logits of the masses come last.',numel(b0),nBase+numel(spiked))
    end
    input = struct('YY',YY,'XXa',XXa,'XXm',XXm,'Xs',Xs,'err',err,'EstimOpt',EstimOpt);
    needGradient = nargout > 1;
    cpu = @() mxl_spike(YY,XXa,XXm,Xs,err,EstimOpt,b0a,b0m,VC,b0s,b0(nBase+1:end),needGradient);
    [f,g] = mxl_gpu_auto(input,b0,needGradient,cpu); % always the CPU
    return
end

if all(Dist == -1 | Dist == 0 | Dist == 1) && NVarNLT == 0 && Johnson == 0 && nargout <= 2 && (WTP_space == 0 || all(ismember(WTP_matrix,NVarA-WTP_space+1:NVarA)))
    input = struct('YY',YY,'XXa',XXa,'XXm',XXm,'Xs',Xs,'err',err,'EstimOpt',EstimOpt);
    needGradient = nargout > 1;
    cpu = @() mxl_normal(YY,XXa,XXm,Xs,err,EstimOpt,b0a,b0m,VC,b0s,needGradient);
    [f,g] = mxl_gpu_auto(input,b0,needGradient,cpu);
    return
end

if mCT ~= 0 && WTP_space > 0 && FullCov == 0 && all(Dist == 0) && NVarS == 0 && NVarNLT == 0 && Johnson == 0 && nargout <= 2 && (~isfield(EstimOpt,'MCTWTPLite') || EstimOpt.MCTWTPLite ~= 0)
    [f,g] = LL_mxl_mct_wtp_normal(YY,XXa,XXm,err,EstimOpt,b0a,b0m,VC);
    return
end

%% Nonlinear transformations
if NVarNLT > 0
    % IndTransNon0 = (abs(bt) > 0.00001)';
    IndTransNon0 = (abs(b0t) > eps)';
    Xt = XXa(:,NLTVariables,:);
    %     bt_tmp = permute(b0t(:, ones(NAlt*NCT,1), ones(NP,1)), [2 1 3]);
    bt_tmp = b0t(:,ones(NAlt*NCT,1))';
    bt_tmp = bt_tmp(:,:,ones(1,1,NP));
    
    % Transform variables with the chosen transformation type (Box-Cox, Yeo-Johnson)    
    if NLTType == 1 % BC
%         Xt(:,IndTransNon0,:) = -(Xt(:,IndTransNon0,:).^bt_tmp(:,IndTransNon0,:) - 1)./bt_tmp(:,IndTransNon0,:);
%         Xt(:,~IndTransNon0,:) = -log(Xt(:,~IndTransNon0,:));
        Xt(:,IndTransNon0,:) = (Xt(:,IndTransNon0,:).^bt_tmp(:,IndTransNon0,:) - 1)./bt_tmp(:,IndTransNon0,:);
        Xt(:,~IndTransNon0,:) = log(Xt(:,~IndTransNon0,:));
    elseif NLTType == 2 % YJ
        IndXtNon0 = (Xt >= 0);
        IndXtCase1 = IndXtNon0 & IndTransNon0; % X >= 0, lam ~= 0
        IndXtCase2 = IndXtNon0 & ~IndTransNon0; % X >= 0, lam = 0
        %     IndTransNon2 = (abs(bt - 2) < 0.00001)';
        IndTransNon2 = (abs(b0t - 2) > eps)';
        IndXtCase3 = ~IndXtNon0 & IndTransNon2;  % X < 0, lam ~= 2
        IndXtCase4 = ~IndXtNon0 & ~IndTransNon2; % X < 0, lam = 2
        %         bt_tmp = b0t(:,ones(size(XXa,1),1))';
        Xt(IndXtCase1) = ((Xt(IndXtCase1) + 1).^bt_tmp(IndXtCase1) - 1)./bt_tmp(IndXtCase1);
        Xt(IndXtCase2) = log(Xt(IndXtCase2) + 1);
        Xt(IndXtCase3) = -((-Xt(IndXtCase3) + 1).^(2 - bt_tmp(IndXtCase3)) - 1)./(2 - bt_tmp(IndXtCase3));
        Xt(IndXtCase4) = -log(-Xt(IndXtCase4) + 1);
    end
    
    if EstimOpt.NumGrad == 0 || nargout > 1 % the derivatives of the transformed variables, for the gradient
        if NLTType == 1 % BC
            XXt = XXa(:,NLTVariables,:);
%             XXt(:,IndTransNon0,:) = -(XXt(:,IndTransNon0,:).^bt_tmp(:,IndTransNon0,:).*(bt_tmp(:,IndTransNon0,:).*log(XXt(:,IndTransNon0,:))-1)+1)./(bt_tmp(:,IndTransNon0,:).^2);
%             XXt(:,IndTransNon0 == 0,:) = -0.5*log(XXt(:,IndTransNon0 == 0)).^2;
            XXt(:,IndTransNon0,:) = (XXt(:,IndTransNon0,:).^bt_tmp(:,IndTransNon0,:).*(bt_tmp(:,IndTransNon0,:).*log(XXt(:,IndTransNon0,:))-1)+1)./(bt_tmp(:,IndTransNon0,:).^2);
            XXt(:,IndTransNon0 == 0,:) = 0.5*log(XXt(:,IndTransNon0 == 0,:)).^2;
        elseif NLTType == 2 % YJ
            XXt = XXa(:,NLTVariables,:);
            XXt(IndXtCase1) = ((XXt(IndXtCase1)+1).^bt_tmp(IndXtCase1).*(bt_tmp(IndXtCase1).*log(XXt(IndXtCase1)+1)-1)+1)./(bt_tmp(IndXtCase1).^2);% X >= 0, lam ~= 0
            XXt(IndXtCase2) = 0.5*log(XXt(IndXtCase2)+1).^2;% X >= 0, lam == 0
            XXt(IndXtCase3) = -((-XXt(IndXtCase3)+1).^(2-bt_tmp(IndXtCase3)).*(1-(2-bt_tmp(IndXtCase3)).*log(-XXt(IndXtCase3)+1))-1)./((2-bt_tmp(IndXtCase3)).^2);% X < 0, lam ~= 2
            XXt(IndXtCase4) = 0.5*log(-XXt(IndXtCase4)+1).^2;% X < 0, lam == 2
        end
    end
    XXa(:,NLTVariables,:) = Xt;
else
    %     if EstimOpt.NumGrad == 0
    XXt = zeros(0,0,NP);
    %     end
end

%% Transformation from standard normal to normal(mu, sig2) draws
if mCT == 0
    b0n = b0a + b0m*XXm;
    b0n = reshape(b0n((1:size(b0n,1))'*ones(1,NRep),(1:size(b0n,2))'),[NVarA,NRep*NP]);  % NVarA x NRep*NP
    b_mtx = b0n + VC*err;  % NVarA x NRep*NP
    % draws for distributions 3, 4 and 5 remain standard normal in b_mtx
    % and are adjusted below
else
    Xmfit = reshape(b0m*XXm, [NVarA, 1, NAlt*NCT,NP]); 
    b_mtx = reshape(b0a + VC*err,[NVarA, NRep, 1, NP]);  % NVarA x NRep*NP
    b_mtx = reshape(b_mtx + Xmfit, [NVarA, NRep*NAlt*NCT*NP]);
    
end
%% Transformations for other distributions
otherDist = Dist == 4 | (Dist >= 9 & Dist <= 17); % the gradient needs the derivatives of these transformations
if nargout == 2 && any(otherDist)
    zOther = reshape(b_mtx(otherDist,:),[],NRep,NP); % standard normal, b0a = 0 and unit variance
    if FullCov == 0
        thetaB = b0(NVarA+1:2*NVarA);
    else
        thetaB = b0(NVarA+DiagIndex(:));
        VCother = VC(tril(true(NVarA)));
        VCother(~otherDist(indx1)) = 0;
    end
end
if sum(Dist == 1) > 0 % Log-normal
    b_mtx(Dist == 1,:) = exp(b_mtx(Dist == 1,:));
end
if sum(Dist == 2) > 0 % Spike
    b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
end
if sum(Dist == 3) > 0 % Triangular
    tmp = normcdf(b_mtx(Dist == 3,:));
    Triang = Triang(ones(NRep*NP,1),:)';
    b0triang_b = b0triang_b(:,ones(1,NRep*NP)); % one column per draw, as Triang: indexed below
    Ftriang = (b0triang_c - Triang)./(b0triang_b - Triang);
    bmtx_triang = zeros(size(tmp));
    tmp2 = (b0triang_b - Triang).*(b0triang_c - Triang);
    bmtx_triang(tmp < Ftriang) = Triang(tmp < Ftriang)+ sqrt(tmp(tmp < Ftriang).*tmp2(tmp < Ftriang));
    tmp2 = (b0triang_b - Triang).*(b0triang_b-b0triang_c);
    %bmtx_triang(tmp >= Ftriang) = b0triang_b(tmp >= Ftriang)- sqrt((1-tmp(tmp >= Ftriang)).*tmp2(tmp >= Ftriang));
    bmtx_triang(tmp >= Ftriang) = b0triang_b(tmp >= Ftriang)- sqrt((1-tmp(tmp >= Ftriang)).*tmp2(tmp >= Ftriang));
    b_mtx(Dist == 3,:) = bmtx_triang;
end
if sum(Dist == 4) > 0 % Weibull
    tmpWeib = -log(1-normcdf(b_mtx(Dist == 4,:)));
    b_mtx(Dist == 4,:) = b0weibA.*(tmpWeib.^b0weibB);   % inverse CDF function
end
if sum(Dist >= 5) > 0 % Johnson
    distJ = Dist(Dist >= 5 & Dist <= 7); % the locations and scales are in the order of these attributes
    locJ = b0j(1:Johnson);
    scaleJ = exp(b0j(Johnson+1:end));
    if sum(Dist == 5) > 0 % Sinh-Arcsinh
        b_mtx(Dist == 5,:) = b0sinhA + b0sinhB.*asinh(b_mtx(Dist == 5,:));
        b_mtx(Dist == 5,:) = locJ(distJ == 5) + scaleJ(distJ == 5).*sinh(b_mtx(Dist == 5,:));
    end
    if sum(Dist == 6) > 0 % Johnson Sb
        tmp = exp(b_mtx(Dist == 6,:));
        b_mtx(Dist == 6,:) = tmp./(1+tmp);
        b_mtx(Dist == 6,:) = locJ(distJ == 6) + scaleJ(distJ == 6).*b_mtx(Dist == 6,:);
    end
    if sum(Dist == 7) > 0 % Johnson Su
        b_mtx(Dist == 7,:) = sinh(b_mtx(Dist == 7,:));
        b_mtx(Dist == 7,:) = locJ(distJ == 7) + scaleJ(distJ == 7).*b_mtx(Dist == 7,:);
    end
end

if sum(Dist == 9) > 0 % Uni-Log
    tmpUniLog = normcdf(b_mtx(Dist == 9,:));
    b_mtx(Dist == 9,:) = exp(log(b0UniLogA)+tmpUniLog.*(log(b0UniLogB)-log(b0UniLogA)));   % inverse CDF function (dziala)
end

if sum(Dist == 10) > 0 % Pareto
    tmpPareto = normcdf(b_mtx(Dist == 10,:));
    b_mtx(Dist == 10,:) = b0ParetoA./((1-tmpPareto).^(1./b0ParetoB));   % inverse CDF function
end

if sum(Dist == 11) > 0 % Lomax
    tmpLomax = normcdf(b_mtx(Dist == 11,:));
    b_mtx(Dist == 11,:) = b0LomaxB.*(((1./(1-tmpLomax)).^(1./b0LomaxA))-1);   % inverse CDF function
end

if sum(Dist == 12) > 0 % Logistic
    tmpLog = normcdf(b_mtx(Dist == 12,:));
    b_mtx(Dist == 12,:) = b0LogA+b0LogB.*log(tmpLog./(1-tmpLog));   % inverse CDF function
end

if sum(Dist == 13) > 0 % Log-Logistic
    tmpLogL = normcdf(b_mtx(Dist == 13,:));
    b_mtx(Dist == 13,:) = b0LogLA.*(1./((1./tmpLogL)-1)).^(1./b0LogLB);   % inverse CDF function
end

if sum(Dist == 14) > 0 % Gumbel
    tmpGum = normcdf(b_mtx(Dist == 14,:));
    b_mtx(Dist == 14,:) = b0GumA+b0GumB.*log(1./log(1./tmpGum));   % inverse CDF function
end

if sum(Dist == 15) > 0 % Cauchy
    tmpCauc = normcdf(b_mtx(Dist == 15,:));
    b_mtx(Dist == 15,:) = b0CaucA+b0CaucB.*tan(pi.*(tmpCauc-1/2));   % inverse CDF function
end

if sum(Dist == 16) > 0 % Rayleigh
    tmpRay = normcdf(b_mtx(Dist == 16,:));
    b_mtx(Dist == 16,:) = (2.*(b0RayA.^2).*log(1./(1-tmpRay))).^(1/2);   % inverse CDF function
end

if sum(Dist == 17) > 0 % Exponential
    tmpExp = normcdf(b_mtx(Dist == 17,:));
    b_mtx(Dist == 17,:) = (log(1./(1-tmpExp))).*(1./b0ExpA);   % inverse CDF function
end

if WTP_space > 0
    if mCT == 0
        b_mtx_grad = reshape(b_mtx,[NVarA,NRep,NP]); % needed for gradient calculation in WTP_space
    else
        b_mtx_grad = reshape(b_mtx,[NVarA,NRep,NAlt*NCT, NP]); % needed for gradient calculation in WTP_space
        b_mtx_grad = permute(b_mtx_grad, [3 1 2 4]);
    end
    b_mtx(1:end-WTP_space,:) = b_mtx(1:end-WTP_space,:).*b_mtx(WTP_matrix,:);
else
    b_mtx_grad = zeros(0,0,NP);
end

if NVarS > 0
    cs = reshape(exp(Xs*b0s),[NAlt*NCT,1,NP]);
    XXa = XXa .* cs;
    if NVarNLT > 0 && (EstimOpt.NumGrad == 0 || nargout > 1)
        XXt = XXt .* cs; % derivatives of the transformed variables, for the gradient
    end
end
if mCT == 0
    b_mtx = reshape(b_mtx,[NVarA,NRep,NP]);
else
    b_mtx = permute(reshape(b_mtx,[NVarA,NRep,NAlt*NCT, NP]), [3, 1, 2, 4]); % NAlt*NCT x NvarA x NRep x NP
end
p0 = zeros(NP,1);
% p0 = zeros([NP,1],'gpuArray');


%% main loop

if nargout == 1 % function value only
    
    if any(isnan(XXa(:))) == 0 % faster version for complete dataset
        % chosen alternative indicator        
        YYy = YY == 1;

        if mCT == 0 
            % calculation of the chosen alternative probability estimator for
            % each individual        
            parfor n = 1:NP   % for each person
                % utility function    
                %if mCT == 0
                U = reshape(XXa(:,:,n)*b_mtx(:,:,n),[NAlt,NCT,NRep]);

                U = exp(U - max(U,[],1)); % rescale utility to avoid exploding
                % denominator term of the conditional probability fraction
                % (denominator of the logit probability (sum over alternatives))            
                U_sum = reshape(sum(U,1),[NCT,NRep]);
                YYy_n = YYy(:,n);
                % numerator term of the conditional probability fraction            
                U_selected = reshape(U(YYy_n(:,ones(NRep,1))),[NCT,NRep]);
                % calculate probability estimator for the chosen alternative
                % prod for panel data, mean for simulated probability            
                p0(n) = mean(prod(U_selected./U_sum,1),2);
            end            
        else
            % calculation of the chosen alternative probability estimator for
            % each individual        
            parfor n = 1:NP   % for each person
                % utility function    
                %if mCT ~= 0
                U = reshape(sum(XXa(:,:,n).*b_mtx(:,:,:,n),2), [NAlt, NCT, NRep]);
                
                U = exp(U - max(U,[],1)); % rescale utility to avoid exploding
                % denominator term of the conditional probability fraction
                % (denominator of the logit probability (sum over alternatives))            
                U_sum = reshape(sum(U,1),[NCT,NRep]);
                YYy_n = YYy(:,n);
                % numerator term of the conditional probability fraction            
                U_selected = reshape(U(YYy_n(:,ones(NRep,1))),[NCT,NRep]);
                % calculate probability estimator for the chosen alternative
                % prod for panel data, mean for simulated probability            
                p0(n) = mean(prod(U_selected./U_sum,1),2);
            end 
        end

    else
        if mCT == 0
            parfor n = 1:NP
                YnanInd = ~isnan(YY(:,n));
                XXa_n = XXa(:,:,n);
                NAltMissIndExp_n = NAltMissIndExp(:,n);
                NAltMissIndExp_n = NAltMissIndExp_n(YnanInd);
                if var(NAltMissIndExp_n(NAltMissIndExp_n > 0)) == 0 % if NAlt is constant per individual (but can vary between individuals)
                    %if mCT == 0
                    U = reshape(XXa_n(YnanInd,:)*b_mtx(:,:,n),[NAltMiss(n),NCTMiss(n),NRep]);

                    U = exp(U - max(U,[],1));
                    U_sum = reshape(sum(U,1),[NCTMiss(n),NRep]);
                else
                    NAltMissInd_n = NAltMissInd(:,n);
                    NAltMissInd_n = NAltMissInd_n(MissingCT(:,n) == 0);
                    %if mCT == 0
                    U = XXa_n(YnanInd,:)*b_mtx(:,:,n);

                    Uniq = unique(NAltMissIndExp_n);
                    U_sum = zeros(NCTMiss(n),NRep);
                    if length(Uniq) == 2
                        U_tmp = U(NAltMissIndExp_n == Uniq(1),:);
                        U_tmp = reshape(U_tmp,[Uniq(1),size(U_tmp,1)/Uniq(1),NRep]);
                        U_tmp = exp(U_tmp - max(U_tmp));
                        U_sum(NAltMissInd_n == Uniq(1),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                        U(NAltMissIndExp_n == Uniq(1),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(1),NRep]);
                        U_tmp = U(NAltMissIndExp_n == Uniq(2),:);
                        U_tmp = reshape(U_tmp,[Uniq(2),size(U_tmp,1)/Uniq(2),NRep]);
                        U_tmp = exp(U_tmp - max(U_tmp));
                        U_sum(NAltMissInd_n == Uniq(2),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                        U(NAltMissIndExp_n == Uniq(2),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(2),NRep]);
                    else
                        for i = 1:length(Uniq)
                            U_tmp = U(NAltMissIndExp_n == Uniq(i),:);
                            U_tmp = reshape(U_tmp,[Uniq(i),size(U_tmp,1)/Uniq(i),NRep]);
                            U_tmp = exp(U_tmp - max(U_tmp));
                            U_sum(NAltMissInd_n == Uniq(i),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                            U(NAltMissIndExp_n == Uniq(i),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(i),NRep]);
                        end
                    end
                end
                YYy_n = YY(:,n)==1;
                U_selected = reshape(U(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]);
                p0(n) = mean(prod(U_selected./U_sum,1));
            end            
        else
            parfor n = 1:NP
                YnanInd = ~isnan(YY(:,n));
                XXa_n = XXa(:,:,n);
                NAltMissIndExp_n = NAltMissIndExp(:,n);
                NAltMissIndExp_n = NAltMissIndExp_n(YnanInd);
                if var(NAltMissIndExp_n(NAltMissIndExp_n > 0)) == 0 % if NAlt is constant per individual (but can vary between individuals)
                    %if mCT ~= 0
                    U = reshape(sum(XXa_n(YnanInd,:).*b_mtx(YnanInd,:,:,n),2), [NAltMiss(n),NCTMiss(n), NRep]);

                    U = exp(U - max(U,[],1));
                    U_sum = reshape(sum(U,1),[NCTMiss(n),NRep]);
                else
                    NAltMissInd_n = NAltMissInd(:,n);
                    NAltMissInd_n = NAltMissInd_n(MissingCT(:,n) == 0);
                    %if mCT ~= 0
                    U = reshape(sum(XXa_n(YnanInd,:).*b_mtx(YnanInd,:,:,n),2), [sum(YnanInd), NRep]);

                    Uniq = unique(NAltMissIndExp_n);
                    U_sum = zeros(NCTMiss(n),NRep);
                    if length(Uniq) == 2
                        U_tmp = U(NAltMissIndExp_n == Uniq(1),:);
                        U_tmp = reshape(U_tmp,[Uniq(1),size(U_tmp,1)/Uniq(1),NRep]);
                        U_tmp = exp(U_tmp - max(U_tmp));
                        U_sum(NAltMissInd_n == Uniq(1),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                        U(NAltMissIndExp_n == Uniq(1),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(1),NRep]);
                        U_tmp = U(NAltMissIndExp_n == Uniq(2),:);
                        U_tmp = reshape(U_tmp,[Uniq(2),size(U_tmp,1)/Uniq(2),NRep]);
                        U_tmp = exp(U_tmp - max(U_tmp));
                        U_sum(NAltMissInd_n == Uniq(2),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                        U(NAltMissIndExp_n == Uniq(2),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(2),NRep]);
                    else
                        for i = 1:length(Uniq)
                            U_tmp = U(NAltMissIndExp_n == Uniq(i),:);
                            U_tmp = reshape(U_tmp,[Uniq(i),size(U_tmp,1)/Uniq(i),NRep]);
                            U_tmp = exp(U_tmp - max(U_tmp));
                            U_sum(NAltMissInd_n == Uniq(i),:) = reshape(sum(U_tmp,1),[size(U_tmp,2),NRep]);
                            U(NAltMissIndExp_n == Uniq(i),:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(i),NRep]);
                        end
                    end
                end
                YYy_n = YY(:,n)==1;
                U_selected = reshape(U(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]);
                p0(n) = mean(prod(U_selected./U_sum,1));
            end              
        end
    end
    
elseif nargout == 2 %% function value + gradient
   
    XsByAlt = false; % true if Xs differ between the available alternatives of a choice task
    if NVarS > 0
        Xs_rows = permute(reshape(Xs,[NAlt*NCT,NP,NVarS]),[1,3,2]); % NAlt*NCT x NVarS x NP
        Xs_sliced = Xs_rows(1:NAlt:end,:,:); % NCT x NVarS x NP
        XsByAlt = any(Xs_rows ~= repelem(Xs_sliced,NAlt,1) & reshape(~isnan(YY),[NAlt*NCT,1,NP]),'all');
    else
        Xs_sliced = reshape(Xs,[NAlt*NCT,NP,0]);
        Xs_sliced = permute(Xs_sliced,[1,3,2]);
    end
    if mCT > 0
        Xm_grad = reshape(XXm, [NVarM, NAlt*NCT, NP]);
        gmm = zeros(NP, NVarA*NVarM);
    else
        gmm = zeros(0, NVarA*NVarM);
        Xm_grad = zeros(0, 0, NP);
    end

    if FullCov == 0
%         g = zeros([NP,2*NVarA+NVarNLT+NVarS],'gpuArray');
        g = zeros(NP,2*NVarA+NVarNLT+NVarS);
        VC2 = reshape(err,[NVarA,NRep,NP,]);
%         VC2f = zeros([0,0,NP],'gpuArray');
        VC2f = zeros([0,0,NP]);
    else        
%         g = zeros([NP,2*NVarA+NVarA*(NVarA-1)/2+NVarNLT+NVarS],'gpuArray');
        g = zeros([NP,2*NVarA+NVarA*(NVarA-1)/2+NVarNLT+NVarS]);
%         VC2 = zeros(0,0,NP,'gpuArray');
        VC2 = zeros(0,0,NP);
        VC2f = reshape(err,[NVarA,NRep,NP]);
    end
    
    if any(isnan(XXa(:))) == 0 % faster version for complete dataset
        YYy = (YY == 1);
% save tmp2               
        for n = 1:NP % for each person
            F3sum = [];
            XXa_n = XXa(:,:,n);
            if mCT == 0
                b_mtx_n = b_mtx(:,:,n);
                U = reshape(XXa_n*b_mtx_n,[NAlt,NCT,NRep]);  % NAlt x NCT x NRep
            else
                b_mtx_n = b_mtx(:,:,:,n);
                U = reshape(sum(XXa_n.*b_mtx_n,2), [NAlt, NCT, NRep]);
            end
            U = exp(U - max(U,[],1));  % rescale utility to avoid exploding
            % probability for each alternative            
            U_prob = U./sum(U,1); % NAlt x NCT x NRep
            YYy_n = YYy(:,n);
            % probability for the chosen alternative (prod for panel data)            
            U_prod = prod(reshape(U_prob(YYy_n(:,ones(NRep,1))),[NCT,NRep]),1);  % 1 x NRep
            % averaging for getting the chosen alternative probability estimator            
            if RealMin == 1
                p0(n) = max(mean(U_prod,2),realmin);
            else
                p0(n) = mean(U_prod,2);
            end
            % calculations for gradient
            U_prob = reshape(U_prob,[NAlt*NCT,1,NRep]);  % NAlt*NCT x NVarA x NRep
            if WTP_space == 0
                % auxiliary variables for gradient calculation
                % summing over the first dimension -- alternatives  
                if mCT == 0 || (mCT ~= 0 && sum(Dist == 1) == 0)
                    X_hat = sum(reshape(U_prob.*XXa_n,[NAlt,NCT,NVarA,NRep]),1);
                    F = XXa_n(YYy_n,:) - reshape(X_hat,[NCT,NVarA,NRep]);  %NCT x NVarA x NRep
                else
                    XXa_n_tmp = XXa_n(:,:, ones(1, NRep));
                    XXa_n_tmp(:,Dist == 1,:)  = XXa_n_tmp(:,Dist == 1,:).*b_mtx_n(:,Dist == 1,:);
                    X_hat = sum(reshape(U_prob.*XXa_n_tmp,[NAlt,NCT,NVarA,NRep]),1);
                    F = XXa_n_tmp(YYy_n,:,:) - reshape(X_hat,[NCT,NVarA,NRep]);  %NCT x NVarA x NRep
                end
                    if NVarS > 0 && mCT == 0
                        FScale = sum(F.*reshape(b_mtx_n,[1,NVarA,NRep]),2);
%                         FScale = squeeze(sum(FScale,1));
                        FScale = reshape(sum(FScale.*Xs_sliced(:,:,n),1),[NVarS,NRep]);
                    end
                % sum over choice tasks/situations                    
                    sumFsqueezed = reshape(sum(F,1),[NVarA,NRep]);  %NVarA x NRep
                if mCT == 0
                    if sum(Dist == 1) > 0
                        sumFsqueezed(Dist == 1,:) = sumFsqueezed(Dist == 1,:).*b_mtx_n(Dist == 1,:);
                    end
                else
                    Xm_n = Xm_grad(:,:,n)'; % NAlt*NCT x NVarM x 
                    X_hat_m = U_prob.*XXa_n;
                    XXa_n_tmp = XXa_n(YYy_n,:,ones(1, NRep));
                    if sum(Dist == 1) > 0
                        X_hat_m(:,Dist == 1,:) = X_hat_m(:,Dist == 1,:).*b_mtx_n(:,Dist == 1,:);
                        XXa_n_tmp(:,Dist == 1,:) = XXa_n_tmp(:,Dist == 1,:).*b_mtx_n(YYy_n,Dist == 1,:);
                    end
                    X_hat_m = sum(reshape(X_hat_m(:,repmat(1:NVarA,[1,NVarM]),:).*Xm_n(:, kron(1:NVarM,ones(1,NVarA))),[NAlt,NCT,NVarA*NVarM,NRep]),1);
                    X_tmp = XXa_n_tmp(:,repmat(1:NVarA,[1,NVarM]),:).*Xm_n(YYy_n, kron(1:NVarM,ones(1,NVarA)));
                    Fm = X_tmp - reshape(X_hat_m,[NCT,NVarA*NVarM,NRep]);  %NCT x NVarA*NVarM x NRep
                    sumFsqueezed_m = reshape(sum(Fm,1),[NVarA*NVarM,NRep]);  %NVarA x NRep
                end
                if NVarNLT == 1 && mCT == 0
                    XXt_n = XXt(:,:,n);
                    XXtt = XXt_n*b_mtx_n(NLTVariables,:); %NAlt*NCT x NRep
                    X_hat_lam = sum(reshape(reshape(U_prob(:,1,:),[NAlt*NCT,NRep]).*XXtt,[NAlt,NCT,NRep]),1);
                    F3 = XXtt(YY(:,n) == 1,:) - reshape(X_hat_lam,[NCT,NRep]); % CT x NRep
                    F3sum = sum(F3,1); % 1  x NRep
                elseif NVarNLT > 1 && mCT == 0
                    XXt_n = XXt(:,:,n);
                    XXtt = XXt_n.*permute(b_mtx_n(NLTVariables,:,ones(NCT*NAlt,1)),[3,1,2]); %NAlt*NCT x NVarNLT x NRep
                    X_hat_lam = sum(reshape(U_prob.*XXtt,[NAlt,NCT,NVarNLT,NRep]),1);
                    F3 = XXtt(YY(:,n) == 1,:,:) - reshape(X_hat_lam,[NCT,NVarNLT,NRep]); % CT x NVarNLT x NRep
                    F3sum = reshape(sum(F3,1),[NVarNLT,NRep]); % NVarNLT  x NRep
                end
            else % WTP_space > 0
                % b_mtx = permute(reshape(b_mtx,[NVarA,NRep,NAlt*NCT, NP]), [3, 1, 2, 4]); % NAlt*NCT x NvarA x NRep x NP
                if mCT == 0
                    Xalpha = XXa_n(:,1:end-WTP_space).*reshape(b_mtx_n(WTP_matrix,:),[1,NVarA-WTP_space,NRep]);
                    % for cost variables
                    b_mtx_grad_n = b_mtx_grad(:,:,n);
                else
                    Xm_n = Xm_grad(:,:,n)'; % NAlt*NCT x NVarM x 
                    Xalpha = XXa_n(:,1:end-WTP_space).*b_mtx_n(:,WTP_matrix,:);
                    b_mtx_grad_n = b_mtx_grad(:,:,:,n);
                    if sum(Dist(1:end-WTP_space) == 1) > 0
                        Xalpha(:,Dist(1:end-WTP_space) == 1,:) = Xalpha(:,Dist(1:end-WTP_space) == 1,:).*b_mtx_grad_n(:,Dist(1:end-WTP_space) == 1,:);
                    end
                    Xalpha_m = Xalpha(:,repmat(1:(NVarA-WTP_space),[1,NVarM]),:).*Xm_n(:, kron(1:NVarM,ones(1,NVarA-WTP_space)));
                    X_hat1_m = sum(reshape(U_prob.*Xalpha_m,[NAlt,NCT,(NVarA-WTP_space)*NVarM,NRep]),1);
                    F1_m = Xalpha_m(YY(:,n) == 1,:,:) - reshape(X_hat1_m,[NCT,(NVarA-WTP_space)*NVarM,NRep]);  %NCT x NVarA-WTP_space x NRep
                end
                % for non-cost variables
                X_hat1 = sum(reshape(U_prob.*Xalpha,[NAlt,NCT,NVarA-WTP_space,NRep]),1);
                F1 = Xalpha(YY(:,n) == 1,:,:) - reshape(X_hat1,[NCT,NVarA-WTP_space,NRep]);  %NCT x NVarA-WTP_space x NRep

                if WTP_space == 1 % without starting the loop
                    if mCT == 0
                        pX = XXa_n(:,NVarA) + XXa_n(:,1:end-WTP_space)*b_mtx_grad_n(1:end-WTP_space,:);
                    else
                        pX = XXa_n(:,NVarA) + sum(XXa_n(:,1:end-WTP_space).*b_mtx_grad_n(:,1:end-WTP_space,:),2);
                        if sum(Dist(end) == 1) > 0
                            pX = pX.*b_mtx_grad_n(:,NVarA,:);
                        end
                        pX_m = pX.*Xm_n; % NAlt*NCT, NVarM, NRep
                        pX = reshape(pX, [NAlt*NCT, NRep]);
                        X_hat2_m = sum(reshape(U_prob.*pX_m,[NAlt,NCT,NVarM,NRep]),1);
                        F2_m = pX_m(YY(:,n) == 1,:,:) - reshape(X_hat2_m,[NCT,NVarM,NRep]);  %NCT x NVarM x NRep
                        F1_m = reshape(sum(F1_m,1), [NVarA-1, NVarM, NRep]);
                        F2_m = reshape(sum(F2_m,1), [1, NVarM, NRep]);
                        sumFsqueezed_m = cat(1,F1_m,F2_m);
                        sumFsqueezed_m = reshape(sumFsqueezed_m,[NVarA*NVarM,NRep]);  %NVarA x NRep

                    end
                    X_hat2 = sum(reshape(reshape(U_prob,[NAlt*NCT,NRep]).*pX,[NAlt,NCT,WTP_space,NRep]),1);
                    F2 = pX(YY(:,n) == 1,:) - reshape(X_hat2,[NCT,NRep]);  %NCT x WTP_space x NRep
                else
                    pX = zeros(NCT*NAlt,WTP_space,NRep);
                    for i = 1:WTP_space
                        if mCT == 0
                            pX(:,i,:) = XXa_n(:,NVarA-WTP_space+i) + XXa_n(:,WTP_matrix == NVarA-WTP_space+i)*b_mtx_grad_n(WTP_matrix == NVarA-WTP_space+i,:);
                        else
                            pX(:,i,:) = XXa_n(:,NVarA-WTP_space+i) + sum(XXa_n(:,WTP_matrix == NVarA-WTP_space+i).*b_mtx_grad_n(:,WTP_matrix == NVarA-WTP_space+i,:),2);
                            if Dist(NVarA-WTP_space+i) == 1
                                pX(:,i,:) = pX(:,i,:).*b_mtx_grad_n(:,NVarA-WTP_space+i,:);
                            end
                        end
                    end
                    X_hat2 = sum(reshape(U_prob.*pX,[NAlt,NCT,WTP_space,NRep]),1);
                    F2 = pX(YY(:,n) == 1,:,:) - reshape(X_hat2,[NCT,WTP_space,NRep]);  %NCT x WTP_space x NRep
                end
                if mCT ~= 0 && WTP_space > 1
                    pX_m = pX(:,repmat(1:WTP_space,[1,NVarM]),:).*Xm_n(:,kron(1:NVarM,ones(1,WTP_space)));
                    X_hat2_m = sum(reshape(U_prob.*pX_m,[NAlt,NCT,WTP_space*NVarM,NRep]),1);
                    F2_m = pX_m(YY(:,n) == 1,:,:) - reshape(X_hat2_m,[NCT,WTP_space*NVarM,NRep]);
                    F1_m = reshape(sum(F1_m,1), [NVarA-WTP_space, NVarM, NRep]);
                    F2_m = reshape(sum(F2_m,1), [WTP_space, NVarM, NRep]);
                    sumFsqueezed_m = reshape(cat(1,F1_m,F2_m),[NVarA*NVarM,NRep]);
                end
                if NVarS > 0 && mCT == 0
                    FScale = sum(reshape(F2,[NCT,WTP_space,NRep]).*reshape(b_mtx_grad_n(NVarA-WTP_space+1:end,:),[1,WTP_space,NRep]),2);
                    Xs_tmp = Xs_sliced(:,:,n);
                    FScale = FScale.*Xs_tmp;
                    FScale = reshape(sum(FScale,1),[NVarS,NRep]);
                end
                sumFsqueezed = [reshape(sum(F1,1),[NVarA-WTP_space,NRep]);reshape(sum(F2,1),[WTP_space,NRep])];  %NVarA x NRep
                if sum(Dist == 1) > 0 && mCT == 0
                      sumFsqueezed(Dist == 1,:) = sumFsqueezed(Dist == 1,:).*b_mtx_grad_n(Dist == 1,:);
                end

                if NVarNLT == 1 && mCT == 0
                    XXt_n = XXt(:,:,n);
                    XXtt = XXt_n*b_mtx_n(NLTVariables,:,:); %NAlt*NCT x NRep
                    X_hat_lam = sum(reshape(squeeze(U_prob(:,1,:)).*XXtt,[NAlt,NCT,NRep]),1);
                    F3 = XXtt(YY(:,n) == 1,:) - reshape(X_hat_lam,[NCT,NRep]) ; % CT x NRep  
                    F3sum = sum(F3,1); % 1  x NRep
                elseif NVarNLT > 1 && mCT == 0
                    XXt_n = XXt(:,:,n);
                    XXtt = XXt_n.*permute(b_mtx_n(NLTVariables,:,ones(NCT*NAlt,1)),[3 1 2]); %NAlt*NCT x NVarNLT x NRep
                    X_hat_lam = sum(reshape(U_prob.*XXtt,[NAlt,NCT,NVarNLT,NRep]),1);
                    F3 = XXtt(YY(:,n) == 1,:,:) - reshape(X_hat_lam,[NCT,NVarNLT,NRep]); % CT x NVarNLT x NRep                      
                    F3sum = squeeze(sum(F3,1)); % NVarNLT  x NRep
                end
            end
            if mCT ~= 0 % the coefficients differ between the rows
                TaskSize = NAlt*ones(NCT,1);
                if NVarS > 0
                    Ub = sum(XXa_n.*b_mtx_n,2).*Xs_sliced(repelem((1:NCT)',NAlt),:,n); % NAlt*NCT x NVarS x NRep
                    FScale = mxl_task_gradient(Ub,U_prob,YYy_n,TaskSize,NRep);
                end
                if NVarNLT > 0
                    XXtt = XXt(:,:,n).*b_mtx_n(:,NLTVariables,:); % NAlt*NCT x NVarNLT x NRep
                    F3sum = mxl_task_gradient(XXtt,U_prob,YYy_n,TaskSize,NRep); % NVarNLT x NRep
                end
            end
            if XsByAlt % the utility of each alternative times its own Xs, not the Xs of the first alternative
                if mCT == 0
                    Ub = reshape(XXa_n*b_mtx_n,[NAlt*NCT,1,NRep]);
                else
                    Ub = sum(XXa_n.*b_mtx_n,2);
                end
                FScale = mxl_task_gradient(Ub.*Xs_rows(:,:,n),U_prob,YYy_n,NAlt*ones(NCT,1),NRep); % NVarS x NRep
            end
            
            if any(otherDist) % derivatives of the coefficients that are not normal or lognormal
                if WTP_space > 0
                    bOther = b_mtx_grad_n(otherDist,:);
                else
                    bOther = b_mtx_n(otherDist,:);
                end
                [dA,dB,dZ] = mxl_dist_derivatives(Dist(otherDist),b0(otherDist),thetaB(otherDist),zOther(:,:,n),bOther);
            end
            if FullCov == 0
                sumVC2tmp = sumFsqueezed.*VC2(:,:,n);  % NVarA x NRep
                if any(otherDist)
                    sumVC2tmp(otherDist,:) = sumFsqueezed(otherDist,:).*dB;
                end
            else % FullCov = 1
                if any(otherDist) % row of VC divided by its length: dz/dVC = (err - z*VC)/length
                    sumFz = sumFsqueezed;
                    sumFz(otherDist,:) = sumFz(otherDist,:).*dZ./VClength;
                    z_n = zeros(NVarA,NRep);
                    z_n(otherDist,:) = zOther(:,:,n);
                    sumVC2tmp = sumFz(indx1,:).*(VC2f(indx2,:,n) - z_n(indx1,:).*VCother);
                    sumVC2tmp(DiagIndex(otherDist),:) = sumFsqueezed(otherDist,:).*dB; % second parameters
                else
                    sumVC2tmp = sumFsqueezed(indx1,:).*VC2f(indx2,:,n);
                end
            end
            if any(otherDist)
                sumFsqueezed(otherDist,:) = sumFsqueezed(otherDist,:).*dA;
            end
            gtmp = -mean([sumFsqueezed.*U_prod;sumVC2tmp.*U_prod],2)./p0(n);
            if NVarS > 0
                gtmp = [gtmp;-mean(FScale.*U_prod,2)./p0(n)];
            end
            if NVarNLT > 0
                gtmp = [gtmp;-mean(F3sum.*U_prod,2)./p0(n)];
            end
            g(n,:) = gtmp';
            if mCT ~= 0
                gmm(n,:) = -mean(sumFsqueezed_m.*U_prod,2)./p0(n);
            end
        end
        
    else % data has missing choices
       
% save tmp1        
        for n = 1:NP
            YYy_n = YY(:,n) == 1;
            YnanInd = ~isnan(YY(:,n));
            XXa_n = XXa(:,:,n);
            if mCT == 0
                b_mtx_n = b_mtx(:,:,n);
            else
                b_mtx_n = b_mtx(:,:,:,n);
                Xm_n = Xm_grad(:,:,n)';
            end
            NAltMissIndExp_n = NAltMissIndExp(:,n);
            NAltMissIndExp_n = NAltMissIndExp_n(YnanInd);
            if WTP_space > 0
                if mCT == 0
                    b_mtx_wtp = reshape(b_mtx_n,[1,NVarA,NRep]);
                    Xalpha = XXa_n(YnanInd,1:end-WTP_space).*b_mtx_wtp(:,WTP_matrix,:);
                    b_mtx_grad_n = b_mtx_grad(:,:,n);
                else
                    b_mtx_grad_n = b_mtx_grad(:,:,:,n);
                    Xalpha = XXa_n(YnanInd,1:end-WTP_space).*b_mtx_n(YnanInd,WTP_matrix,:);
                    if sum(Dist(1:end-WTP_space) == 1) > 0
                        Xalpha(:,Dist(1:end-WTP_space) == 1,:) = Xalpha(:,Dist(1:end-WTP_space) == 1,:).*b_mtx_grad_n(YnanInd,Dist(1:end-WTP_space) == 1,:);
                    end
                    pX = zeros(sum(YnanInd),WTP_space,NRep);
                    for i = 1:WTP_space
                        CostInd = NVarA-WTP_space+i;
                        pX(:,i,:) = XXa_n(YnanInd,CostInd) + sum(XXa_n(YnanInd,WTP_matrix == CostInd).*b_mtx_grad_n(YnanInd,WTP_matrix == CostInd,:),2);
                        if Dist(CostInd) == 1
                            pX(:,i,:) = pX(:,i,:).*b_mtx_grad_n(YnanInd,CostInd,:);
                        end
                    end
                end
            end
            if var(NAltMissIndExp_n(NAltMissIndExp_n > 0)) == 0 % if NAlt is constant per individual (but can vary between individuals)
                if mCT == 0
                    U = reshape(XXa_n(YnanInd,:)*b_mtx_n,[NAltMiss(n),NCTMiss(n),NRep]);
                else
                    U = reshape(sum(XXa_n(YnanInd,:).*b_mtx_n(YnanInd,:,:),2),[NAltMiss(n),NCTMiss(n),NRep]);
                end
                U = exp(U - max(U,[],1));
                U_sum = reshape(sum(U,1),[1,NCTMiss(n),NRep]);
                U_prob = U./U_sum;  % NAlt x NCT x NRep
                U_prod = prod(reshape(U_prob(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]),1);  % 1 x NRep
                U_prob = reshape(U_prob,[NAltMiss(n)*NCTMiss(n),1,NRep]);  % NAlt*NCT x NVarA x NRep
                
                if WTP_space == 0
                    X_hat = sum(reshape(U_prob.*XXa_n(YnanInd,:),[NAltMiss(n),NCTMiss(n),NVarA,NRep]),1);
                    X_hat = reshape(X_hat,[NCTMiss(n),NVarA,NRep]);
                else
                    X_hat1 = sum(reshape(U_prob.*Xalpha,[NAltMiss(n),NCTMiss(n),NVarA-WTP_space,NRep]),1);
                    X_hat1 = reshape(X_hat1,[NCTMiss(n),NVarA-WTP_space,NRep]);
                    if WTP_space == 1
                        if mCT == 0
                            pX = XXa_n(YnanInd,NVarA) + XXa_n(YnanInd,1:end-WTP_space)*b_mtx_grad_n(1:end-WTP_space,:);
                            X_hat2 = sum(reshape(reshape(U_prob,[NAltMiss(n).*NCTMiss(n),NRep]).*pX,[NAltMiss(n),NCTMiss(n),WTP_space,NRep]),1);
                            X_hat2 = reshape(X_hat2,[NCTMiss(n),NRep]);
                        else
                            pX = XXa_n(YnanInd,NVarA) + sum(XXa_n(YnanInd,1:end-WTP_space).*b_mtx_grad_n(YnanInd,1:end-WTP_space,:),2);
                            if Dist(end) == 1
                                pX = pX.*b_mtx_grad_n(YnanInd,NVarA,:);
                            end
                            X_hat2 = sum(reshape(U_prob.*pX,[NAltMiss(n),NCTMiss(n),WTP_space,NRep]),1);
                            X_hat2 = reshape(X_hat2,[NCTMiss(n),WTP_space,NRep]);
                        end
                    elseif mCT ~= 0
                        X_hat2 = sum(reshape(U_prob.*pX,[NAltMiss(n),NCTMiss(n),WTP_space,NRep]),1);
                        X_hat2 = reshape(X_hat2,[NCTMiss(n),WTP_space,NRep]);
                    end
                end
            else
                NAltMissInd_n = NAltMissInd(:,n);
                NAltMissInd_n = NAltMissInd_n(MissingCT(:,n) == 0);
                if mCT == 0
                    U = XXa_n(YnanInd,:)*b_mtx_n;
                else
                    U = reshape(sum(XXa_n(YnanInd,:).*b_mtx_n(YnanInd,:,:),2),[sum(YnanInd),NRep]);
                end
                Uniq = unique(NAltMissIndExp_n);
                U_prob = zeros(size(U,1),1,NRep);
                XXa_tmp = XXa_n(YnanInd,:);
                if WTP_space == 0
                    X_hat = zeros(NCTMiss(n),NVarA,NRep);
                else
                    X_hat1 = zeros(NCTMiss(n),NVarA-WTP_space,NRep);
                    if mCT == 0
                        X_hat2 = zeros(NCTMiss(n),NRep);
                        pX = XXa_tmp(:,NVarA) + XXa_tmp(:,1:end-WTP_space)*b_mtx_grad_n(1:end-WTP_space,:);
                    else
                        X_hat2 = zeros(NCTMiss(n),WTP_space,NRep);
                    end
                end
                if length(Uniq) == 2 % choice tasks with 2 different numbers of alternatives
                    U_tmp = U(NAltMissIndExp_n == Uniq(1),:);
                    U_tmp = reshape(U_tmp,[Uniq(1),size(U_tmp,1)/Uniq(1),NRep]);
                    U_max_tmp = max(U_tmp);
                    U_tmp = exp(U_tmp - U_max_tmp);
                    U_sum = reshape(sum(U_tmp,1),[1,size(U_tmp,2),NRep]);
                    U_tmp = U_tmp./U_sum;
                    U_prob(NAltMissIndExp_n == Uniq(1),:,:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(1),1,NRep]);
                    if WTP_space == 0
                        X_hat_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(1),:,:).*XXa_tmp(NAltMissIndExp_n == Uniq(1),:),[Uniq(1),size(U_tmp,2),NVarA,NRep]),1);
                        X_hat(NAltMissInd_n == Uniq(1),:,:) = reshape(X_hat_tmp,[size(U_tmp,2),NVarA,NRep]);
                    else
                        X_hat1_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(1),:,:).*Xalpha(NAltMissIndExp_n == Uniq(1),:,:),[Uniq(1),size(U_tmp,2),NVarA-WTP_space,NRep]),1);
                        X_hat1(NAltMissInd_n == Uniq(1),:,:) = reshape(X_hat1_tmp,[size(U_tmp,2),NVarA-WTP_space,NRep]);
                        if mCT == 0
                            X_hat2_tmp = sum(reshape(reshape(U_prob(NAltMissIndExp_n == Uniq(1),:,:),[size(U_prob(NAltMissIndExp_n == Uniq(1),:,:),1),NRep]).*pX(NAltMissIndExp_n == Uniq(1),:),[Uniq(1),size(U_tmp,2),NRep]),1);
                            X_hat2(NAltMissInd_n == Uniq(1),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),NRep]);
                        else
                            X_hat2_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(1),:,:).*pX(NAltMissIndExp_n == Uniq(1),:,:),[Uniq(1),size(U_tmp,2),WTP_space,NRep]),1);
                            X_hat2(NAltMissInd_n == Uniq(1),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),WTP_space,NRep]);
                        end
                    end
                    U_tmp = U(NAltMissIndExp_n == Uniq(2),:);
                    U_tmp = reshape(U_tmp,[Uniq(2),size(U_tmp,1)/Uniq(2),NRep]);
                    U_tmp = exp(U_tmp - max(U_tmp));
                    U_sum = reshape(sum(U_tmp,1),[1,size(U_tmp,2),NRep]);
                    U_tmp = U_tmp./U_sum;
                    U_prob(NAltMissIndExp_n == Uniq(2),:,:)= reshape(U_tmp,[size(U_tmp,2)*Uniq(2),1,NRep]);
                    if WTP_space == 0
                        X_hat_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(2),:,:).*XXa_tmp(NAltMissIndExp_n == Uniq(2),:),[Uniq(2),size(U_tmp,2),NVarA,NRep]),1);
                        X_hat(NAltMissInd_n == Uniq(2),:,:) = reshape(X_hat_tmp,[size(U_tmp,2),NVarA,NRep]);
                    else
                        X_hat1_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(2),:,:).*Xalpha(NAltMissIndExp_n == Uniq(2),:,:),[Uniq(2),size(U_tmp,2),NVarA-WTP_space,NRep]),1);
                        X_hat1(NAltMissInd_n == Uniq(2),:,:) = reshape(X_hat1_tmp,[size(U_tmp,2),NVarA-WTP_space,NRep]);
                        if mCT == 0
                            X_hat2_tmp = sum(reshape(reshape(U_prob(NAltMissIndExp_n == Uniq(2),:,:),[size(U_prob(NAltMissIndExp_n == Uniq(2),:,:),1),NRep]).*pX(NAltMissIndExp_n == Uniq(2),:),[Uniq(2),size(U_tmp,2),NRep]),1);
                            X_hat2(NAltMissInd_n == Uniq(2),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),NRep]);
                        else
                            X_hat2_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(2),:,:).*pX(NAltMissIndExp_n == Uniq(2),:,:),[Uniq(2),size(U_tmp,2),WTP_space,NRep]),1);
                            X_hat2(NAltMissInd_n == Uniq(2),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),WTP_space,NRep]);
                        end
                    end
                else % choice tasks with 3+ different numbers of alternatives
                    for i = 1:length(Uniq)
                        U_tmp = U(NAltMissIndExp_n == Uniq(i),:);
                        U_tmp = reshape(U_tmp,[Uniq(i),size(U_tmp,1)/Uniq(i),NRep]);
                        U_tmp = exp(U_tmp - max(U_tmp));
                        U_sum = reshape(sum(U_tmp,1),[1,size(U_tmp,2),NRep]);
                        U_tmp = U_tmp./U_sum;
                        U_prob(NAltMissIndExp_n == Uniq(i),:,:) = reshape(U_tmp,[size(U_tmp,2)*Uniq(i),1,NRep]);
                        if WTP_space == 0
                            X_hat_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(i),:,:).*XXa_tmp(NAltMissIndExp_n == Uniq(i),:),[Uniq(i),size(U_tmp,2),NVarA,NRep]),1);
                            X_hat(NAltMissInd_n == Uniq(i),:,:) = reshape(X_hat_tmp,[size(U_tmp,2),NVarA,NRep]);
                        else
                            X_hat1_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(i),:,:).*Xalpha(NAltMissIndExp_n == Uniq(i),:,:),[Uniq(i),size(U_tmp,2),NVarA-WTP_space,NRep]),1);
                            X_hat1(NAltMissInd_n == Uniq(i),:,:) = reshape(X_hat1_tmp,[size(U_tmp,2),NVarA-WTP_space,NRep]);
                            if mCT == 0
                                X_hat2_tmp = sum(reshape(reshape(U_prob(NAltMissIndExp_n == Uniq(i),:,:),[size(U_prob(NAltMissIndExp_n == Uniq(i),:,:),1),NRep]).*pX(NAltMissIndExp_n == Uniq(i),:),[Uniq(i),size(U_tmp,2),NRep]),1);
                                X_hat2(NAltMissInd_n == Uniq(i),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),NRep]);
                            else
                                X_hat2_tmp = sum(reshape(U_prob(NAltMissIndExp_n == Uniq(i),:,:).*pX(NAltMissIndExp_n == Uniq(i),:,:),[Uniq(i),size(U_tmp,2),WTP_space,NRep]),1);
                                X_hat2(NAltMissInd_n == Uniq(i),:,:) = reshape(X_hat2_tmp,[size(U_tmp,2),WTP_space,NRep]);
                            end
                        end
                    end
                end
                U_prod = prod(reshape(U_prob(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]),1);  % 1 x NRep
            end
            
            if RealMin == 1
                p0(n) = max(mean(U_prod),realmin);
            else
                p0(n) = mean(U_prod);
            end
                        
            % calculations for gradient
            if WTP_space == 0
                if mCT == 0
                    F = XXa_n(YYy_n,:) - X_hat;  %NCT x NVarA x NRep
                    if NVarS > 0
                        FScale = sum(F.*reshape(b_mtx_n,[1,NVarA,NRep]),2);
                        Xs_tmp = Xs_sliced(:,:,n); %
                        Xs_tmp = Xs_tmp(MissingCT(:,n) == 0,:);
                        FScale = reshape(sum(FScale.*Xs_tmp,1),[NVarS,NRep]);
                    end
                    sumFsqueezed = reshape(sum(F,1),[NVarA,NRep]);  %NVarA x NRep
                    if sum(Dist == 1) > 0
                        sumFsqueezed(Dist == 1,:) = sumFsqueezed(Dist == 1,:).*b_mtx_n(Dist == 1,:);
                    end
                else
                    NAltMissInd_n = NAltMissInd(:,n);
                    NAltMissInd_n = NAltMissInd_n(MissingCT(:,n) == 0);
                    Xgrad = XXa_n(YnanInd,:,ones(1,NRep));
                    if sum(Dist == 1) > 0
                        Xgrad(:,Dist == 1,:) = Xgrad(:,Dist == 1,:).*b_mtx_n(YnanInd,Dist == 1,:);
                    end
                    if NVarS > 0
                        Xs_tmp = Xs_sliced(MissingCT(:,n) == 0,:,n);
                        Ub = sum(XXa_n(YnanInd,:).*b_mtx_n(YnanInd,:,:),2).*Xs_tmp(repelem((1:NCTMiss(n))',NAltMissInd_n),:);
                        FScale = mxl_task_gradient(Ub,U_prob,YYy_n(YnanInd),NAltMissInd_n,NRep);
                    end
                    sumFsqueezed = mxl_task_gradient(Xgrad,U_prob,YYy_n(YnanInd),NAltMissInd_n,NRep);
                    Xm_av = Xm_n(YnanInd,:);
                    Xgrad_m = Xgrad(:,repmat(1:NVarA,[1,NVarM]),:).*Xm_av(:,kron(1:NVarM,ones(1,NVarA)));
                    sumFsqueezed_m = mxl_task_gradient(Xgrad_m,U_prob,YYy_n(YnanInd),NAltMissInd_n,NRep);
                end
            else % WTP_space > 0
                F1 = Xalpha(YYy_n(YnanInd) == 1,:,:) - X_hat1;  %NCT x NVarA-WTP_space x NRep
                % for cost variables
                if WTP_space == 1 % without starting the loop
                    F2 = pX(YYy_n(YnanInd) == 1,:,:) - X_hat2;
                else
                    if mCT == 0
                        pX = zeros(sum(YnanInd),WTP_space,NRep);
                        for i = 1:WTP_space
                            pX(:,i,:) = XXa_n(YnanInd,NVarA-WTP_space+i) + XXa_n(YnanInd,WTP_matrix == NVarA-WTP_space+i)*b_mtx_grad_n(WTP_matrix == NVarA-WTP_space+i,:);
                        end
                        TaskSize = NAltMissInd(MissingCT(:,n) == 0,n);
                        if all(TaskSize == TaskSize(1))
                            X_hat2 = sum(reshape(U_prob.*pX,[NAltMiss(n),NCTMiss(n),WTP_space,NRep]),1);
                            X_hat2 = reshape(X_hat2,[NCTMiss(n),WTP_space,NRep]);
                        else % choice tasks with different numbers of alternatives
                            X_hat2 = zeros(NCTMiss(n),WTP_space,NRep);
                            LastRow = cumsum(TaskSize);
                            for t = 1:NCTMiss(n)
                                TaskRows = LastRow(t)-TaskSize(t)+1:LastRow(t);
                                X_hat2(t,:,:) = sum(U_prob(TaskRows,:,:).*pX(TaskRows,:,:),1);
                            end
                        end
                        F2 = pX(YYy_n(YnanInd) == 1,:,:) - X_hat2;
                    else
                        F2 = pX(YYy_n(YnanInd) == 1,:,:) - X_hat2;
                    end
                end
                sumFsqueezed = [reshape(sum(F1,1),[NVarA-WTP_space,NRep]);reshape(sum(F2,1),[WTP_space,NRep])];  %NVarA x NRep
                if NVarS > 0
                    Xs_tmp = Xs_sliced(:,:,n); %
                    Xs_tmp = Xs_tmp(MissingCT(:,n) == 0,:);
                    if mCT == 0
                        FScale = sum(reshape(F2,[NCTMiss(n),WTP_space,NRep]).*reshape(b_mtx_grad_n(NVarA-WTP_space+1:end,:),[1,WTP_space,NRep]),2);
                        FScale = FScale.*Xs_tmp;
                        FScale = reshape(sum(FScale,1),[NVarS,NRep]);
                    else
                        TaskSize = NAltMissInd(MissingCT(:,n) == 0,n);
                        Ub = sum(XXa_n(YnanInd,:).*b_mtx_n(YnanInd,:,:),2).*Xs_tmp(repelem((1:NCTMiss(n))',TaskSize),:);
                        FScale = mxl_task_gradient(Ub,U_prob,YYy_n(YnanInd),TaskSize,NRep);
                    end
                end
                if sum(Dist == 1) > 0 && mCT == 0
                    sumFsqueezed(Dist == 1,:) = sumFsqueezed(Dist == 1,:).*b_mtx_grad_n(Dist == 1,:);
                end
                if mCT ~= 0
                    NAltMissInd_n = NAltMissInd(:,n);
                    NAltMissInd_n = NAltMissInd_n(MissingCT(:,n) == 0);
                    Xm_av = Xm_n(YnanInd,:);
                    Xalpha_m = Xalpha(:,repmat(1:(NVarA-WTP_space),[1,NVarM]),:).*Xm_av(:,kron(1:NVarM,ones(1,NVarA-WTP_space)));
                    sumF1_m = mxl_task_gradient(Xalpha_m,U_prob,YYy_n(YnanInd),NAltMissInd_n,NRep);
                    pX_m = pX(:,repmat(1:WTP_space,[1,NVarM]),:).*Xm_av(:,kron(1:NVarM,ones(1,WTP_space)));
                    sumF2_m = mxl_task_gradient(pX_m,U_prob,YYy_n(YnanInd),NAltMissInd_n,NRep);
                    sumFsqueezed_m = reshape(cat(1,reshape(sumF1_m,[NVarA-WTP_space,NVarM,NRep]),reshape(sumF2_m,[WTP_space,NVarM,NRep])),[NVarA*NVarM,NRep]);
                end
            end
            if XsByAlt % the utility of each alternative times its own Xs, not the Xs of the first alternative
                if mCT == 0
                    Ub = reshape(XXa_n(YnanInd,:)*b_mtx_n,[sum(YnanInd),1,NRep]);
                else
                    Ub = sum(XXa_n(YnanInd,:).*b_mtx_n(YnanInd,:,:),2);
                end
                FScale = mxl_task_gradient(Ub.*Xs_rows(YnanInd,:,n),U_prob,YYy_n(YnanInd),NAltMissInd(MissingCT(:,n) == 0,n),NRep); % NVarS x NRep
            end
            
            if any(otherDist) % derivatives of the coefficients that are not normal or lognormal
                if WTP_space > 0
                    bOther = b_mtx_grad_n(otherDist,:);
                else
                    bOther = b_mtx_n(otherDist,:);
                end
                [dA,dB,dZ] = mxl_dist_derivatives(Dist(otherDist),b0(otherDist),thetaB(otherDist),zOther(:,:,n),bOther);
            end
            if FullCov == 0
                sumVC2tmp = sumFsqueezed.*VC2(:,:,n);  % NVarA x NRep
                if any(otherDist)
                    sumVC2tmp(otherDist,:) = sumFsqueezed(otherDist,:).*dB;
                end
            else % FullCov = 1
                if any(otherDist) % row of VC divided by its length: dz/dVC = (err - z*VC)/length
                    sumFz = sumFsqueezed;
                    sumFz(otherDist,:) = sumFz(otherDist,:).*dZ./VClength;
                    z_n = zeros(NVarA,NRep);
                    z_n(otherDist,:) = zOther(:,:,n);
                    sumVC2tmp = sumFz(indx1,:).*(VC2f(indx2,:,n) - z_n(indx1,:).*VCother);
                    sumVC2tmp(DiagIndex(otherDist),:) = sumFsqueezed(otherDist,:).*dB; % second parameters
                else
                    sumVC2tmp = sumFsqueezed(indx1,:).*VC2f(indx2,:,n);
                end
            end
            if any(otherDist)
                sumFsqueezed(otherDist,:) = sumFsqueezed(otherDist,:).*dA;
            end
            gtmp = -mean([sumFsqueezed.*U_prod;sumVC2tmp.*U_prod],2)./p0(n);
            if NVarS > 0
                gtmp = [gtmp;-mean(FScale.*U_prod,2)./p0(n)];
            end
            if NVarNLT > 0
                if mCT == 0
                    XXtt = XXt(YnanInd,:,n).*permute(b_mtx_n(NLTVariables,:),[3,1,2]); % rows x NVarNLT x NRep
                else
                    XXtt = XXt(YnanInd,:,n).*b_mtx_n(YnanInd,NLTVariables,:);
                end
                F3sum = mxl_task_gradient(XXtt,U_prob,YYy_n(YnanInd),NAltMissInd(MissingCT(:,n) == 0,n),NRep); % NVarNLT x NRep
                gtmp = [gtmp;-mean(F3sum.*U_prod,2)./p0(n)];
            end
            
            g(n,:) = gtmp';
            if mCT ~= 0
                gmm(n,:) = -mean(sumFsqueezed_m.*U_prod,2)./p0(n);
            end
        end
    end
    if NVarM > 0
        if mCT == 0
            gm =  g(:,repmat(1:NVarA,[1,NVarM])).*(XXm(kron(1:NVarM,ones(1,NVarA)),:)');
        else
            gm = gmm;
        end
        if FullCov == 0
            g = [g(:,1:2*NVarA),gm,g(:,2*NVarA+1:end)];
        else
            g = [g(:,1:NVarA*(NVarA/2+1.5)),gm,g(:,NVarA*(NVarA/2+1.5)+1:end)];
        end
    end  
    
elseif nargout == 3 % function value + gradient + hessian
    
    if FullCov == 0
        g = zeros(NP,2*NVarA);
        VC2 = reshape(err,[NVarA,NRep,NP]); % the coefficients are b0a + b0v.*err: the second parameters are the standard deviations themselves
        VC2f = zeros(0,0,NP);
        NVarG = 2*NVarA; % general no. of parameters
    else
        g = zeros(NP,2*NVarA+NVarA*(NVarA-1)/2);
        VC2 = zeros(0,0,NP);
        VC2f = reshape(err,[NVarA,NRep,NP]);
        NVarG = 2*NVarA+NVarA*(NVarA-1)/2;
    end
    hx1 = zeros(NVarG,NVarG,NP);
    hx2 = zeros(NVarG,NVarG,NP);
    if exist('pagemtimes','builtin')==0 && exist('pagemtimes','file')==0
        error('LL_mxl: pagemtimes (R2020b+) required for the analytic-Hessian path; use a newer MATLAB or set EstimOpt.NumGrad=1.');
    end
    tmpA = permute(XXa,[2,4,1,3]);
    XXX = permute(pagemtimes(tmpA,'none',tmpA,'transpose'),[3,1,2,4]);
    
    if any(isnan(XXa(:))) == 0 % faster version for complete dataset
        YYy = (YY == 1);
        parfor n = 1:NP
            XXa_n = XXa(:,:,n);
            YYy_n = YYy(:,n);
            b_mtx_n = b_mtx(:,:,n);
            U = reshape(XXa_n*b_mtx_n,[NAlt,NCT,NRep]);  % NAlt x NCT x NRep
            %             U_max = max(U);
            %             U = exp(U - U_max(ones(NAlt,1),:,:));  % rescale utility to avoid exploding
            U = exp(U - max(U,[],1));  % rescale utility to avoid exploding
            %             U_sum = reshape(sum(U,1),1,NCT,NRep);
            %             U_prob = U./U_sum(ones(NAlt,1,1),:,:);  % NAlt x NCT x NRep
            U_prob = U./sum(U,1); % NAlt x NCT x NRep
            %             U_prod = prod(reshape(U_prob(YYy_n(:,ones(NRep,1))),NCT,NRep),1);  % 1 x NRep
            U_prod = prod(reshape(U_prob(YYy_n(:,ones(NRep,1))),[NCT,NRep]),1);  % 1 x NRep
            %             p0(n) = mean(U_prod);
            %             p0(n) = max(mean(U_prod),realmin);
            if RealMin == 1
                p0(n) = max(mean(U_prod),realmin);
            else
                p0(n) = mean(U_prod);
            end
            
            % calculations for gradient
            U_prob = reshape(U_prob,[NAlt*NCT,1,NRep]);  % NAlt*NCT x 1 x NRep
            X_hat = reshape(sum(reshape(U_prob.*XXa_n,[NAlt,NCT,NVarA,NRep]),1),[NCT,NVarA,NRep]); % NCT x NVarA x NRep
            F = XXa_n(YYy_n,:) - X_hat;  %NCT x NVarA x NRep
            sumFsqueezed = reshape(sum(F,1),[NVarA,NRep]);  %NVarA x NRep
            if FullCov == 0
                sumVC2tmp = sumFsqueezed.*VC2(:,:,n);  % NVarA x NRep
                g(n,:) = -mean([sumFsqueezed.*U_prod;sumVC2tmp.*U_prod],2)./p0(n);
            else % FullCov = 1
                sumVC2tmp = sumFsqueezed(indx1,:).*VC2f(indx2,:,n);
                g(n,:) = -mean([sumFsqueezed.*U_prod;sumVC2tmp.*U_prod],2)./p0(n);
            end

            % calculations for hessian
            % second term of hessian
            gtmp = [sumFsqueezed;sumVC2tmp];
            hx1(:,:,n) = ((gtmp.*U_prod)*gtmp')./(p0(n)*NRep); %NVarG x NVarG
            
            %third term of hessian
            U_prod = reshape(U_prod,[1,1,NRep]); % 1 x 1 x NRep
            U_prob = reshape(U_prob,[NAlt*NCT,1,1,NRep]); % NAlt*NCT x 1 x 1 x NRep
            X_hat_U = reshape(permute(X_hat.*U_prod,[1 3 2]),[NCT*NRep,NVarA]);
            X_hat = permute(X_hat,[1 3 2]); % NCT x NRep x NVarA
            
            hbbx = reshape(-sum(U_prob.*XXX(:,:,:,n),1),[NVarA,NVarA,NRep]);
            hbb = (mean(hbbx.*U_prod,3)+(X_hat_U')*reshape(X_hat,[NCT*NRep,NVarA])./NRep)./p0(n);
            
            % partial derivative of standard deviations and b
            
            if FullCov == 0
                VC2_n_tmp = reshape(permute(VC2(:,:,n),[2 1]),[1,NRep,NVarA]); % 1 x NRep x NVC
                X_hat_tmp_VC = reshape(X_hat.*VC2_n_tmp,[NCT*NRep,NVarA]);
                hsb = (mean(hbbx.*(U_prod.*reshape(VC2(:,:,n),[1,NVarA,NRep])),3) + X_hat_U'*X_hat_tmp_VC./NRep)./p0(n);
                tmpV = reshape(VC2(:,:,n),[NVarA,1,NRep]);
                VCx_n = pagemtimes(tmpV,'none',tmpV,'transpose');
                hss = (mean(U_prod.*(hbbx.*VCx_n),3) + ...
                reshape(reshape(X_hat_U,[NCT,NRep,NVarA]).*VC2_n_tmp,[NCT*NRep,NVarA])'*X_hat_tmp_VC./NRep)./p0(n);
            else
                VC2_n_tmp = reshape(permute(VC2f(indx2,:,n),[2 1]),[1,NRep,NVarA*(NVarA-1)/2+NVarA]); % 1 x NRep x NVC
                X_hat_tmp_VC = reshape(X_hat(:,:,indx1).*VC2_n_tmp,[NCT*NRep,NVarA*(NVarA-1)/2+NVarA]);
                hsb = (mean((hbbx(:,indx1,:).*U_prod).*reshape(VC2f(indx2,:,n),[1,NVarA*(NVarA-1)/2+NVarA,NRep]),3) + X_hat_U'*X_hat_tmp_VC./NRep)./p0(n);
                tmpR = reshape(VC2f(indx2,:,n),[NVarA*(NVarA-1)/2+NVarA,1,NRep]);
                hss = (mean((U_prod.*hbbx(indx1,indx1,:)).*pagemtimes(tmpR,'none',tmpR,'transpose'),3) + ...
                    reshape(reshape(X_hat_U(:,indx1),[NCT,NRep,NVarA*(NVarA-1)/2+NVarA]).*VC2_n_tmp,[NCT*NRep,NVarA*(NVarA-1)/2+NVarA])'*X_hat_tmp_VC./NRep)./ p0(n);
            end
            hx2(:,:,n) = [hbb,hsb;hsb',hss];
        end
        
    else % this does not currently work
        %         parfor n = 1:NP
        %             U = reshape(XXa(~isnan(YY(:,n)),:,n)*b_mtx(:,:,n),NAlt,NCT-sum(isnan(YY(1:NAlt:end,n))),NRep);
        %             U_max = max(U);
        %             U = exp(U - U_max(ones(NAlt,1),:,:));  % rescale utility to avoid exploding
        %             U_sum = reshape(nansum(U,1),1,NCT-sum(isnan(YY(1:NAlt:end,n))),NRep);
        %             U_prob = U./U_sum(ones(NAlt,1,1),:,:);  % NAlt x NCT x NRep
        %             U_prod = prod(reshape(U_prob(YY(~isnan(YY(:,n)),n*ones(NRep,1))==1),NCT-sum(isnan(YY(1:NAlt:end,n))),NRep),1);  % 1 x NRep
        %             p0(n) = mean(U_prod);
        %             p0(n) = max(mean(U_prod),realmin);
        %
        %             % calculations for gradient
        %             U_prob = reshape(U_prob, NAlt*(NCT-sum(isnan(YY(1:NAlt:end,n)))),1, NRep);  % NAlt*NCT x NVarA x NRep
        %             X_hat = sum(reshape(U_prob(:,ones(1,NVarA,1),:).* XXa(:,:, n*ones(NRep,1)), NAlt, NCT-sum(isnan(YY(1:NAlt:end,n))), NVarA, NRep),1);
        %             F = XXa(YY(:,n) == 1,:,n*ones(NRep,1)) - squeeze(X_hat);  %NCT x NVarA x NRep
        %             sumFsqueezed = squeeze(sum(F,1));  %NVarA x NRep
        %             if FullCov == 0
        %                 sumVC2tmp = sumFsqueezed.*VC2(:,:,n);  % NVarA x NRep
        %                 g(n,:) = -mean([sumFsqueezed.*U_prod(ones(NVarA,1),:); sumVC2tmp.*U_prod(ones(NVarA,1),:)],2)./p0(n);
        %             else % FullCov = 1
        %                 sumVC2tmp = sumFsqueezed(indx1,:).*VC2(indx2,:,n);
        %                 g(n,:) = -mean([sumFsqueezed.*U_prod(ones(NVarA,1),:); sumVC2tmp.*U_prod(ones(NVarA*(NVarA-1)/2+NVarA,1),:)],2)./p0(n);
        %             end
        %         end;
    end
    h = g'*g - sum(hx1 + hx2,3);
end

% p0 = gather(p0);

if RealMin == 1
    p0(p0 < realmin) = realmin; % not max(), which would give an undefined probability (NaN) a value
end
f = -log(p0);

end

function [f,g] = mxl_normal(YY,XXa,XXm,Xs,err,opt,mu,bm,VC,bs,needGradient)
K = opt.NVarA;
R = opt.NRep;
NP = opt.NP;
T = opt.NAlt*opt.NCT;
fullCov = opt.FullCov;
clip = opt.RealMin == 1;
if fullCov && needGradient
    covIndex = sub2ind([K,K],opt.indx1,opt.indx2);
    nCov = K*(K+1)/2;
else
    covIndex = [];
    nCov = K;
end
[data,nWorkers] = mxl_worker_data(struct('YY',YY,'XXa',XXa,'XXm',XXm,'Xs',Xs,'err',err));
f = zeros(NP,1);
g = zeros(NP,(K+nCov+K*opt.NVarM+opt.NVarS)*needGradient);
parfor (n = 1:NP,nWorkers)
    input = data.Value;
    X = input.XXa(:,:,n);
    E = input.err(:,(n-1)*R+(1:R));
    if opt.NVarM == 0
        M = zeros(0,1);
    elseif opt.mCT
        M = input.XXm(:,(n-1)*T+(1:T));
    else
        M = input.XXm(:,n);
    end
    if opt.NVarS > 0
        scaleX = input.Xs((n-1)*T+(1:T),:);
    else
        scaleX = zeros(T,0);
    end
    if needGradient
        [panel,S,Sm,Ss] = mxl_choice(input.YY(:,n),X,M,scaleX,E,opt,mu,bm,VC,bs);
    else
        panel = mxl_choice(input.YY(:,n),X,M,scaleX,E,opt,mu,bm,VC,bs);
        S = []; Sm = []; Ss = [];
    end
    p = mean(panel,2);
    if clip && p < realmin % an undefined probability (NaN) stays undefined
        p = realmin;
    end
    f(n) = -log(p);
    if needGradient
        weighted = S.*panel;
        gm = -mean(weighted,2)./p;
        if ~clip && p > 0 && p < realmin
            % Preserve multiplication order for subnormal panel probabilities.
            if fullCov
                gv = -mean((S(opt.indx1,:).*E(opt.indx2,:)).*panel,2)./p;
            else
                gv = -mean((S.*E).*panel,2)./p;
            end
        elseif fullCov
            % Contract draws before selecting Cholesky entries (no nCov-by-R buffer).
            gc = -(weighted*E')./(R*p);
            gv = gc(covIndex);
            gv = gv(:);
        else
            gv = -mean(weighted.*E,2)./p;
        end
        gmm = -mean(Sm.*panel,2)./p;
        gs = -mean(Ss.*panel,2)./p;
        g(n,:) = [gm;gv;gmm;gs]';
    end
end
end

function [dA,dB,dZ] = mxl_dist_derivatives(Dist,thetaA,thetaB,z,b)
% Derivatives of the coefficients b (rows: Dist 4 and 9-17, columns: draws) from standard normal z:
% dA and dB with respect to the parameters in b0, A = exp(thetaA) and B = exp(thetaB); dZ with
% respect to z, for the covariances (FullCov = 1). Rayleigh and Exponential do not use B.
dA = zeros(size(z)); dB = dA; dZ = dA;
for k = 1:numel(Dist)
    x = b(k,:); u = normcdf(z(k,:)); pdf = normpdf(z(k,:));
    A = exp(thetaA(k)); B = exp(thetaB(k));
    switch Dist(k)
        case 4 % Weibull, A*w^(1/B)
            w = -log(1-u);
            dA(k,:) = x; dB(k,:) = -x.*log(w)/B; dZ(k,:) = x./(B*w).*pdf./(1-u);
        case 9 % Uni-Log, A^(1-u)*B^u
            dA(k,:) = x.*(1-u); dB(k,:) = x.*u; dZ(k,:) = x*(thetaB(k)-thetaA(k)).*pdf;
        case 10 % Pareto, A*(1-u)^(-1/B)
            dA(k,:) = x; dB(k,:) = x.*log(1-u)/B; dZ(k,:) = x/B.*pdf./(1-u);
        case 11 % Lomax, B*((1-u)^(-1/A)-1)
            dA(k,:) = (x+B).*log(1-u)/A; dB(k,:) = x; dZ(k,:) = (x+B)/A.*pdf./(1-u);
        case 12 % Logistic, A+B*log(u/(1-u))
            dA(k,:) = A; dB(k,:) = x-A; dZ(k,:) = B*pdf./(u.*(1-u));
        case 13 % Log-Logistic, A*(u/(1-u))^(1/B)
            dA(k,:) = x; dB(k,:) = -x.*log(u./(1-u))/B; dZ(k,:) = x/B.*pdf./(u.*(1-u));
        case 14 % Gumbel, A-B*log(-log(u))
            dA(k,:) = A; dB(k,:) = x-A; dZ(k,:) = -B*pdf./(u.*log(u));
        case 15 % Cauchy, A+B*tan(pi*(u-1/2))
            dA(k,:) = A; dB(k,:) = x-A; dZ(k,:) = pi*B*(1+((x-A)/B).^2).*pdf;
        case 16 % Rayleigh, A*sqrt(-2*log(1-u))
            dA(k,:) = x; dZ(k,:) = A^2./x.*pdf./(1-u);
        case 17 % Exponential, -log(1-u)/A
            dA(k,:) = -x; dZ(k,:) = pdf./(1-u)/A;
    end
end
end

function sumZ = mxl_task_gradient(Z,U_prob,Yy,NAltMissInd,NRep)
K = size(Z,2);
NCTMiss = length(NAltMissInd);
taskInd = repelem((1:NCTMiss)',NAltMissInd(:));
Z_hat = zeros(NCTMiss,K,NRep);
for t = 1:NCTMiss
    rows = taskInd == t;
    Z_hat(t,:,:) = sum(U_prob(rows,:,:).*Z(rows,:,:),1);
end
Z_chosen = Z(Yy,:,:);
sumZ = reshape(sum(Z_chosen - Z_hat,1),[K,NRep]);
end

function [f,g] = LL_mxl_mct_wtp_normal(YY,XXa,XXm,err,EstimOpt,b0a,b0m,VC)
NAlt = EstimOpt.NAlt;
NCT = EstimOpt.NCT;
NP = EstimOpt.NP;
NRep = EstimOpt.NRep;
NVarA = EstimOpt.NVarA;
NVarM = EstimOpt.NVarM;
WTP_space = EstimOpt.WTP_space;
WTP_matrix = EstimOpt.WTP_matrix;
RealMin = EstimOpt.RealMin;

R = NAlt*NCT;
Err = reshape(err,[NVarA,NRep,NP]);
Xm = reshape(XXm,[NVarM,R,NP]);
g = zeros(NP,2*NVarA + NVarA*NVarM);
p0 = zeros(NP,1);

for n = 1:NP
    XXa_n = XXa(:,:,n);
    YY_n = YY(:,n);
    Xm_n = Xm(:,:,n)';

    braw = reshape(b0a + VC*Err(:,:,n),[1,NVarA,NRep]) + reshape((b0m*Xm(:,:,n))',[R,NVarA,1]);
    bwtp = braw;
    bwtp(:,1:NVarA-WTP_space,:) = bwtp(:,1:NVarA-WTP_space,:).*braw(:,WTP_matrix,:);
    Uall = reshape(sum(XXa_n.*bwtp,2),[R,NRep]);

    Xalpha = XXa_n(:,1:NVarA-WTP_space).*braw(:,WTP_matrix,:);
    pX = zeros(R,WTP_space,NRep);
    for c = 1:WTP_space
        costInd = NVarA - WTP_space + c;
        pX(:,c,:) = XXa_n(:,costInd) + sum(XXa_n(:,WTP_matrix == costInd).*braw(:,WTP_matrix == costInd,:),2);
    end

    U_prod = ones(1,NRep);
    sumF = zeros(NVarA,NRep);
    sumFm = zeros(NVarA,NVarM,NRep);

    for t = 1:NCT
        rows = (t-1)*NAlt + (1:NAlt);
        avail = isfinite(YY_n(rows)) & all(isfinite(XXa_n(rows,:)),2);
        chosen = YY_n(rows) == 1 & avail;
        if sum(chosen) ~= 1 || sum(avail) < 2
            continue
        end
        chosenPos = find(chosen(avail),1);

        U = Uall(rows(avail),:);
        U = exp(U - max(U,[],1));
        U_prob = U./sum(U,1);
        U_prod = U_prod.*U_prob(chosenPos,:);

        nAvail = sum(avail);
        prob = reshape(U_prob,[nAvail,1,NRep]);
        Xalpha_t = Xalpha(rows(avail),:,:);
        F1 = Xalpha_t(chosenPos,:,:) - sum(prob.*Xalpha_t,1);
        sumF(1:NVarA-WTP_space,:) = sumF(1:NVarA-WTP_space,:) + reshape(F1,[NVarA-WTP_space,NRep]);

        pX_t = pX(rows(avail),:,:);
        F2 = pX_t(chosenPos,:,:) - sum(prob.*pX_t,1);
        sumF(NVarA-WTP_space+1:end,:) = sumF(NVarA-WTP_space+1:end,:) + reshape(F2,[WTP_space,NRep]);

        Xm_t = Xm_n(rows(avail),:);
        for m = 1:NVarM
            xm = reshape(Xm_t(:,m),[nAvail,1,1]);
            F1m = Xalpha_t(chosenPos,:,:).*xm(chosenPos) - sum(prob.*Xalpha_t.*xm,1);
            F2m = pX_t(chosenPos,:,:).*xm(chosenPos) - sum(prob.*pX_t.*xm,1);
            sumFm(1:NVarA-WTP_space,m,:) = sumFm(1:NVarA-WTP_space,m,:) + reshape(F1m,[NVarA-WTP_space,1,NRep]);
            sumFm(NVarA-WTP_space+1:end,m,:) = sumFm(NVarA-WTP_space+1:end,m,:) + reshape(F2m,[WTP_space,1,NRep]);
        end
    end

    p0(n) = mean(U_prod,2);
    if RealMin == 1
        p0(n) = max(p0(n),realmin);
    end
    gmean = -mean(sumF.*U_prod,2)./p0(n);
    gsd = -mean((sumF.*Err(:,:,n)).*U_prod,2)./p0(n);
    gm = -mean(reshape(sumFm,[NVarA*NVarM,NRep]).*U_prod,2)./p0(n);
    g(n,:) = [gmean;gsd;gm]';
end

f = -log(p0);
end

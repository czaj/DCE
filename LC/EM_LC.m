function [Bhat, EMinfo] = EM_LC(Y,Xa,Xc,Xs, MissingInd, EstimOpt,OptimOpt,B)
% EM_LC  EM algorithm for the latent-class logit.
%
%   Bhat            = EM_LC(...)
%   [Bhat, EMinfo]  = EM_LC(...) also returns a diagnostics struct with the
%                     number of EM iterations run, the log-likelihood trace,
%                     the final parameter and likelihood changes, elapsed
%                     seconds, and whether the tolerances were met before the
%                     iteration cap (EstimOpt.EMMaxIter, default 1000).

global B_backup;

EMtic = tic;

NP = EstimOpt.NP;
NAlt = EstimOpt.NAlt;
NCT = EstimOpt.NCT;
NClass = EstimOpt.NClass;
NVarA = EstimOpt.NVarA;
% NVarC = EstimOpt.NVarC;
NVarS = EstimOpt.NVarS;
% WTP_space = EstimOpt.WTP_space;
% WTP_matrix = EstimOpt.WTP_matrix;

YY = reshape(Y,[NAlt,NCT*NP]);
YY = YY(:,(1:size(YY,2))'*ones(1,NClass)); %NAlt x NCT*NP*NClass
YY(isnan(YY)) = 0;
Xm = zeros(size(Y,1),0);
EstimOpt.NVarM = 0;
EstimOpt.NVarNLT = 0;
EstimOpt.SCEXP = 1;
EstimOpt.ExpB = [];
OptimOpt.Display = 'off';
OptimOpt.OutputFcn = [];

b_diff = 1;
LL_diff = 1; 
TolFun = OptimOpt.TolFun;
TolX = OptimOpt.TolX;
if ~isfield(EstimOpt,'EMMaxIter') || isempty(EstimOpt.EMMaxIter), EstimOpt.EMMaxIter = 1000; end


Bclass = reshape(B(1:NClass*NVarA),[NVarA,NClass]);
Bs = reshape(B(NClass*NVarA+1:NClass*(NVarA+NVarS)),[NVarS,NClass]);
Bmnl = [Bclass; Bs];
Theta = B(NClass*(NVarA+NVarS)+1:end);

% parameters held at their starting values (EstimOpt.BActive): every sub-model gets its own part of the vector
BActive_mnl = [reshape(EstimOpt.BActive(1:NClass*NVarA),[NVarA,NClass]);reshape(EstimOpt.BActive(NClass*NVarA+1:NClass*(NVarA+NVarS)),[NVarS,NClass])];
EstimOpt_mnl = EstimOpt;
EstimOpt_fmnl = EstimOpt;
EstimOpt_fmnl.BActive = EstimOpt.BActive(NClass*(NVarA+NVarS)+1:end);
Held_mnl = BActive_mnl == 0; % the masked gradient alone does not hold them with trust-region and the built-in Hessian (as in LC)
Held_fmnl = EstimOpt_fmnl.BActive(:) == 0;

LL = LL_lc(YY,Xa,Xc,Xs,MissingInd,EstimOpt,B);
LL = -sum(LL);
LLtrace = NaN(EstimOpt.EMMaxIter+1,1);
LLtrace(1) = LL;
LLdecreased = false;
iter = 1;
while ((b_diff > TolX) || (LL_diff > TolFun)) && iter <= EstimOpt.EMMaxIter
    
    % Calculating posterior probability
    Eta = BayesProbs(YY,Xa,Xc, Xs, MissingInd,EstimOpt,B); % NP x NClass

    % Estimating MNLs for Betas
    Bmnl_new = zeros(NVarA + NVarS,NClass);
    Eta_mnl = reshape(permute(Eta(:,:, ones(1, NCT)), [3, 1 ,2]), [NCT*NP, NClass]);
    for i = 1:NClass
        EstimOpt_mnl.BActive = BActive_mnl(:,i)';
        LLfun = @(Beta) LL_mnl_MATlike(Y,Xa,Xm,Xs,Eta_mnl(:,i),EstimOpt_mnl,OptimOpt,Beta.*~Held_mnl(:,i) + Bmnl(:,i).*Held_mnl(:,i));
        [bi] = fminunc(LLfun,Bmnl(:,i),OptimOpt);
        Bmnl_new(:,i) = bi;
    end
    % Estimating FMNLs for Thetas
    LLfun = @(Beta) LL_fmnl_MATlike(Eta, Xc, EstimOpt_fmnl, OptimOpt, Beta.*~Held_fmnl + Theta.*Held_fmnl);
    Theta_new = fminunc(LLfun,Theta,OptimOpt);
    
    % Updating coefficients and Calculating LL
    b_diff = sum(sum(abs(Bmnl_new - Bmnl),1),2) + sum(abs(Theta_new -Theta),1);
    Bmnl = Bmnl_new;
    Theta = Theta_new;

    Bclass = Bmnl(1:NVarA,:);
    Bs = Bmnl(NVarA+1:end,:);
    B = [Bclass(:); Bs(:); Theta(:)];
    B_backup = B;
    LLnew = LL_lc(YY,Xa,Xc,Xs,MissingInd,EstimOpt,B);
    LLnew = -sum(LLnew);
    LL_diff = abs(LLnew - LL);
    if LLnew < LL - 1e-8
        LLdecreased = true;
        warning('EM_LC:LLdecreased', 'log-likelihood decreased at iteration %d (%.6g -> %.6g)', iter, LL, LLnew);
    end
    LL = LLnew;
    LLtrace(iter+1) = LL;

    if ~isfield(EstimOpt,'Display') || EstimOpt.Display ~= 0
        disp(num2str([iter, b_diff, LL_diff, LL],'Iteration: %1.0f | Parameters change: %1.2f | LL change: %1.2f | LL: %1.3f '))
    end
    iter = iter+1;
end
if ~isfield(EstimOpt,'Display') || EstimOpt.Display ~= 0
    disp(' ')
end
Bclass = Bmnl(1:NVarA,:);
Bs = Bmnl(NVarA+1:end,:);
Bhat = [Bclass(:); Bs(:); Theta(:)];

if nargout > 1
    EMinfo = struct( ...
        'iterations',   iter-1, ...
        'maxIter',      EstimOpt.EMMaxIter, ...
        'hitMaxIter',   iter > EstimOpt.EMMaxIter, ...   % the loop runs while iter <= EMMaxIter
        'converged',    (b_diff <= TolX) && (LL_diff <= TolFun), ...
        'LL',           LL, ...
        'LLtrace',      LLtrace(1:iter), ...
        'bDiff',        b_diff, ...
        'LLdiff',       LL_diff, ...
        'LLdecreased',  LLdecreased, ...
        'seconds',      toc(EMtic));
end

end

function LL = LL_fmnl(Eta, Xc, EstimOpt, B)

    NClass = EstimOpt.NClass;
%     NVarA = EstimOpt.NVarA;
    NVarC = EstimOpt.NVarC;
%     NVarS = EstimOpt.NVarS;

    PClass = Xc*reshape([B;zeros(NVarC,1)],[NVarC,NClass]);
    PClass = exp(PClass - max(PClass,[],2));
    PClass = PClass./sum(PClass,2); % NP x NClass
    LL = sum(log(max(PClass,realmin)).*Eta,2);
end

function [f,g,h] = LL_fmnl_MATlike(Eta, Xc, EstimOpt, OptimOpt, b0)
    
    LLfun = @(B) LL_fmnl(Eta, Xc, EstimOpt, B);
    if isequal(OptimOpt.GradObj,'on')
        LL = LLfun(b0);
        if isequal(OptimOpt.Hessian,'user-supplied') == 1
            j = -numdiff(LLfun,LL,b0,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
            g = sum(j,1)';
            h = j'*j;
        else
            j = -numdiff(LLfun,LL,b0,isequal(OptimOpt.FinDiffType,'central'),EstimOpt.BActive);
            g = sum(j,1)';
        end
        f = -sum(LL);
    else
        EstimOpt.NumGrad = 1;
        LL = LLfun(b0);
        f = -sum(LL);   
    end
end

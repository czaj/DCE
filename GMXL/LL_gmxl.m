function [f,g] = LL_gmxl(YY,XXa,XXm,XXs,XXt,err,EstimOpt,b0)

% save tmp_LL_gmxl
% return

NAlt = EstimOpt.NAlt;
NCT = EstimOpt.NCT;
NP = EstimOpt.NP;
NRep = EstimOpt.NRep;
NVarA = EstimOpt.NVarA;
NVarM = EstimOpt.NVarM;
NVarS = EstimOpt.NVarS;
NVarT = EstimOpt.NVarT;
Dist = EstimOpt.Dist;
DistS = EstimOpt.DistS;
% WTP_space = EstimOpt.WTP_space;
% WTP_matrix = EstimOpt.WTP_matrix;
NCTMiss = EstimOpt.NCTMiss;
NAltMiss = EstimOpt.NAltMiss;
FullCov = EstimOpt.FullCov;
Gamma0 = EstimOpt.Gamma0;
indx3 = EstimOpt.indx3;
if FullCov == 1 && nargout > 1
    indx1 = EstimOpt.indx1;
    indx2 = EstimOpt.indx2;
else
    indx1 = [];
    indx2 = [];
end
RealMin = EstimOpt.RealMin;

b0a = b0(1:NVarA);

if FullCov == 0
    b0v = (b0(NVarA+1:NVarA*2));
    VC = diag(b0v);
    b0m = b0(NVarA*2+1:NVarA*(NVarM+2));
    b0m = reshape(b0m,[NVarA,NVarM]);
    b0s = b0(NVarA*(NVarM+2)+1:NVarA*(NVarM+2)+NVarS);
    b0t = b0(NVarA*(NVarM+2)+NVarS+1:NVarA*(NVarM+2)+NVarS+NVarT);
    tau = exp((b0(NVarA*(NVarM+2)+NVarS+NVarT+1)));
    if Gamma0 == 0 || Gamma0 == 1
        gamma = Gamma0;
    else
        gamma = exp(b0(NVarA*(NVarM+2)+NVarS+NVarT+2))./(1 + exp(b0(NVarA*(NVarM+2)+NVarS+NVarT+2)));
    end
else
    b0v = b0(NVarA+1:NVarA+sum(1:NVarA));
    VC = tril(ones(NVarA));
    VC(VC == 1) = b0v;
    b0m = b0(NVarA*(NVarA/2+1.5)+1:NVarA*(NVarA/2+1.5+NVarM));
    b0m = reshape(b0m,[NVarA,NVarM]);
    b0s = b0(NVarA*(NVarA/2+1.5+NVarM)+1:NVarA*(NVarA/2+1.5+NVarM)+NVarS);
    b0t = b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+1:NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarT);
    tau = exp(b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarT+1));
    if Gamma0 == 0 || Gamma0 == 1
        gamma = Gamma0;
    else
        gamma = exp(b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarT+2))./(1 + exp(b0(NVarA*(NVarA/2+1.5+NVarM)+NVarS+NVarT+2)));
    end
end
b0n = b0a + b0m*XXm;
b0n = reshape(b0n((1:size(b0n,1))'*ones(1,NRep),(1:size(b0n,2))'),[NVarA,NRep*NP]);
% The scale sigma has a mean of 1 over the respondents, for each draw number. In a Halton sequence (Draws 3 and 4) the
% respondents take consecutive blocks, and when NRep is divisible by the prime number of this dimension, their draws with the
% same number are nearly equal: the mean would divide the heterogeneity of the scale out. With these draws it is the mean over
% all respondents and draws, as in HMNL, HMXL, HLC and MIMIC.
pooled = isfield(EstimOpt,'Draws') && any(EstimOpt.Draws == [3 4]);
if size(XXt,2) == 0
    if DistS == 1
        errx = reshape(err(end,:),[NRep,NP])'; % NP x NRep
        sigma_bar = -log(scale_mean(exp(tau*errx),pooled)); %1 x NRep, or 1 x 1
        sigma = exp(sigma_bar+tau*errx); % NP x NRep
    elseif DistS == 5
        shape_n = 1./tau;
        errx = reshape(err(end,:),[NRep,NP])';
        sigma_bar = mean(errx.^shape_n,1); %1 x NRep
        sigma = (errx.^shape_n)./sigma_bar;
    end
else
    if DistS == 1
        cov_tau = exp(XXt*b0t);  % NP x 1
        errx = reshape(err(end,:),[NRep,NP])';
        sigma_bar = -log(scale_mean(exp(tau*cov_tau.*errx),pooled)); % 1 x NRep, or 1 x 1
        sigma = exp(sigma_bar+tau*cov_tau.*errx);
    elseif DistS == 5
        shape_n = 1./(tau*exp(XXt*b0t));  % NP x 1
        errx = reshape(err(end,:),[NRep,NP])';
        sigma_bar = mean(errx.^shape_n,1); % 1 x NRep
        sigma = (errx.^shape_n)./sigma_bar; % NP x NRep
    end
end

sigma = reshape(sigma',[1,NRep*NP]);
base = zeros(NVarA,0); % coefficients before exp, kept only if exp overflows in some draws
scaleDraw = zeros(1,0);

if sum(Dist > 0) == 0  % Normal
    if Gamma0 == 0
        b_mtx = sigma.*(b0n + VC*err(1:end-1,:));  % NVarA x NRep*NP
    elseif Gamma0 == 1
        b_mtx = sigma.*b0n + VC*err(1:end-1,:);
    else
        b_mtx = sigma.*(b0n + (1-gamma)*VC*err(1:end-1,:)) + gamma*VC*err(1:end-1,:);
    end
    if nargout == 2
        b_mtx_grad = zeros(NVarA,0,NP);
    end
elseif sum(Dist == 1) > 0  % Log - normal
    if Gamma0 == 0
        b_mtx  = b0n + VC*err(1:end-1,:);
        [base,scaleDraw] = keep_base(b_mtx,sigma,Dist);
        b_mtx(Dist == 1,:) = exp(b_mtx(Dist == 1,:));
        if any(Dist == 2)
            b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
        end
        if nargout == 2
            b_mtx_grad = reshape(b_mtx,[NVarA,NRep,NP]);
        else
            b_mtx_grad = zeros(NVarA,0,NP);
        end
        b_mtx = sigma.*b_mtx;  % NVarA x NRep*NP
    else % type I or gamma estimated
        % Gamma says how much of the residual heterogeneity that is ADDED to a coefficient is scaled. In a log-normal
        % coefficient, exp(b0n)*exp(VC*err), it is a factor, so that it is the same whether exp(b0n) or all of it is
        % multiplied by the scale: sigma*exp(b0n+VC*err) for every gamma, as with Gamma0 = 0.
        residual = VC*err(1:end-1,:);
        b_mtx_grad = b0n + (1 - gamma)*residual; % what the scale multiplies
        b_mtx = sigma.*b_mtx_grad + gamma*residual;
        b_mtx_grad(Dist == 1,:) = b0n(Dist == 1,:) + residual(Dist == 1,:);
        b_mtx(Dist == 1,:) = b_mtx_grad(Dist == 1,:) + log(sigma);
        [base,scaleDraw] = keep_base(b_mtx,ones(size(sigma)),Dist);
        b_mtx(Dist == 1,:) = exp(b_mtx(Dist == 1,:));
        if any(Dist == 2)
            b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
        end
        if nargout == 2
            b_mtx_grad(Dist == 1,:) = exp(b_mtx_grad(Dist == 1,:));
            b_mtx_grad = reshape(b_mtx_grad,[NVarA,NRep,NP]);
        else
            b_mtx_grad = zeros(NVarA,0,NP);
        end
    end
elseif sum(Dist == 2) > 0  % Spike
    if Gamma0 == 0
        b_mtx  = b0n + VC*err(1:end-1,:);
        b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
        b_mtx = sigma.*b_mtx;  % NVarA x NRep*NP
    elseif Gamma0 == 1
        b_mtx = sigma.*b0n + VC*err(1:end-1,:);
        b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
    else
        b_mtx = sigma.*(b0n + (1 - gamma)*VC*err(1:end-1,:)) + gamma*VC*err(1:end-1,:);
        b_mtx(Dist == 2,:) = max(b_mtx(Dist == 2,:),0);
    end
    if nargout == 2
        b_mtx_grad = zeros(NVarA,0,NP);
    end
elseif sum(Dist == 5) > 0
    if sum(sum(VC.*(1-eye(size(b0n,1))) ~= 0)) ~= 0
        error('Weibull distribution can only be used with non-correlated parameters');
    end
    if gamma ~= 0
        error('Weibull distributed attribute parameters possible only with G-MNL Type II');
    else
        b_mtx = zeros(NVarA,NP*NRep);
        err2 = err(1:end-1,:);
        b_mtx(Dist <= 0,:) = b0n(Dist <= 0,:) + VC(Dist <= 0,Dist <= 0)*err2(Dist <= 0,:); % normal and constant (no draws) parameters
        Wexp = (1./diag(VC(Dist == 5,Dist == 5)));
        b_mtx(Dist == 5,:) = b0n(Dist == 5,:).*err2(Dist == 5,:).^Wexp;
        b_mtx = b_mtx.*sigma;
    end
    if nargout == 2
        b_mtx_grad = zeros(NVarA,0,NP);
    end
end

% if WTP_space > 0 % this is wrong
%     b_mtx(1:end-WTP_space,:) = b_mtx(1:end-WTP_space,:).*b_mtx(WTP_matrix,:);
% end

cs = reshape(exp(XXs*b0s),[NAlt*NCT,1,NP]);
XXa = XXa.*cs;

b_mtx = reshape(b_mtx,[NVarA,NRep,NP]);
base = reshape(base,NVarA,[],NP);
scaleDraw = reshape(scaleDraw,1,[],NP);

p0 = zeros(NP,1);

if nargout == 1 % function value only
    if any(isnan(XXa(:))) == 0 % faster version for complete dataset
        YYy = YY == 1;
        parfor n = 1:NP
            U = reshape(XXa(:,:,n)*b_mtx(:,:,n),[NAlt,NCT,NRep]);
            U = exp(U - max(U)); % rescale utility to avoid exploding
            U_sum = reshape(sum(U,1),[NCT,NRep]);
            YYy_n = YYy(:,n);
            U_selected = reshape(U(YYy_n(:,ones(NRep,1))),[NCT,NRep]);
            U_prod = panel_limit(prod(U_selected./U_sum,1),YY(:,n),XXa(:,:,n),base(:,:,n),scaleDraw(:,:,n),EstimOpt);
            p0(n) = mean(U_prod,2);
        end
    else  % missing choice tasks or alternatives
        [rows,absent,NAltMiss] = answered_rows(YY,NAltMiss,NAlt,NCT);
        parfor n = 1:NP
            YnanInd = rows(:,n);
            absent_n = absent(:,n);
            XXa_n = XXa(:,:,n);
            XXa_n(absent_n,:) = 0;
            U = reshape(XXa_n(YnanInd,:,:)*b_mtx(:,:,n),[NAltMiss(n),NCTMiss(n),NRep]);
            if any(absent_n)
                U(repmat(reshape(absent_n(YnanInd),[NAltMiss(n),NCTMiss(n)]),[1,1,NRep])) = -Inf; % no probability
            end
            U = exp(U - max(U));
            U_sum = reshape(sum(U,1),[NCTMiss(n),NRep]);
            YYy_n = YY(:,n) == 1;
            U_selected = reshape(U(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]);
            U_prod = panel_limit(prod(U_selected./U_sum,1),YY(:,n),XXa_n,base(:,:,n),scaleDraw(:,:,n),EstimOpt);
            p0(n) = mean(U_prod,2);
        end
    end
else
    if NVarS > 0
        Xs_sliced = reshape(XXs,[NAlt*NCT,NP,NVarS]);
        XsVaries = any(Xs_sliced ~= Xs_sliced(1,:,:),'all'); % covariates of scale differ between the rows of a respondent
    else
        Xs_sliced = reshape(XXs,[NAlt*NCT,NP,0]);
        XsVaries = false;
    end
    if FullCov == 0
        g = zeros(NP,2*NVarA+NVarS+NVarT+1+(Gamma0 ~= 0 && Gamma0 ~= 1));
    else
        g = zeros(NP,2*NVarA+NVarA*(NVarA-1)/2+NVarS+NVarT+1+(Gamma0 ~= 0 && Gamma0 ~= 1));
    end
    VC2 = reshape(err(1:end-1,:),[NVarA,NRep,NP]);
    Eta = reshape(VC*err(1:end-1,:),[NVarA,NRep,NP]);
    b0n = reshape(b0n,[NVarA,NRep,NP]);
    sigma = reshape(sigma,[1,NRep,NP]);
    if NVarT == 0
        mSig = -scale_mean(exp(tau*errx).*(tau*errx),pooled)./scale_mean(exp(tau*errx),pooled); %1 x NRep, or 1 x 1
        cov_tau = zeros(NP,NRep,0);
        mSigCov = zeros(NVarT,NRep,0);
    else
        mSig = -scale_mean(exp(tau*errx.*cov_tau).*(tau*errx.*cov_tau),pooled)./scale_mean(exp(tau*errx.*cov_tau),pooled); %1 x NRep, or 1 x 1
        mSigTmp = reshape(exp(tau*errx.*cov_tau).*(tau*errx.*cov_tau),[1,NP,NRep]);
        mSigTmp = mSigTmp.*XXt'; % NVarT x NP x NRep
        mSigCov = -reshape(mean(mSigTmp,2),[NVarT,NRep]);
        if pooled
            mSigCov = mean(mSigCov,2);
        end
        mSigTmp = scale_mean(exp(tau*errx.*cov_tau),pooled);
        mSigCov = mSigCov./mSigTmp; % NVarT x NRep, or NVarT x 1
    end
    if any(isnan(XXa(:))) == 0  % faster version for complete dataset
        YYy = (YY == 1);
        parfor n = 1:NP
            b_mtx_n = b_mtx(:,:,n);
            XXa_n = XXa(:,:,n);
            U = reshape(XXa_n*b_mtx_n,[NAlt,NCT,NRep]);  % NAlt x NCT x NRep
            U = exp(U - max(U));  % rescale utility to avoid exploding
            U_prob = U./sum(U,1); % NAlt x NCT x NRep
            YYy_n = YYy(:,n);
            U_prod = prod(reshape(U_prob(YYy_n(:,ones(NRep,1))),[NCT,NRep]),1);  % 1 x NRep
            U_prod = panel_limit(U_prod,YY(:,n),XXa_n,base(:,:,n),scaleDraw(:,:,n),EstimOpt);
            p0(n) = mean(U_prod);

            % Calculations for gradient
            U_prob = reshape(U_prob,[NAlt*NCT,1,NRep]);  % NAlt*NCT x NVarA x NRep
            X_hat = sum(reshape(U_prob.*XXa_n,[NAlt,NCT,NVarA,NRep]),1);
            if NCT ~= 1
                F = XXa_n(YYy_n,:) - reshape(X_hat,[NCT,NVarA,NRep]);  %NCT x NVarA x NRep
                sumFsqueezed = reshape(sum(F,1),[NVarA,NRep]);  %NVarA x NRep
            else
                sumFsqueezed = XXa_n(YYy_n,:)' - reshape(X_hat,[NVarA,NRep]); %NVarA x NRep
            end
            b_mtx_grad_n = b_mtx_grad(:,:,n);
            if sum(Dist == 1) > 0
                sumFsqueezed2 = sumFsqueezed;
                sumFsqueezed(Dist == 1,:) = sumFsqueezed(Dist == 1, :).*b_mtx_grad_n(Dist == 1,:);
            else
                sumFsqueezed2 = sumFsqueezed;
            end
            sigma_n = sigma(:,:,n);
            errx_n = errx(n,:);
            mSig_n = mSig;
            if sum(Dist == 1) > 0
                DerTau = b_mtx_grad_n;
            else
                DerTau = b0n(:,:,n) + (1 - gamma)*Eta(:,:,n);
            end
            DerTau = DerTau.*sigma_n;
            if NVarT == 0
                DerTau = (tau*errx_n + mSig_n).*DerTau;
            else
                TauTmp = tau*errx_n.*cov_tau(n,:); %1 x Nrep
                DerCovTau = (TauTmp.*XXt(n,:)') + mSigCov;
                DerCovTau = reshape(DerCovTau,[1,NVarT,NRep]).*reshape(DerTau,[NVarA,1,NRep]); %  NVarA x NVarT x NRep
                DerCovTau = reshape(DerCovTau,[NVarA*NVarT,NRep]);
                DerTau = (TauTmp + mSig_n).*DerTau;
            end
            if Gamma0 ~= 0 && Gamma0 ~= 1% gradient for gamma
                DerGam = gamma*(1-gamma)*Eta(:,:,n).*(1-sigma_n);
                DerGam(Dist == 1,:) = 0; % gamma does not enter a log-normal coefficient
            end

            if NVarS >0
                if XsVaries % row by row: the derivative of the utility of a row is the utility times its Xs
                    FScale = reshape(Xs_sliced(:,n,:),[NAlt*NCT,NVarS])'*((YYy_n - reshape(U_prob,[NAlt*NCT,NRep])).*(XXa_n*b_mtx_n)); % NVarS x NRep
                else
                    FScale = sum(sumFsqueezed2.*b_mtx_n,1); % 1 x NRep
                    Xs_tmp = squeeze(Xs_sliced(1,n,:));
                    FScale = FScale.*Xs_tmp; % NVarS x NRep
                end
            end

            sumBeta = sumFsqueezed.*sigma_n;
            VC2tmp = (1 - gamma)*(VC2(:,:,n).*sigma_n) + gamma*VC2(:,:,n);
            sumFspread = sumFsqueezed;
            if gamma ~= 0 && sum(Dist == 1) > 0 % the spread of a log-normal coefficient: sigma instead of (1-gamma)*sigma+gamma
                sumFspread(Dist == 1,:) = sumFspread(Dist == 1,:).*(sigma_n./((1 - gamma)*sigma_n + gamma));
            end
            if FullCov == 0
                sumVC2tmp = sumFspread.*VC2tmp;  % NVarA x NRep
                gtmp = -mean(weighted([sumBeta;sumVC2tmp],U_prod),2)./p0(n);
            else % FullCov = 1
                sumVC2tmp = sumFspread(indx1,:).*VC2tmp(indx2,:);
                gtmp = -mean(weighted([sumBeta;sumVC2tmp],U_prod),2)./p0(n);
            end
            if NVarS > 0
                gtmp = [gtmp;-mean(weighted(FScale,U_prod),2)./p0(n)];
            end

            sumTau = sum(sumFsqueezed2.*DerTau,1); %1 x NRep
            if Gamma0 ~= 0 && Gamma0 ~= 1% gradient for gamma
                sumGam = sum(sumFsqueezed.*DerGam,1);
                gtmp2 = -mean(weighted([sumTau;sumGam],U_prod),2)./p0(n);
            else
                gtmp2 = -mean(weighted(sumTau,U_prod),2)./p0(n);
            end
            if NVarT > 0
                sumCovTau = sumFsqueezed2(indx3,:).*DerCovTau;
                sumCovTau = reshape(sum(reshape(sumCovTau,[NVarA,NVarT,NRep]),1),[NVarT,NRep]);
                gtmp2 = [-mean(weighted(sumCovTau,U_prod),2)./p0(n);gtmp2];
            end
            gtmp = [gtmp;gtmp2];
            g(n,:) = gtmp';
        end
    else
        YYy = (YY == 1);
        [rows,absent,NAltMiss] = answered_rows(YY,NAltMiss,NAlt,NCT);
        parfor n = 1:NP
            YnanInd = rows(:,n);
            absent_n = absent(:,n);
            b_mtx_n = b_mtx(:,:,n);
            XXa_n = XXa(:,:,n);
            XXa_n(absent_n,:) = 0;
            U = reshape(XXa_n(YnanInd,:)*b_mtx_n,[NAltMiss(n),NCTMiss(n),NRep]);  % NAlt x NCT x NRep
            if any(absent_n)
                U(repmat(reshape(absent_n(YnanInd),[NAltMiss(n),NCTMiss(n)]),[1,1,NRep])) = -Inf; % no probability
            end
            U = exp(U - max(U));  % rescale utility to avoid exploding
            U_prob = U./sum(U,1); % NAlt x NCT x NRep
            YYy_n = YYy(:,n);
            U_prod = prod(reshape(U_prob(YYy_n(YnanInd,ones(NRep,1))),[NCTMiss(n),NRep]),1);  % 1 x NRep
            U_prod = panel_limit(U_prod,YY(:,n),XXa_n,base(:,:,n),scaleDraw(:,:,n),EstimOpt);
            p0(n) = mean(U_prod);

            % Calculations for gradient
            U_prob = reshape(U_prob,[NAltMiss(n)*NCTMiss(n),1,NRep]);  % NAlt*NCT x NVarA x NRep
            X_hat = sum(reshape(U_prob.*XXa_n(YnanInd,:),[NAltMiss(n),NCTMiss(n),NVarA,NRep]),1);
            %             if NCTMiss(n) ~= 1
            F = XXa_n(YYy_n,:) - reshape(X_hat,[NCTMiss(n),NVarA,NRep]);  %NCT x NVarA x NRep
            sumFsqueezed = reshape(sum(F,1),[NVarA,NRep]);  %NVarA x NRep
            b_mtx_grad_n = b_mtx_grad(:,:,n);
            if sum(Dist == 1) > 0
                sumFsqueezed2 = sumFsqueezed;
                sumFsqueezed(Dist == 1, :) = sumFsqueezed(Dist == 1, :).*b_mtx_grad_n(Dist == 1,:);
            else
                sumFsqueezed2 = sumFsqueezed;
            end
            sigma_n = sigma(:,:,n);
            errx_n = errx(n,:);
            mSig_n = mSig;
            if sum(Dist == 1) > 0
                DerTau = b_mtx_grad_n;
            else
                DerTau = b0n(:,:,n) + (1-gamma)*Eta(:,:,n);
            end
            DerTau = DerTau.*sigma_n;
            if NVarT == 0
                DerTau = (tau*errx_n+mSig_n).*DerTau;
            else
                TauTmp =tau*errx_n.*cov_tau(n,:); %1 x Nrep
                DerCovTau = TauTmp.*XXt(n,:)' + mSigCov;
                DerCovTau = reshape(DerCovTau,[1,NVarT,NRep]).*reshape(DerTau,[NVarA,1,NRep]); %  NVarA x NVarT x NRep
                DerCovTau = reshape(DerCovTau,[NVarA*NVarT,NRep]);
                DerTau = (TauTmp + mSig_n).*DerTau;
            end
            if Gamma0 ~= 0 && Gamma0 ~= 1% gradient for gamma
                DerGam = gamma*(1 - gamma)*Eta(:,:,n).*(1 - sigma_n);
                DerGam(Dist == 1,:) = 0; % gamma does not enter a log-normal coefficient
            end

            if NVarS >0
                if XsVaries % row by row, over the rows that are not missing
                    Xs_n = reshape(Xs_sliced(YnanInd,n,:),[NAltMiss(n)*NCTMiss(n),NVarS]);
                    Xs_n(absent_n(YnanInd),:) = 0;
                    FScale = Xs_n'*((YYy_n(YnanInd) - reshape(U_prob,[NAltMiss(n)*NCTMiss(n),NRep])).*(XXa_n(YnanInd,:)*b_mtx_n)); % NVarS x NRep
                else
                    FScale = sum(sumFsqueezed2.*b_mtx_n,1); % 1 x NRep
                    Xs_tmp = squeeze(Xs_sliced(1,n,:));
                    FScale = FScale.*Xs_tmp; % NVarS x NRep
                end
            end

            sumBeta = sumFsqueezed.*sigma_n;
            VC2tmp = (1 - gamma)*(VC2(:,:,n).*sigma_n) + gamma*VC2(:,:,n);
            sumFspread = sumFsqueezed;
            if gamma ~= 0 && sum(Dist == 1) > 0 % the spread of a log-normal coefficient: sigma instead of (1-gamma)*sigma+gamma
                sumFspread(Dist == 1,:) = sumFspread(Dist == 1,:).*(sigma_n./((1 - gamma)*sigma_n + gamma));
            end
            if FullCov == 0
                sumVC2tmp = sumFspread.*VC2tmp;  % NVarA x NRep
                gtmp = -mean(weighted([sumBeta;sumVC2tmp],U_prod),2)./p0(n);
            else % FullCov = 1
                sumVC2tmp = sumFspread(indx1,:).*VC2tmp(indx2,:);
                gtmp = -mean(weighted([sumBeta;sumVC2tmp],U_prod),2)./p0(n);
            end
            if NVarS > 0
                gtmp = [gtmp;-mean(weighted(FScale,U_prod),2)./p0(n)];
            end

            sumTau = sum(sumFsqueezed2.*DerTau,1); %1 x NRep
            if Gamma0 ~= 0 && Gamma0 ~= 1% gradient for gamma
                sumGam = sum(sumFsqueezed.*DerGam,1);
                gtmp2 = -mean(weighted([sumTau;sumGam],U_prod),2)./p0(n);
            else
                gtmp2 = -mean(weighted(sumTau,U_prod),2)./p0(n);
            end
            if NVarT > 0
                sumCovTau = sumFsqueezed2(indx3,:).*DerCovTau;
                sumCovTau = reshape(sum(reshape(sumCovTau,[NVarA,NVarT,NRep]),1),[NVarT,NRep]);
                gtmp2 = [-mean(weighted(sumCovTau,U_prod),2)./p0(n);gtmp2];
            end
            gtmp = [gtmp;gtmp2];
            g(n,:) = gtmp';
        end
    end
    if NVarM > 0
        gm =  g(:,repmat(1:NVarA,[1,NVarM])).*(XXm(kron(1:NVarM,ones(1,NVarA)),:)');
        if EstimOpt.FullCov == 0
            g = [g(:,1:2*NVarA),gm,g(:,2*NVarA+1:end)];
        else
            g = [g(:,1:NVarA*(NVarA/2+1.5)),gm,g(:,NVarA*(NVarA/2+1.5)+1:end)];
        end
    end
end

if RealMin == 1
    f = -log(max(p0,realmin));
else
    f = -log(p0);
end
end

function [rows,absent,NAltMiss] = answered_rows(YY,NAltMiss,NAlt,NCT)
% Rows of each respondent that enter the likelihood: those that are not missing (NaN in
% YY). If the number of alternatives differs between the answered choice tasks of a
% respondent, all NAlt rows of these tasks are kept, the missing alternatives are marked
% in absent and get the utility -Inf, that is no probability.
rows = ~isnan(YY);
NAltCT = reshape(sum(reshape(rows,[NAlt,NCT,size(YY,2)]),1),[NCT,size(YY,2)]); % alternatives by choice task
uneven = any(NAltCT > 0 & NAltCT ~= max(NAltCT,[],1),1);
absent = repelem(NAltCT > 0 & uneven,NAlt,1) & ~rows;
rows = rows | absent;
NAltMiss(uneven) = NAlt;
end

function m = scale_mean(x,pooled)
% Mean over the respondents (rows) for each draw number, or over the respondents and the draws.
m = mean(x,1);
if pooled
    m = mean(m,2);
end
end

function [base,scaleDraw] = keep_base(b_mtx,sigma,Dist)
% Coefficients before exp and their scale, or empty if exp cannot overflow.
if any(b_mtx(Dist == 1,:) > 600,'all')
    base = b_mtx;
    base(Dist == 2,:) = max(base(Dist == 2,:),0);
    scaleDraw = sigma;
else
    base = zeros(size(b_mtx,1),0);
    scaleDraw = zeros(1,0);
end
end

function panel = panel_limit(panel,Y,X,base,scaleDraw,EstimOpt)
% Limits 0 and 1 of the panel probabilities in draws with an overflow, as in MXL.
if isempty(base) || ~anynan(panel), return; end
if exist('mxl_panel_limit','file') ~= 2
    addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'MXL'));
end
EstimOpt.WTP_space = 0;
EstimOpt.WTP_matrix = [];
panel = mxl_panel_limit(panel,Y,X,base,zeros(0,1),zeros(EstimOpt.NVarA,0),EstimOpt,scaleDraw);
end

function S = weighted(S,panel)
% Scores times the panel probability. At its limit, 0 or 1, the probability does
% not react to the parameters, also when the score itself overflows.
settled = panel == 0 | panel == 1;
S = S.*panel;
if any(settled)
    S(~isfinite(S) & settled) = 0;
end
end

function [f,g] = LL_mnl(y,Xa,Xm,Xs,EstimOpt,b0)

% save LL_mnl
% return

RealMin = EstimOpt.RealMin;
NVarA = EstimOpt.NVarA;
NVarM = EstimOpt.NVarM;
NVarS = EstimOpt.NVarS;
WTP_space = EstimOpt.WTP_space;
WTP_matrix = EstimOpt.WTP_matrix;
NP = EstimOpt.NP;
NAlt = EstimOpt.NAlt;
NCTMiss = EstimOpt.NCTMiss;
if isfield(EstimOpt,'XmIndx')
    XmIndx = EstimOpt.XmIndx;
end
if isfield(EstimOpt,'XmIndx2')
    XmIndx2 = EstimOpt.XmIndx2;
end
mCT = isfield(EstimOpt,'mCT') && EstimOpt.mCT ~= 0 && NVarM > 0;
NVarNLT = EstimOpt.NVarNLT;
if NVarNLT > 0
    NLTVariables = EstimOpt.NLTVariables;
    NLTType = EstimOpt.NLTType;
end
NumGrad = EstimOpt.NumGrad;
ExpB = EstimOpt.ExpB;

if ~isempty(ExpB)
    b0(ExpB) = exp(b0(ExpB));
end

B = b0(1:NVarA*(1+NVarM)+NVarS);

if NVarNLT > 0
    bt = b0(NVarA*(1+NVarM)+NVarS+1:end);
    IndTransNon0 = (abs(bt) > 1e-6)';
    Xt = Xa(:,NLTVariables);
    if NLTType == 1 % BC
%         % Xt(:,IndTransNon0) = -(Xt(:,IndTransNon0 == 1).^(bt(IndTransNon0 == 1,ones(size(Xa,1),1))') - 1)./bt(IndTransNon0 == 1,ones(size(Xa,1),1))';
%         Xt(:,IndTransNon0) = -(Xt(:,IndTransNon0 == 1).^(bt(IndTransNon0 == 1,:)') - 1)./bt(IndTransNon0 == 1,:)';
%         Xt(:,~IndTransNon0) = -log(Xt(:,IndTransNon0 == 0));
        if any(any(Xt(:,IndTransNon0 == 1) <= 0)) || any(any(Xt(:,IndTransNon0 == 0) <= 0))
            error('LL_mnl: Box-Cox/log transform requires strictly positive inputs.');
        end
        Xt(:,IndTransNon0) = (Xt(:,IndTransNon0 == 1).^(bt(IndTransNon0 == 1,:)') - 1)./bt(IndTransNon0 == 1,:)';
        Xt(:,~IndTransNon0) = log(Xt(:,IndTransNon0 == 0));
    elseif NLTType == 2 % YJ
        IndXtNon0 = (Xt >= 0);
        IndXtCase1 = IndXtNon0 & IndTransNon0; % X >= 0, lam ~= 0
        IndXtCase2 = IndXtNon0 & ~IndTransNon0; % X >= 0, lam = 0
        IndTransNon2 = (abs(bt - 2) > 1e-6)';
        IndXtCase3 = ~IndXtNon0 & IndTransNon2;  % X < 0, lam ~= 2
        IndXtCase4 = ~IndXtNon0 & ~IndTransNon2; % X < 0, lam = 2
        bt_tmp = bt(:,ones(size(Xa,1),1))';
        Xt(IndXtCase1) = ((Xt(IndXtCase1) + 1).^bt_tmp(IndXtCase1) - 1)./bt_tmp(IndXtCase1);
        Xt(IndXtCase2) = log(Xt(IndXtCase2) + 1);
        Xt(IndXtCase3) = -((-Xt(IndXtCase3) + 1).^(2 - bt_tmp(IndXtCase3)) - 1)./(2 - bt_tmp(IndXtCase3));
        Xt(IndXtCase4) = -log(-Xt(IndXtCase4) + 1);
    end
    if NumGrad == 0 %
        if NLTType == 1 % BC
            XXt = Xa(:,NLTVariables);
            %nie jestem pewien czy to jest dobrze
%             %XXt2(:, IndTransNon0 == 1) = -(XXt(:, IndTransNon0 == 1).^(bt(IndTransNon0 == 1,ones(size(Xa,1), 1))').*(bt(IndTransNon0 == 1,ones(size(Xa,1), 1))'.*log(XXt(:, IndTransNon0 == 1))-1)+1)./(bt(IndTransNon0 == 1,ones(size(Xa,1), 1)).^2)';
%             XXt(:,IndTransNon0 == 1) = -(XXt(:, IndTransNon0 == 1).^(bt(IndTransNon0 == 1,:)').*(bt(IndTransNon0 == 1,:)'.*log(XXt(:, IndTransNon0 == 1))-1)+1)./(bt(IndTransNon0 == 1,:).^2)';
%             XXt(:,IndTransNon0 == 0) = -0.5*log(XXt(:, IndTransNon0 == 0)).^2;            
            XXt(:,IndTransNon0 == 1) = (XXt(:, IndTransNon0 == 1).^(bt(IndTransNon0 == 1,:)').*(bt(IndTransNon0 == 1,:)'.*log(XXt(:, IndTransNon0 == 1))-1)+1)./(bt(IndTransNon0 == 1,:).^2)';
            XXt(:,IndTransNon0 == 0) = 0.5*log(XXt(:, IndTransNon0 == 0)).^2;
        elseif NLTType == 2 % YJ
            XXt = Xa(:, NLTVariables);
            XXt(IndXtCase1) = ((XXt(IndXtCase1)+1).^bt_tmp(IndXtCase1).*(bt_tmp(IndXtCase1).*log(XXt(IndXtCase1)+1)-1)+1)./(bt_tmp(IndXtCase1).^2);% X >= 0, lam ~= 0
            XXt(IndXtCase2) = 0.5*log(XXt(IndXtCase2)+1).^2;% X >= 0, lam == 0
            XXt(IndXtCase3) = -((-XXt(IndXtCase3)+1).^(2-bt_tmp(IndXtCase3)).*(1-(2-bt_tmp(IndXtCase3)).*log(-XXt(IndXtCase3)+1))-1)./((2-bt_tmp(IndXtCase3)).^2);% X < 0, lam ~= 2
            XXt(IndXtCase4) = 0.5*log(-XXt(IndXtCase4)+1).^2;% X < 0, lam == 2
        end
    end
    Xa(:, NLTVariables) = Xt;
end

if NVarM > 0 && (WTP_space > 0 || NVarNLT > 0)
    ba = B(1:NVarA);
    b0m = reshape(B(NVarA+1:NVarA*(1+NVarM)),[NVarA,NVarM]);
    %ba = ba(:,ones(NP,1)) + b0m*Xm'; % NVarA x NP
    ba = ba + b0m*Xm';
    % ba = ba + b0m*Xm(XmIndx2,:)';
end

N = nansum(y,1);

if WTP_space > 0
    if NVarM == 0
        B(1:NVarA-WTP_space,:) = B(1:NVarA-WTP_space,:).*B(WTP_matrix,:);
    else
        ba_grad = ba;
        ba(1:NVarA-WTP_space,:) = ba(1:NVarA-WTP_space,:).*ba(WTP_matrix,:);
    end
end

% computing utility levels
if NVarM > 0 && (WTP_space > 0 || NVarNLT > 0)
    if EstimOpt.mCT == 0
        betaX = zeros(size(Xa,1),1);
        for i = 1:NP
            NCTno = sum(NCTMiss(1:i-1));
            betaX(NCTno*NAlt+1:(NCTno+NCTMiss(i))*NAlt) = Xa(NCTno*NAlt+1:(NCTno+NCTMiss(i))*NAlt,:)*ba(:,i);
        end
    else
        betaX = sum(Xa.*ba',2);
    end
else
    betaX = Xa*B(1:NVarA,1); %clear XX b_mtx
end

if NVarNLT > 0 && NumGrad == 0
    % Derivative of utility: the derivative of the transformed attribute times its
    % coefficient in that row, with Xm and, in WTP space, multiplied by the cost.
    if NVarM == 0
        XXt = XXt.*B(NLTVariables)';
    elseif mCT
        XXt = XXt.*ba(NLTVariables,:)';
    else
        XXt = XXt.*ba(NLTVariables,XmIndx2)';
    end
end

if NVarS > 0
    if EstimOpt.SCEXP == 1
        cs = exp(Xs*B(NVarA*(1+NVarM)+1:NVarA*(1+NVarM)+NVarS));
    else
        cs = Xs*B(NVarA*(1+NVarM)+1:NVarA*(1+NVarM)+NVarS)+1;
    end
    if NVarNLT > 0 && NumGrad == 0
        XXt = XXt.*cs;
    end
    if nargout == 2
        % With the exponential scale and covariates that are the same for all alternatives of
        % a task the gradient follows from the one of the coefficients. Otherwise dScale, the
        % derivative of utility with respect to the parameters of Xs, is needed.
        directScale = NVarNLT > 0 || EstimOpt.SCEXP ~= 1 || ~sameInTask(Xs,y,NAlt) || ...
            (WTP_space > 0 && NVarM > 0 && mCT ~= 0 && ~sameInTask(Xm,y,NAlt));
        if directScale
            dScale = betaX.*Xs;
            if EstimOpt.SCEXP == 1
                dScale = dScale.*cs;
            end
        end
    end
    betaX = betaX.*cs;
end

% Computations of utility levels
v = reshape(betaX,[NAlt,N]);
maxv = max(v,[],1);

% Nominators of probabilities fractions
evdiff = exp(v - maxv); %clear v maxv

% Denominators of probabilities fractions
sum_evdiff = nansum(evdiff,1); %1 by N

% Probabilities for each alternative
P = evdiff./sum_evdiff; % NAlt x N

% Probabilities for chosen alternatives
probs = P(y == 1);

if RealMin == 1
    probs(probs < realmin) = realmin; % not max(), which would give an undefined probability (NaN) a value
    logprobs = log(probs);
else
    logprobs = log(probs);
    low = probs < realmin; % exp() underflows if the chosen alternative is far below the best one; the log-probability is finite
    if any(low)
        logLow = reshape(v(y == 1),[N,1]) - maxv' - log(sum_evdiff)';
        logprobs(low) = logLow(low);
    end
    % f = logprobs'.*EstimOpt.WT(1:end,:);
end

f = logprobs;


if nargout == 2 % function value + gradient
    IsNaN = any(isnan(Xa(:)));
    if NVarS > 0
        Xs = Xs(y == 1,:); % the first alternative may be missing
    end
    if WTP_space == 0
        if NVarS > 0
           Xa = Xa.*cs; 
        end
        XXa = reshape(Xa,[NAlt,N,NVarA]);
        if IsNaN == 0
            Xhat = reshape(sum(P.*XXa,1),[N,NVarA]); % N x NVarA
        else
            Xhat = reshape(nansum(P.*XXa,1),[N,NVarA]); % N x NVarA
        end
        g = Xa(y == 1,:) - Xhat;
        if NVarS > 0
            if directScale
                gScale = chosenMinusExpected(dScale,P,y);
            else
                gScale = g*B(1:NVarA,1);
                gScale = gScale.*Xs;
            end
            g = [g,gScale];
        end
        if NVarNLT > 0
            XXtt = reshape(XXt,[NAlt,N,NVarNLT]);
            if IsNaN == 0
                Xhatlam = reshape(sum(P.*XXtt,1),[N,NVarNLT]); % N x NVarNLT
            else
                Xhatlam = reshape(nansum(P.*XXtt,1),[N,NVarNLT]); % N x NVarNLT
            end
            g = [g,XXt(y == 1,:) - Xhatlam];
            if NVarM > 0
                if mCT
                    gm = chosenMinusExpected(Xa(:,repmat(1:NVarA,[1,NVarM])).*Xm(:,kron(1:NVarM,ones(1,NVarA))),P,y);
                else
                    gm = g(:,repmat(1:NVarA,[1,NVarM])).*(Xm(XmIndx,kron(1:NVarM,ones(1,NVarA))));
                end
                g = [g(:,1:NVarA),gm,g(:,NVarA+1:end)];
            end
        end               
    else
        if NVarS > 0
           Xa = Xa.*cs;
        end
        % non - cost variables
        if NVarM == 0
            %alphaX = Xa(:,1:(NVarA - WTP_space)).*(B(WTP_matrix,ones(NAlt*N,1))');
            alphaX = Xa(:,1:(NVarA - WTP_space)).*(B(WTP_matrix,:)');
        else
            if mCT
                alphaX = Xa(:,1:(NVarA - WTP_space)).*ba_grad(WTP_matrix,:)';
            else
                alphaX = Xa(:,1:(NVarA - WTP_space)).*ba_grad(WTP_matrix,XmIndx2)';
            end
        end
        alphaXX = reshape(alphaX,[NAlt,N,NVarA - WTP_space]);
        if IsNaN == 0
            %Xhat1 = squeeze(sum(P(:,:,ones(NVarA- WTP_space,1)).*alphaXX,1));
            Xhat1 = squeeze(sum(P.*alphaXX,1));
        else
            %Xhat1 = squeeze(nansum(P(:,:,ones(NVarA- WTP_space,1)).*alphaXX,1));
            Xhat1 = squeeze(nansum(P.*alphaXX,1));
        end
        if NVarA - WTP_space == 1
            Xhat1 = Xhat1';
        end
        g1 = alphaX(y == 1,:) - Xhat1;
        % cost variables
        if WTP_space == 1
            if NVarM == 0
                pX = Xa(:,NVarA) + Xa(:,1:NVarA-1)*b0(1:NVarA-1);
            elseif mCT
                pX = Xa(:,NVarA) + sum(Xa(:,1:NVarA-1).*ba_grad(1:NVarA-1,:)',2);
            else
                pX = Xa(:,NVarA) + sum(Xa(:,1:NVarA-1).*ba_grad(1:NVarA-1,XmIndx2)',2);
            end
            pXX = reshape(pX,[NAlt,N]);
            if IsNaN == 0
                Xhat2 = squeeze(sum(P.*pXX,1))'; % N x 1
            else
                Xhat2 = squeeze(nansum(P.*pXX,1))'; % N x 1
            end
            g2 = pX(y == 1,:) - Xhat2;
        else
            pX = zeros(NAlt*N,WTP_space);
            for i = 1:WTP_space
                if NVarM == 0
                    pX(:,i) = Xa(:,NVarA - WTP_space + i) + Xa(:,WTP_matrix == NVarA - WTP_space + i)*b0(WTP_matrix == NVarA - WTP_space + i,1); % with one non-monetary attribute b0(false) would be 0 x 0, not 0 x 1
                elseif mCT
                    pX(:,i) = Xa(:,NVarA - WTP_space + i) + sum(Xa(:, WTP_matrix == NVarA - WTP_space + i).*ba_grad(WTP_matrix == NVarA - WTP_space + i,:)',2);
                else
                    pX(:,i) = Xa(:,NVarA - WTP_space + i) + sum(Xa(:, WTP_matrix == NVarA - WTP_space + i).*ba_grad(WTP_matrix == NVarA - WTP_space + i,XmIndx2)',2);
                end
            end
            pXX = reshape(pX,[NAlt,N,WTP_space]);
            if IsNaN == 0
                %Xhat2 = squeeze(sum(P(:,:, ones(WTP_space,1)).*pXX,1)); % N x WTP_space
                Xhat2 = squeeze(sum(P.*pXX,1));
            else
                %Xhat2 = squeeze(nansum(P(:,:, ones(WTP_space,1)).*pXX,1)); % N x WTP_space
                Xhat2 = squeeze(nansum(P.*pXX,1)); % N x WTP_space
            end
            g2 = pX(y == 1,:) - Xhat2;
        end
        g = [g1,g2];
        if NVarS > 0
            if directScale
                gScale = chosenMinusExpected(dScale,P,y);
            else
                if NVarM == 0
                    gScale = g2*B(NVarA-WTP_space+1:NVarA,:);
                elseif mCT
                    gScale = sum(g2.*ba_grad(NVarA-WTP_space+1:end,y == 1)',2);
                else
                    gScale = sum(g2.*ba_grad(NVarA-WTP_space+1:end,XmIndx)',2);
                end
                gScale = gScale.*Xs;
            end
            g = [g,gScale];
        end
        if NVarNLT > 0
            XXtt = reshape(XXt,[NAlt,N,NVarNLT]);
            if IsNaN == 0
                %Xhatlam = squeeze(sum(P(:,:,ones(NVarNLT,1)).*XXtt,1)); % N x NVarNLT
                Xhatlam = squeeze(sum(P.*XXtt,1)); % N x NVarNLT
            else
                %Xhatlam = squeeze(nansum(P(:,:,ones(NVarNLT,1)).*XXtt,1)); % N x NVarNLT
                Xhatlam = squeeze(nansum(P.*XXtt,1)); % N x NVarNLT
            end
            if NVarNLT == 1
                Xhatlam = Xhatlam';
            end
            g = [g,XXt(y == 1,:) - Xhatlam];
        end
        if NVarM > 0
            if mCT
                Xg = [alphaX,pX];
                Xg = reshape(Xg,[NAlt,N,NVarA]);
                Xgm = zeros(N,NVarA*NVarM);
                for i = 1:NVarM
                    Zi = Xg.*reshape(Xm(:,i),[NAlt,N,1]);
                    if IsNaN == 0
                        Zhat = reshape(sum(P.*Zi,1),[N,NVarA]);
                    else
                        Zhat = reshape(nansum(P.*Zi,1),[N,NVarA]);
                    end
                    Zi = reshape(Zi,[NAlt*N,NVarA]);
                    Xgm(:,(i-1)*NVarA+1:i*NVarA) = Zi(y == 1,:) - Zhat;
                end
                gm = Xgm;
            else
                gm = g(:,repmat(1:NVarA,[1,NVarM])).*(Xm(XmIndx,kron(1:NVarM,ones(1,NVarA))));
            end
            g = [g(:,1:NVarA),gm,g(:,NVarA+1:end)];
        end
    end
end

function g = chosenMinusExpected(D,P,y)
% Derivatives of the log-probabilities of the choices (rows) from the derivatives of utility D, one row
% per alternative and one column per parameter. P: probabilities (alternatives x tasks).
D = D(:,:);
g = D(y == 1,:) - reshape(nansum(P.*reshape(D,[size(P),size(D,2)]),1),[size(P,2),size(D,2)]);

function same = sameInTask(X,y,NAlt)
% True if the covariates X do not differ between the available alternatives of a choice task.
chosen = repelem(X(y == 1,:),NAlt,1);
same = all(X == chosen | isnan(X),'all');

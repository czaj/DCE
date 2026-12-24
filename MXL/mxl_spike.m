function [f,g] = mxl_spike(YY,XXa,XXm,Xs,err,opt,mu,bm,VC,bs,theta,needGradient)
%MXL_SPIKE MXL likelihood with estimated probability masses (EstimOpt.Spike).
%
% With J masses the likelihood of respondent n is the finite mixture
%     L_n = sum_m w_m * mean_r P_n(beta_r^m)
% over the 2^J patterns m of coefficients held at EstimOpt.SpikeAt. The sum over
% patterns is exact and every pattern uses the same draws, so L_n is smooth in
% the parameters; only the continuous part is simulated.
%
% f is -log(L_n) and g its analytical Jacobian, in the order of LL_mxl with the
% J mass logits last. With h_nm = w_m*p_nm/L_n the score of a continuous
% parameter is the h-weighted sum of the scores of the patterns, in which a
% held coefficient contributes zero, and the score of logit j is the posterior
% minus the prior probability of mass j.
K = opt.NVarA;
R = opt.NRep;
NP = opt.NP;
T = opt.NAlt*opt.NCT;
fullCov = opt.FullCov;
clip = opt.RealMin == 1;
[idx,~,inMass,held] = mxl_spike_setup(opt);
[w,share] = mxl_spike_weights(theta,inMass);
nPatterns = numel(w);
if fullCov && needGradient
    covIndex = sub2ind([K,K],opt.indx1,opt.indx2);
    nCov = K*(K+1)/2;
else
    covIndex = [];
    nCov = K;
end
[data,nWorkers] = mxl_worker_data(struct('YY',YY,'XXa',XXa,'XXm',XXm,'Xs',Xs,'err',err));
f = zeros(NP,1);
g = zeros(NP,(K+nCov+K*opt.NVarM+opt.NVarS+numel(idx))*needGradient);
parfor (n = 1:NP,nWorkers)
    input = data.Value;
    Y = input.YY(:,n);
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
    p = zeros(nPatterns,1);
    weighted = zeros(K,R);
    weightedM = zeros(K*opt.NVarM,R);
    weightedS = zeros(opt.NVarS,R);
    for m = 1:nPatterns
        if needGradient
            [panel,S,Sm,Ss] = mxl_choice(Y,X,M,scaleX,E,opt,mu,bm,VC,bs,[],[],held(:,m)); %#ok<PFBNS>
            panel = w(m).*panel; %#ok<PFBNS>
            weighted = weighted+S.*panel;
            weightedM = weightedM+Sm.*panel;
            weightedS = weightedS+Ss.*panel;
        else
            panel = w(m).*mxl_choice(Y,X,M,scaleX,E,opt,mu,bm,VC,bs,[],[],held(:,m));
        end
        p(m) = mean(panel,2);
    end
    L = sum(p);
    if clip && L < realmin % an undefined probability (NaN) stays undefined
        L = realmin;
    end
    f(n) = -log(L);
    if needGradient
        gm = -mean(weighted,2)./L;
        if fullCov
            gc = -(weighted*E')./(R*L);
            gv = gc(covIndex);
            gv = gv(:);
        else
            gv = -mean(weighted.*E,2)./L;
        end
        gmm = -mean(weightedM,2)./L;
        gs = -mean(weightedS,2)./L;
        gt = share.*(sum(p)./L)-double(inMass)*(p./L);
        g(n,:) = [gm;gv;gmm;gs;gt]';
    end
end
end

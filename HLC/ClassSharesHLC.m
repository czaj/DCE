function p = ClassSharesHLC(b,XXc,Xstr,err_sliced,EstimOpt)
% Average class probabilities of the hybrid latent class model, 1 x NClass.
% b - class membership parameters ((NVarC+NLatent) x (NClass-1)) followed by the structural
%     parameters (NVarStr x NLatent), as they follow each other in the parameter vector of HLC
% XXc - NP x NVarC covariates of class membership (with the constant), Xstr - NP x NVarStr
% err_sliced - NLatent x NRep*NP draws of the latent variables, as in LL_hlc
% The latent variables are standardised over respondents and draws, as in the likelihood,
% and the class probabilities are averaged over the draws and the respondents.

NP = EstimOpt.NP;
NRep = EstimOpt.NRep;
NClass = EstimOpt.NClass;
NVarC = EstimOpt.NVarC;
NLatent = EstimOpt.NLatent;

b = b(:);
bclass = reshape([b(1:(NVarC+NLatent)*(NClass-1));zeros(NVarC+NLatent,1)],[NVarC+NLatent,NClass]);
bstr = reshape(b((NVarC+NLatent)*(NClass-1)+1:end),[EstimOpt.NVarStr,NLatent]);

LV_tmp = Xstr*bstr; % NP x NLatent
LV_tmp = reshape(permute(LV_tmp(:,:,ones(NRep,1)),[2 3 1]),[NLatent,NRep*NP]);
LV_tmp = LV_tmp + err_sliced; % NLatent x NRep*NP
LV = (LV_tmp - mean(LV_tmp,2))./std(LV_tmp,0,2); % normalizing for 0 mean and std 1

Vc = XXc*bclass(1:NVarC,:); % NP x NClass
p = zeros(1,NClass);
for i = 1:NP % one respondent at a time, as in LL_hlc (no NRep*NP x NClass arrays)
    V = Vc(i,:) + LV(:,(i-1)*NRep+1:i*NRep)'*bclass(NVarC+1:end,:); % NRep x NClass
    V = exp(V - max(V,[],2));
    p = p + sum(V./sum(V,2),1);
end
p = p/(NP*NRep);

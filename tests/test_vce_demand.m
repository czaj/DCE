function test_vce_demand(baselineDir,outDir)
% MDCEV_demand and MMDCEV_demand: predicted demand in 12 small synthetic cases.
% baselineDir has the demand functions from before the block version, renamed
% baseline_* (VCE/VALIDATION.md). They draw one Sobol sequence for all tasks, so
% they are compared at those settings, set explicitly here. The default draws are
% compared with the numbers in defaultDrawsDemand below.
addpath(baselineDir); if ~isfolder(outDir), mkdir(outDir); end
reference = defaultDrawsDemand();
rows = struct('Case',{},'Error',{},'DefaultDrawsError',{},'BudgetError',{},'OldSeconds',{},'NewSeconds',{});
for model = {'MDCEV','MMDCEV'}
    for profile = 1:3
        for u = 0:1
            c = vce_fixture(model{1},profile,1,u,1,5,32,2,3);
            c.opt.NSim = 16; c.data.I = 100*ones(c.opt.NP*c.opt.NCT,1);
            r = struct('INPUT',c.data,'EstimOpt',c.opt,'bhat',c.b);
            fun = [c.model,'_demand'];
            D = feval(fun,r,[]);
            r.EstimOpt.VCEBlockSize = 1; single = feval(fun,r,[]);
            k = strcmp(reference(:,1),c.name); assert(nnz(k) == 1,c.name);
            errDefault = max(abs([mean(D,2)',D(:)'*sin(1:numel(D))']-reference{k,2}));
            budgetDefault = max(abs(sum(D.*c.data.priceMat,1)-c.data.I'));
            assert(errDefault < 1e-9 && budgetDefault < 1e-9 && max(abs(D-single),[],'all') < 1e-9,'%s, default draws',c.name);
            r.EstimOpt = c.opt; r.EstimOpt.Draws = 1; r.EstimOpt.SobolLayout = 'global'; % the taste draws are given (data.err); after Sobol taste draws the error draws would take other dimensions than in the baseline
            r.EstimOpt.HaltonSkip = 1; r.EstimOpt.HaltonLeap = 0; r.EstimOpt.Seed2 = 123;
            rng(123); t = tic; expected = feval(['baseline_',fun],r,[]); oldSeconds = toc(t);
            rng(123); t = tic; actual = feval(fun,r,[]); newSeconds = toc(t);
            r.EstimOpt.VCEBlockSize = 1; rng(123); single = feval(fun,r,[]);
            err = max(abs(actual-expected),[],'all');
            budget = max(budgetDefault,max(abs(sum(actual.*c.data.priceMat,1)-c.data.I')));
            assert(err < 1e-9 && budget < 1e-9 && max(abs(actual-single),[],'all') < 1e-9,c.name);
            rows(end+1) = struct('Case',c.name,'Error',err,'DefaultDrawsError',errDefault,'BudgetError',budget,'OldSeconds',oldSeconds,'NewSeconds',newSeconds); %#ok<AGROW>
        end
    end
end
% Feasible/infeasible numeraire requests and zero income keep their semantics.
mu = zeros(3,2,4); prices = ones(3,2); a = zeros(3,2); gamma = ones(3,2);
d = mdcevDemand(mu,prices,a,gamma,[100 0],[]);
assert(max(abs(sum(d,1)-reshape([100 0],1,2,1)),[],'all') < 1e-9);
d = mdcevDemand(mu,prices,a,gamma,[100 100],1); assert(all(d(1,:,:) > 0,'all'));
mu(1,:,:) = -100; failed = false;
try, mdcevDemand(mu,prices,a,gamma,[1 1],1); catch ex, failed = strcmp(ex.identifier,'Tools:MDCEV:Numeraire'); end
assert(failed);
writetable(struct2table(rows),fullfile(outDir,'demand.csv'));
fprintf('VCE_DEMAND_PASSED %d cases and budget/numeraire edge cases\n',numel(rows));
end

function reference = defaultDrawsDemand()
% Mean demand for the three alternatives and sum(D(:).*sin(1:numel(D))') with the
% default draws since Tools d4510b6 (27.10.2026): scrambled Sobol, a separate
% scramble for each task, skip 0, NSim 16, seed 179424673+104729. Computed on
% 23.12.2026 with code independent of the toolbox (draws from sobolset and
% scramble, own utilities and budget solver); it agreed with the demand functions
% to 2.1e-14 for each task and alternative.
reference = reshape({...
    'MDCEV_P1_C1_U0_M1_N5_R32_T2_K3',[38.5035872790772 30.6840272072501 12.1886652001145 23.895510163206],...
    'MDCEV_P1_C1_U1_M1_N5_R32_T2_K3',[40.6763006065163 32.4333782825959 10.0425744713569 26.663254006645],...
    'MDCEV_P2_C1_U0_M1_N5_R32_T2_K3',[36.7496350271568 25.9302902564301 15.938689673683 20.0336108856215],...
    'MDCEV_P2_C1_U1_M1_N5_R32_T2_K3',[38.5877643656979 25.1524732741411 15.4899195197541 21.3386046709394],...
    'MDCEV_P3_C1_U0_M1_N5_R32_T2_K3',[37.8376587580751 21.9170077388319 17.8216716809112 19.2205420713616],...
    'MDCEV_P3_C1_U1_M1_N5_R32_T2_K3',[38.7012768711757 20.5663687341476 18.205515140073 19.5027823146034],...
    'MMDCEV_P1_C1_U0_M1_N5_R32_T2_K3',[38.065384593088 30.6302299850979 12.4453053842333 9.67279943201963],...
    'MMDCEV_P1_C1_U1_M1_N5_R32_T2_K3',[40.2600439002514 32.4140877718514 10.2672179080805 13.1838905347825],...
    'MMDCEV_P2_C1_U0_M1_N5_R32_T2_K3',[36.2932393571297 25.8531048158238 16.2181883877438 5.56182318321097],...
    'MMDCEV_P2_C1_U1_M1_N5_R32_T2_K3',[38.1175158368997 25.0870795671496 15.7691260639914 6.92549746124987],...
    'MMDCEV_P3_C1_U0_M1_N5_R32_T2_K3',[37.3256774409663 21.8487026842906 18.1234312232169 3.98348161490845],...
    'MMDCEV_P3_C1_U1_M1_N5_R32_T2_K3',[38.1731468691395 20.505173228608 18.5109520566654 4.23435706327257]},2,[])';
end

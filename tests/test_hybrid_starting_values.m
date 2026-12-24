function test_hybrid_starting_values(parts)
% Starting values that HMNL and HMXL make from the results of other models when no
% Results.<model>.b0 is given (data of hybrid_public_fixture, no or few iterations).
%
% 'sigma'      HMNL from MNL and the constants-only measurement model, two latent
%              variables and covariates of the measurement equations: log(sigma) of every
%              OLS indicator starts at the logarithm of its standard deviation, in its own
%              place. Before the fix it was put one element per covariate too far
%              (a misplaced parenthesis): the vector was longer than the model has
%              parameters and HMNL ended with exitf = -999.
% 'lognormal'  HMXL takes the means from MXL_d (FullCov = 0) or, without HMXL_d, from
%              HMNL (FullCov = 1). A coefficient that is lognormal there as well has the
%              mean of its logarithm already; the logarithm is taken only of one that is
%              not. Before the fix the logarithm was taken a second time: with FullCov = 0
%              when HMNL had no lognormal coefficient (as in WTP-space with the default
%              distributions, where HMNL takes the cost as it is), with FullCov = 1 always.
%              With MXL_d normal and HMNL lognormal it was not taken at all.
if nargin < 1 || isempty(parts), parts = {'sigma','lognormal'}; end
if ischar(parts), parts = {parts}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>

if ismember('sigma',parts)
    F = hybrid_public_fixture('HMNL','mea',[0 0],'Q',2);
    E = F.EstimOpt; E.NLatent = 2; E.MeaMatrix = ones(2,2);
    r = run('HMNL',F.INPUT,E,struct('MNL',struct('bhat',[0.8;-0.6;1])),1);
    % attributes, interactions (3 x 2), structural (2 x 2), then for each indicator the constant,
    % two loadings, two covariates and log(sigma)
    first = 3+6+4; y = F.raw.Ymea;
    assert(numel(r.b0_old) == first+12,'HMNL starts with %d values for %d parameters.',numel(r.b0_old),first+12);
    for i = 1:2
        block = r.b0_old(first+(i-1)*6+(1:6))';
        expected = [mean(y(:,i)),0,0,0,0,log(std(y(:,i),1))];
        assert(max(abs(block-expected)) < 1e-4,'Indicator %d starts at %s, expected %s.',i,mat2str(block,4),mat2str(expected,4));
    end
    assert(r.exitf ~= -999 && isfinite(r.LL),'HMNL with two latent variables: exit flag %g.',r.exitf);
    fprintf('HMNL_SIGMA_START_PASS LL %.4f\n',r.LL);
end

if ismember('lognormal',parts)
    F = hybrid_public_fixture('HMXL'); n = numel(F.b0);
    mxl = [0.7;-0.5;-0.4;0.6;0.5;0.3];                  % means and standard deviations of MXL_d
    hmnl = [0.6;-0.4;0.9;F.b0(7:n)];                    % HMNL: means, interactions, structural and measurement parameters
    for k = 1:3
        distMXL = {[0 0 1],[0 0 0],[0 0 1]}; distHMNL = {[0 0 0],[0 0 1],[0 0 1]};
        R = struct('MXL_d',struct('bhat',mxl,'EstimOpt',struct('Dist',distMXL{k})),'HMNL',struct('bhat',hmnl,'EstimOpt',struct('Dist',distHMNL{k})));
        E = F.EstimOpt; E.Dist = [0 0 1]; expected = mxl(3);
        if distMXL{k}(3) ~= 1, expected = log(abs(mxl(3))); end
        r = run('HMXL',F.INPUT,E,R,0);
        assert(abs(r.b0_old(3)-expected) < 1e-12 && isequal(r.b0_old([1 2 4:6]),mxl([1 2 4:6])),...
            'HMXL FullCov 0, Dist(3) of MXL_d %d and of HMNL %d: the mean starts at %.4f, expected %.4f.',distMXL{k}(3),distHMNL{k}(3),r.b0_old(3),expected);
    end
    for d = [0 1]
        E = F.EstimOpt; E.Dist = [0 0 1]; E.FullCov = 1; expected = hmnl(3);
        if d ~= 1, expected = log(hmnl(3)); end
        r = run('HMXL',F.INPUT,E,struct('HMNL',struct('bhat',hmnl,'EstimOpt',struct('Dist',[0 0 d]))),0);
        assert(abs(r.b0_old(3)-expected) < 1e-12 && isequal(r.b0_old(1:2),hmnl(1:2)),...
            'HMXL FullCov 1, Dist(3) of HMNL %d: the mean starts at %.4f, expected %.4f.',d,r.b0_old(3),expected);
    end
    fprintf('HMXL_LOGNORMAL_START_PASS\n');
end
end

function r = run(model,INPUT,E,R0,iterations)
% DataCleanDCE and the model without b0, with the fields of R0 as earlier results, quietly.
global B_backup %#ok<GVMIS>
E.OutputDir = tempdir;
[~,I,R,E,O] = evalc('DataCleanDCE(INPUT,E)');
for f = fieldnames(R0)', R.(f{1}) = R0.(f{1}); end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
B_backup = [];
[~,r] = evalc('feval(model,I,R,E,O)');
B_backup = [];
end

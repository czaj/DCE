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
%              With MXL_d normal and HMNL lognormal it was not taken at all. The effects of
%              the latent variables and of the covariates of the means come from HMNL: where
%              the coefficient is linear there, they are divided by it (hybrid_lognormal_start),
%              and so is a standard deviation from a normal coefficient in MXL_d.
% 'hmnl'       HMNL with a lognormal coefficient (Dist = 1) starts, from MNL or from the
%              auxiliary MNL, at the logarithm of the MNL coefficient. Before the fix it
%              started at the coefficient itself. With a cost in thousands (0.05 to 0.2)
%              and an MNL coefficient of 10 the start was exp(10), two thousand times too
%              large, and HMNL stopped with "HMNL:NonFiniteStart".
% 'units'      The start and the path of HMNL with a lognormal cost do not depend on the units of
%              the cost, from MNL and from MIMIC results, also with a covariate of the means: only
%              the constant of the logarithm changes. Before the fix the effects of the covariate
%              and of the latent variable started at their linear values, in the units of the
%              coefficient: with the cost in thousands HMNL stopped with "HMNL:NonFiniteStart",
%              with a cost in hundreds it could end a hundred points below the maximum.
% 'backup'     A matrix in the global B_backup (GWMNL leaves one, a column for each respondent)
%              is not taken for starting values, also with as many rows as the model has
%              parameters. Before the fix all its elements were, and the model stopped.
% 'draws5'     MIMIC from its own starting values and HMNL from MNL, with Draws = 5: the effects and
%              loadings of the latent variable start at zero, and the default layout gives all
%              respondents the same draws. Before the fix the score was then zero, and both returned
%              the model without the latent variable after one iteration, with a positive exit flag.
%              Now they take the draws from one sequence (SobolLayout = 'global') and say so; with
%              other starting values the layout stays as it is.
if nargin < 1 || isempty(parts), parts = {'sigma','lognormal','hmnl','units','backup','draws5'}; end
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
        sd = mxl(6); if distMXL{k}(3) ~= 1, expected = log(abs(mxl(3))); sd = mxl(6)/abs(mxl(3)); end
        effect = hmnl(6); if distHMNL{k}(3) ~= 1, effect = hmnl(6)/hmnl(3); end
        r = run('HMXL',F.INPUT,E,R,0);
        assert(abs(r.b0_old(3)-expected) < 1e-12 && isequal(r.b0_old([1 2 4 5]),mxl([1 2 4 5])),...
            'HMXL FullCov 0, Dist(3) of MXL_d %d and of HMNL %d: the mean starts at %.4f, expected %.4f.',distMXL{k}(3),distHMNL{k}(3),r.b0_old(3),expected);
        assert(max(abs(r.b0_old([6 9])-[sd;effect])) < 1e-12 && isequal(r.b0_old([7 8]),hmnl([4 5])),...
            'HMXL FullCov 0, Dist(3) of MXL_d %d and of HMNL %d: standard deviation and effect of the latent variable start at %s, expected %s.',distMXL{k}(3),distHMNL{k}(3),mat2str(r.b0_old([6 9])',4),mat2str([sd effect],4));
    end
    for d = [0 1]
        E = F.EstimOpt; E.Dist = [0 0 1]; E.FullCov = 1; expected = hmnl(3); effect = hmnl(6);
        if d ~= 1, expected = log(hmnl(3)); effect = hmnl(6)/hmnl(3); end
        r = run('HMXL',F.INPUT,E,struct('HMNL',struct('bhat',hmnl,'EstimOpt',struct('Dist',[0 0 d]))),0);
        assert(abs(r.b0_old(3)-expected) < 1e-12 && isequal(r.b0_old(1:2),hmnl(1:2)) && abs(r.b0_old(12)-effect) < 1e-12,...
            'HMXL FullCov 1, Dist(3) of HMNL %d: the mean starts at %.4f, expected %.4f, the effect of the latent variable at %.4f, expected %.4f.',d,r.b0_old(3),expected,r.b0_old(12),effect);
    end
    for mCT = [0 1] % a covariate of the means, the same in all choice tasks or not: value and slope of the coefficient at its mean are kept
        F = hybrid_public_fixture('HMXL','M',1,'mCT',mCT); value = 0.9+0.2*mean(F.INPUT.Xm);
        R = struct('HMNL',struct('bhat',[0.6;-0.4;0.9;0.1;-0.1;0.2;0.2;-0.2;0.3;F.b0(13:end)],'EstimOpt',struct('Dist',[0 0 0])));
        E = F.EstimOpt; E.Dist = [0 0 1]; E.FullCov = 1;
        r = run('HMXL',F.INPUT,E,R,0); b = r.b0_old([3 12 15])';
        assert(max(abs(b-[log(value)-0.2/value*mean(F.INPUT.Xm),0.2/value,0.3/value])) < 1e-12,'HMXL FullCov 1, covariate of the means (varies between tasks: %d): start %s.',mCT,mat2str(b,4));
        R.MXL_d = struct('bhat',[mxl;0.1;-0.1;0.2],'EstimOpt',struct('Dist',[0 0 1])); E.FullCov = 0;
        r = run('HMXL',F.INPUT,E,R,0); b = r.b0_old([3 6 9 12])';
        assert(max(abs(b-[mxl([3 6])',0.2/value,0.3/value])) < 1e-12,'HMXL FullCov 0, covariate of the means (varies between tasks: %d): start %s.',mCT,mat2str(b,4));
    end
    fprintf('HMXL_LOGNORMAL_START_PASS\n');
end

if ismember('hmnl',parts)
    F = hybrid_public_fixture('HMNL'); G = hybrid_public_fixture('MIMIC');
    E = F.EstimOpt; E.Dist = [0 0 1];
    INPUT = F.INPUT; INPUT.Xa(:,3) = INPUT.Xa(:,3)/10; % cost from 0.05 to 0.2
    r = run('HMNL',INPUT,E,struct('MNL',struct('bhat',[0.8;-0.6;10])),1);
    assert(abs(r.b0_old(3)-log(10)) < 1e-12 && isequal(r.b0_old(1:2),[0.8;-0.6]) && isfinite(r.LL) && r.exitf ~= -999,...
        'HMNL from MNL: the mean of the lognormal coefficient starts at %.4f, expected %.4f.',r.b0_old(3),log(10));
    r = run('HMNL',INPUT,E,struct('MIMIC',struct('bhat',G.b0)),1);
    assert(abs(r.b0_old(3)-log(abs(r.MNL_LV.bhat(3)))) < 1e-12 && isfinite(r.LL) && r.exitf ~= -999,...
        'HMNL from MIMIC: the mean of the lognormal coefficient starts at %.4f, expected %.4f.',r.b0_old(3),log(abs(r.MNL_LV.bhat(3))));
    s = run('HMNL',F.INPUT,E,struct('MNL',struct('bhat',[0.8;-0.6;0])),1);
    assert(s.b0_old(3) == 0 && isfinite(s.LL) && s.exitf ~= -999,'HMNL from MNL: a lognormal coefficient that MNL has at zero starts at %.4f.',s.b0_old(3));
    fprintf('HMNL_LOGNORMAL_START_PASS LL %.4f\n',r.LL);
end

if ismember('units',parts)
    for M = [0 1]
        F = hybrid_public_fixture('HMNL','M',M,'NP',100); G = hybrid_public_fixture('MIMIC','M',M,'NP',100);
        E = F.EstimOpt; E.Dist = [0 0 1]; k = [1 2 4:numel(F.b0)]; % all parameters but the constant of the cost
        for route = {'MNL','MIMIC'}
            for unit = [1 1e-3 1e2]
                INPUT = F.INPUT; INPUT.Xa(:,3) = INPUT.Xa(:,3)*unit; R = struct('MIMIC',struct('bhat',G.b0));
                if strcmp(route{1},'MNL')
                    linear = [0.8;-0.6;1/unit;repmat([0.2;-0.1;0.3/unit],M,1)]; R = struct('MNL',struct('bhat',linear));
                end
                r = run('HMNL',INPUT,E,R,400);
                if unit == 1, s = r; continue; end
                assert(max(abs(r.b0_old(k)-s.b0_old(k))) < 1e-3 && abs(r.b0_old(3)+log(unit)-s.b0_old(3)) < 1e-3 && abs(r.LL-s.LL) < 1e-3,...
                    'HMNL from %s, %d covariate(s) of the means, cost times %g: start %s, LL %.4f; without the change of units start %s, LL %.4f.',...
                    route{1},M,unit,mat2str(r.b0_old(1:6+3*M)',3),r.LL,mat2str(s.b0_old(1:6+3*M)',3),s.LL);
            end
            fprintf('HMNL_UNITS_PASS from %s, %d covariate(s) of the means: LL %.4f\n',route{1},M,s.LL);
        end
    end
end

if ismember('backup',parts)
    first = [0;0.8;0.7]; % first element of the starting values MIMIC makes itself, HMNL takes from MNL, HMXL from MXL_d
    for m = {'MIMIC','HMNL','HMXL'; 1 2 3}
        F = hybrid_public_fixture(m{1}); h = [0.6;-0.4;0.9;F.b0(7:end)]; dist = struct('Dist',[0 0 0]);
        R = struct('MNL',struct('bhat',[0.8;-0.6;1]),'MXL_d',struct('bhat',[0.7;-0.5;-0.4;0.6;0.5;0.3],'EstimOpt',dist),'HMNL',struct('bhat',h,'EstimOpt',dist));
        if m{2} == 2, R = rmfield(R,{'MXL_d','HMNL'}); end
        r = run(m{1},F.INPUT,F.EstimOpt,R,0,repmat(F.b0,1,3));
        assert(numel(r.b0_old) == numel(F.b0) && r.b0_old(1) == first(m{2}) && isfinite(r.LL),'%s took %d starting values from a matrix in B_backup.',m{1},numel(r.b0_old));
        r = run(m{1},F.INPUT,F.EstimOpt,R,0,F.b0);
        assert(isequal(r.b0_old,F.b0),'%s did not take the starting values from B_backup.',m{1});
    end
    fprintf('HYBRID_BACKUP_MATRIX_PASS\n');
end

if ismember('draws5',parts)
    for m = {'MIMIC','HMNL'}
        F = hybrid_public_fixture(m{1},'NP',150,'mea',[0 2 0]); E = F.EstimOpt; E.NRep = 64; E.HybridFitOnly = 1; R = struct;
        if strcmp(m{1},'HMNL')
            [~,I,R0,E0,O] = evalc('DataCleanDCE(rmfield(F.INPUT,{''Xstr'',''Xmea''}),rmfield(setfield(E,''OutputDir'',tempdir),{''Dist'',''NLatent'',''MeaSpecMatrix'',''MeaMatrix''}))'); O.Display = 'off'; %#ok<ASGLU>
            [~,R.MNL] = evalc('MNL(I,R0,E0,O)');
        end
        a = run(m{1},F.INPUT,E,R,400); E.Draws = 5; [r,text] = run(m{1},F.INPUT,E,R,400); LL0 = r.MIMIC0.LL; if isfield(R,'MNL'), LL0 = LL0+R.MNL.LL; end
        assert(r.LL > LL0+10 && abs(r.LL-a.LL) < 1 && strcmp(r.EstimOpt.SobolLayout,'global') && contains(text,'SobolLayout'),...
            '%s, Draws = 5, own starting values: LL %.4f; without the latent variable %.4f, with Draws = 6 %.4f.',m{1},r.LL,LL0,a.LL);
        s = run(m{1},F.INPUT,E,R,2,r.bhat);
        assert(strcmp(s.EstimOpt.SobolLayout,'respondent'),'%s, Draws = 5 from estimates: the layout of the draws is %s.',m{1},s.EstimOpt.SobolLayout);
        fprintf('HYBRID_DRAWS5_PASS %s: LL %.4f, with Draws = 6 %.4f, without the latent variable %.4f\n',m{1},r.LL,a.LL,LL0);
    end
end
end

function [r,text] = run(model,INPUT,E,R0,iterations,backup)
% DataCleanDCE and the model without b0, with the fields of R0 as earlier results, quietly.
% backup: what the global B_backup holds at the call (nothing by default).
global B_backup %#ok<GVMIS>
if nargin < 6, backup = []; end
E.OutputDir = tempdir;
[~,I,R,E,O] = evalc('DataCleanDCE(INPUT,E)');
for f = fieldnames(R0)', R.(f{1}) = R0.(f{1}); end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
B_backup = backup;
[text,r] = evalc('feval(model,I,R,E,O)');
B_backup = [];
end

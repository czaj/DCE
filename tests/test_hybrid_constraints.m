function test_hybrid_constraints(parts)
% EstimOpt.StrMatrix and EstimOpt.LVMatrix hold the parameters they name, in every
% model and with covariates of scale (data of hybrid_public_fixture, one iteration
% from the data-generating values).
%
% 1. StrMatrix = [1 0] holds the second structural coefficient at its starting value
%    and nothing else, in MIMIC, HMNL and HMXL with FullCov 0, 1 and 2. Before the fix
%    HMXL with FullCov = 2 held the first measurement parameter instead (the offset in
%    StrSelect counted the diagonal of the latent rows, which is not a parameter).
% 2. The same with covariates of scale (Xs) and with the latent variable in scale
%    (ScaleLV = 1). Before the fix HMNL and HMXL stopped with "Check no. of
%    constraints" / "Wrong length of EstimOpt.BActive".
% 3. LVMatrix = [1;0;1] in HMNL with Xs holds the interaction of the second attribute.
%    Before the fix HMNL stopped with "Check no. of constraints".
% 4. The shapes of StrMatrix are read alike in the three models: a matrix of ones of
%    the right size restricts nothing, one column gives one value per latent variable,
%    any other size is an error. Before the fix HMNL and HMXL stopped on a matrix of
%    ones ("erroneously defined"), and MIMIC ignored the one-column form and every
%    matrix of a wrong size without a message, estimating the unrestricted model.
%    With BActive = [] (no restriction, as for LVMatrix) all three stopped with "Wrong
%    length of EstimOpt.BActive".
% 5. Without starting values from the user the interactions that LVMatrix leaves out
%    and the structural covariates that StrMatrix leaves out are held at zero. Before
%    the fix they were held at whatever the starting values found by the model were:
%    after an unrestricted estimation (global B_backup) at its estimates, so that the
%    "restricted" model was the unrestricted one, with the same log-likelihood; after
%    MIMIC at the coefficients of the auxiliary MNL. Starting values given by the user
%    (Results.<model>.b0) hold as before.
% 6. HMXL: a coefficient with Dist = -1 is constant, whatever the starting values: its
%    standard deviation (FullCov = 0) or its row and column of the Cholesky factor
%    (FullCov = 1, 2) are zero, as in MXL. Before the fix they were held at the
%    starting values: the coefficient stayed random through the draws of the others,
%    and with FullCov = 0 the table showed a standard deviation for a constant.
% 7. A parameter with BActive = 0 stays at its starting value with every algorithm of
%    fminunc (quasi-Newton, trust-region with the built-in or the supplied Hessian) and
%    without the analytical gradient (GradObj = 'off'), and the estimation ends at the
%    maximum of the restricted model. Before the fix it moved with the built-in Hessian
%    of trust-region, which fminunc makes from differences of the other elements of the
%    gradient (from -0.4 to -0.88 in MIMIC), while the table showed it as held. StrMatrix
%    and LVMatrix hold parameters in the same way. With GradObj = 'off' the models switch
%    the gradient on themselves.
% 8. EstimOpt.BActive together with LVMatrix: a zero in either of them holds the parameter,
%    as with StrMatrix. Before the fix LVMatrix replaced what BActive said about the
%    interactions with the latent variables: a zero there was ignored without a message.
%    Starting values given by the user that are not zero where LVMatrix or StrMatrix leave
%    a parameter out are held, and the output says so.
%
%   test_hybrid_constraints            all parts
%   test_hybrid_constraints('shapes')  one part: 'offsets' (1-3), 'shapes' (4), 'start' (5),
%                                      'constant' (6), 'algorithm' (7), 'together' (8)
if nargin < 1 || isempty(parts), parts = {'offsets','shapes','start','constant','algorithm','together'}; end
if ischar(parts), parts = {parts}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
if ismember('offsets',parts)
cases = {{'MIMIC'},{'HMNL'},{'HMXL','FullCov',0},{'HMXL','FullCov',1},{'HMXL','FullCov',2},...
    {'HMNL','NS',1},{'HMNL','ScaleLV',1},{'HMXL','FullCov',0,'NS',1},{'HMXL','FullCov',1,'ScaleLV',1},...
    {'HMXL','FullCov',2,'NS',1,'ScaleLV',1}};
for k = 1:numel(cases)
    F = hybrid_public_fixture(cases{k}{:});
    r = run(F,1,'StrMatrix',[1 0]);
    held = find(r.EstimOpt.BActive == 0);
    label = strjoin(cellfun(@num2str,cases{k},'UniformOutput',false),' ');
    assert(isequal(held(:)',F.index.bstr(2)),'%s: StrMatrix = [1 0] holds parameter(s) %s, the second structural coefficient is parameter %d.',...
        label,mat2str(held(:)'),F.index.bstr(2));
    assert(r.bhat(F.index.bstr(2)) == F.b0(F.index.bstr(2)) && r.bhat(F.index.bstr(1)) ~= F.b0(F.index.bstr(1)),...
        '%s: the held structural coefficient moved or the free one did not.',label);
    assert(isnan(r.std(F.index.bstr(2))),'%s: the held structural coefficient has a standard error.',label);
    fprintf('HYBRID_STRMATRIX_PASS %s (parameter %d of %d)\n',label,F.index.bstr(2),numel(F.b0));
end
F = hybrid_public_fixture('HMNL','NS',1);
r = run(F,1,'LVMatrix',[1;0;1]);
held = find(r.EstimOpt.BActive == 0);
assert(isequal(held(:)',F.index.bl(2)) && r.bhat(F.index.bl(2)) == F.b0(F.index.bl(2)),...
    'HMNL with Xs: LVMatrix = [1;0;1] holds parameter(s) %s, expected %d.',mat2str(held(:)'),F.index.bl(2));
fprintf('HYBRID_LVMATRIX_PASS HMNL with Xs (parameter %d)\n',F.index.bl(2));
end

if ismember('shapes',parts)
    for m = {'MIMIC','HMNL','HMXL'}
        F = hybrid_public_fixture(m{1});
        r = run(F,1,'StrMatrix',ones(1,2));
        assert(all(r.EstimOpt.BActive == 1) && all(r.bhat(F.index.bstr) ~= F.b0(F.index.bstr)),'%s: a StrMatrix of ones restricted something.',m{1});
        r = run(F,1,'StrMatrix',0);
        held = find(r.EstimOpt.BActive == 0);
        assert(isequal(held(:)',F.index.bstr(:)') && isequal(r.bhat(F.index.bstr),F.b0(F.index.bstr)),...
            '%s: StrMatrix = 0 (one column: no structural covariate) holds parameter(s) %s, expected %s.',m{1},mat2str(held(:)'),mat2str(F.index.bstr(:)'));
        message = '';
        try, run(F,1,'StrMatrix',[1;0]); catch err, message = err.message; end
        assert(contains(message,'StrMatrix'),'%s: a StrMatrix of a wrong size (2 x 1 for one latent variable) was accepted.',m{1});
        r = run(F,1,'StrMatrix',[1 0],'BActive',[]);
        held = find(r.EstimOpt.BActive == 0);
        assert(isequal(held(:)',F.index.bstr(2)),'%s: StrMatrix = [1 0] with BActive = [] holds parameter(s) %s, expected %d.',m{1},mat2str(held(:)'),F.index.bstr(2));
        fprintf('HYBRID_STRMATRIX_SHAPES_PASS %s\n',m{1});
    end
end

if ismember('start',parts)
    cases = {{'MIMIC'},{'HMNL'},{'HMXL','FullCov',0},{'HMXL','FullCov',1},{'HMXL','FullCov',2},{'HMXL','FullCov',2,'NS',1,'ScaleLV',1}};
    for k = 1:numel(cases)
        F = hybrid_public_fixture(cases{k}{:}); label = strjoin(cellfun(@num2str,cases{k},'UniformOutput',false),' ');
        r = run(F,1,'StrMatrix',[1 0],'start','backup'); held = F.index.bstr(2);
        if ~strcmp(F.model,'MIMIC')
            s = run(F,1,'LVMatrix',[0;1;1],'start','backup');
            assert(s.b0_old(F.index.bl(1)) == 0 && s.bhat(F.index.bl(1)) == 0 && isequal(s.b0_old([1:F.index.bl(1)-1,F.index.bl(1)+1:end]),F.b0([1:F.index.bl(1)-1,F.index.bl(1)+1:end])),...
                '%s: the interaction left out by LVMatrix starts at %.4f and ends at %.4f after an unrestricted estimation.',label,s.b0_old(F.index.bl(1)),s.bhat(F.index.bl(1)));
        end
        assert(r.b0_old(held) == 0 && r.bhat(held) == 0 && isequal(r.b0_old([1:held-1,held+1:end]),F.b0([1:held-1,held+1:end])),...
            '%s: the structural covariate left out by StrMatrix starts at %.4f and ends at %.4f after an unrestricted estimation.',label,r.b0_old(held),r.bhat(held));
        fprintf('HYBRID_EXCLUDED_AT_ZERO_PASS %s\n',label);
    end
    F = hybrid_public_fixture('HMNL'); G = hybrid_public_fixture('MIMIC');
    r = run(F,1,'LVMatrix',[0;1;1],'StrMatrix',[1 0],'start',struct('MIMIC',struct('bhat',G.b0)));
    held = [F.index.bl(1),F.index.bstr(2)];
    assert(isequal(find(r.EstimOpt.BActive == 0),held) && all(r.b0_old(held) == 0) && all(r.bhat(held) == 0) && all(r.b0_old(setdiff(1:numel(F.b0),held)) ~= 0),...
        'HMNL from MIMIC results: the parameters left out start at %s.',mat2str(r.b0_old(held)',4));
    fprintf('HYBRID_EXCLUDED_AT_ZERO_PASS HMNL from MIMIC results\n');
end

if ismember('constant',parts)
    for fc = 0:2
        F = hybrid_public_fixture('HMXL','FullCov',fc); K = 3;
        if fc == 0, row = K+3; elseif fc == 1, row = K+[3 5 6]; else, row = K+[3 6 8 9]; end % third row (and column) of the factor
        zero = F.b0; zero(row) = 0; F.b0(row) = 0.4;
        r = run(F,0,'Dist',[0 0 -1]);
        G = F; G.b0 = zero; s = run(G,0,'Dist',[0 0 -1]);
        assert(all(r.bhat(row) == 0) && all(r.EstimOpt.BActive(row) == 0) && r.LL == s.LL && r.DetailsV(3,1) == 0,...
            'HMXL FullCov %d, Dist = [0 0 -1]: dispersion of the constant coefficient %s, LL %.6f (%.6f with zero starting values), standard deviation in the table %.4f.',...
            fc,mat2str(r.bhat(row)',3),r.LL,s.LL,r.DetailsV(3,1));
        fprintf('HMXL_CONSTANT_COEFFICIENT_PASS FullCov %d\n',fc);
    end
end

if ismember('algorithm',parts)
    settings = {'quasi-newton',struct();'trust-region, built-in Hessian',struct('Algorithm','trust-region','Hessian','off');...
        'trust-region, supplied Hessian',struct('Algorithm','trust-region','Hessian','user-supplied');'GradObj off',struct('GradObj','off')};
    for m = {'MIMIC','HMNL','HMXL'}
        F = hybrid_public_fixture(m{1}); held = F.index.bstr(2); active = ones(1,numel(F.b0)); active(held) = 0;
        for k = 1:size(settings,1)
            r = run(F,400,'BActive',active,'HessEstFix',5,'optim',settings{k,2});
            if k == 1, LL = r.LL; end
            assert(r.bhat(held) == F.b0(held),'%s, %s: the parameter held at %.4f moved to %.4f.',m{1},settings{k,1},F.b0(held),r.bhat(held));
            assert(abs(r.LL-LL) < 0.01,'%s, %s: LL %.6f, with quasi-newton %.6f.',m{1},settings{k,1},r.LL,LL);
        end
        fprintf('HYBRID_HELD_EVERY_ALGORITHM_PASS %s LL %.6f\n',m{1},LL);
    end
end

if ismember('together',parts)
    cases = {{'HMNL'},{'HMXL','FullCov',0},{'HMXL','FullCov',1},{'HMXL','FullCov',2}};
    for k = 1:numel(cases)
        F = hybrid_public_fixture(cases{k}{:}); label = strjoin(cellfun(@num2str,cases{k},'UniformOutput',false),' ');
        expected = [F.index.bl(1:2),F.index.bstr,F.index.bmea(1)]; % by LVMatrix, by BActive, by StrMatrix and by BActive, by BActive
        active = ones(1,numel(F.b0)); active([F.index.bl(2),F.index.bstr(1),F.index.bmea(1)]) = 0;
        [r,text] = run(F,1,'LVMatrix',[0;1;1],'StrMatrix',[1 0],'BActive',active);
        held = find(r.EstimOpt.BActive == 0);
        assert(isequal(held(:)',expected) && isequal(r.bhat(expected),F.b0(expected)),'%s: BActive, LVMatrix and StrMatrix together hold parameter(s) %s, expected %s.',label,mat2str(held(:)'),mat2str(expected));
        assert(contains(text,'2 of the 2 parameters'),'%s: no message about starting values that are not zero.',label);
        F.b0([F.index.bl(1),F.index.bstr(2)]) = 0;
        [r,text] = run(F,1,'LVMatrix',[0;1;1],'StrMatrix',[1 0]);
        assert(~contains(text,'leave out are not zero') && all(r.bhat([F.index.bl(1),F.index.bstr(2)]) == 0),'%s: a message about starting values that are zero.',label);
        fprintf('HYBRID_RESTRICTIONS_TOGETHER_PASS %s\n',label);
    end
end
end

function [r,text] = run(F,iterations,varargin)
% DataCleanDCE and the entry function, quietly (text is the output), from the data-generating values given as
% Results.<model>.b0. 'start','backup': these values in the global B_backup instead, as an
% earlier estimation leaves them; 'start',R: the fields of the struct R instead. 'optim',S:
% the properties of the struct S set in OptimOpt.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; start = 'user'; optim = struct();
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
for k = 1:2:numel(varargin)
    switch varargin{k}
        case 'start', start = varargin{k+1};
        case 'optim', optim = varargin{k+1};
        otherwise, E.(varargin{k}) = varargin{k+1};
    end
end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
for f = fieldnames(optim)', O.(f{1}) = optim.(f{1}); end
B_backup = [];
if isstruct(start)
    for f = fieldnames(start)', R.(f{1}) = start.(f{1}); end
elseif strcmp(start,'backup')
    B_backup = F.b0;
else
    R.(F.field).b0 = F.b0;
end
[text,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

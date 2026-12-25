function test_hybrid_options_checked(parts)
% Requests that HMNL and HMXL cannot serve stop with an error instead of estimating
% something else or returning starting values (data of hybrid_public_fixture).
%
% 'dist'       EstimOpt.Dist other than -1, 0, 1, 2 is the error <model>:UnsupportedDist.
%              Before the fix such a coefficient was estimated as normal without a
%              message (same log-likelihood as Dist = 0). The four supported values
%              still run; HMNL takes a scalar or empty Dist like HMXL.
% 'start'      HMXL with FullCov = 0, Results.HMNL but no Results.MXL_d and no b0 says
%              that starting values are missing. Before the fix it stopped with
%              "Unrecognized function or variable 'b0'".
% 'firsteval'  An error in the first likelihood evaluation (here an invalid
%              EstimOpt.HybridBlockSize) is an error of HMNL and HMXL. Before the fix
%              they printed a warning and returned the starting values as bhat with
%              exitf = -999, so a batch script went on. With EstimOpt.RealMin = 2
%              the error became a likelihood of 1e50 at the starting values, which was
%              returned as the solution of a converged estimation. Starting values that are
%              not finite or, in HMNL and HMXL, above EstimOpt.MaxAbsB are an error with every
%              RealMin. Before the fix they gave the same 1e50 (MIMIC: the floor of the
%              likelihood of every respondent) with exitf = 1, or stopped with "Arrays have
%              incompatible sizes".
% 'approxhess' EstimOpt.ApproxHess = 0 with a trust-region algorithm and the user-supplied
%              Hessian: it is BHHH in these models, whatever ApproxHess is. The output
%              says so. Before the fix it said "user-supplied, analytical".
% 'arguments'  The call with three arguments, MODEL(INPUT,EstimOpt,OptimOpt), as in the help
%              texts: MIMIC gives the results of the call with four, HMNL and HMXL, which
%              need starting values, say so. Before the fix all three stopped with a message
%              about the options of the optimizer.
% 'meaexp'     EstimOpt.MeaExpMatrix is a vector with one element per indicator. A matrix
%              (covariates x indicators) and a vector of another length are an error in all
%              four hybrid models. Before the fix the matrix passed the check when its longer
%              side was the number of indicators; its first elements were used, so that the
%              covariates entered other equations than asked for, without a message, and HLC
%              took ones for a vector of a wrong length.
if nargin < 1 || isempty(parts), parts = {'dist','start','firsteval','approxhess','arguments','meaexp'}; end
if ischar(parts), parts = {parts}; end
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>

if ismember('dist',parts)
    for m = {'HMNL','HMXL'}
        F = hybrid_public_fixture(m{1});
        for d = [3 4 5 6 7 9 0.5 -2]
            id = '';
            try
                run(F,1,'Dist',[d 0 0]);
            catch ex
                id = ex.identifier;
            end
            assert(strcmp(id,[m{1} ':UnsupportedDist']),'%s with Dist = %g: expected the error %s:UnsupportedDist, got "%s".',m{1},d,m{1},id);
        end
        for d = [-1 0 1 2]
            r = run(F,1,'Dist',[d 0 0]);
            assert(r.exitf ~= -999 && isfinite(r.LL),'%s with Dist = %g: no finite likelihood.',m{1},d);
        end
        fprintf('HYBRID_UNSUPPORTED_DIST_PASS %s\n',m{1});
    end
    F = hybrid_public_fixture('HMNL');
    r0 = run(F,1,'Dist',[0 0 0]); r1 = run(F,1,'Dist',0); r2 = run(F,1,'Dist',[]);
    assert(r0.LL == r1.LL && r0.LL == r2.LL,'HMNL: a scalar or empty Dist differs from zeros.');
    fprintf('HMNL_SCALAR_DIST_PASS\n');
end

if ismember('start',parts)
    F = hybrid_public_fixture('HMXL');
    message = '';
    try
        run(F,1,'noStart',true);
    catch ex
        message = ex.message;
    end
    assert(contains(message,'No starting values available'),'HMXL without MXL_d: expected the message about starting values, got "%s".',message);
    fprintf('HMXL_MISSING_START_PASS\n');
end

if ismember('firsteval',parts)
    for m = {'HMNL','HMXL'}
        F = hybrid_public_fixture(m{1});
        for realMin = [0 2]
            id = ''; r = [];
            try
                r = run(F,1,'HybridBlockSize',2.5,'RealMin',realMin);
            catch ex
                id = ex.identifier;
            end
            assert(isempty(r) && strcmp(id,'DCE:Hybrid:BlockSize'),'%s with an invalid HybridBlockSize, RealMin = %d: expected the error DCE:Hybrid:BlockSize, got "%s" (returned: %d).',...
                m{1},realMin,id,~isempty(r));
        end
        fprintf('HYBRID_FIRST_EVALUATION_ERROR_PASS %s\n',m{1});
    end
    for m = {'MIMIC','HMNL','HMXL'}
        for realMin = [0 2 3]
            for bad = [NaN 2000]
                if strcmp(m{1},'MIMIC') && bad == 2000, continue, end % MIMIC has no MaxAbsB
                F = hybrid_public_fixture(m{1}); F.b0(F.index.bmea(1)) = bad;
                id = ''; r = [];
                try
                    r = run(F,1,'RealMin',realMin);
                catch ex
                    id = ex.identifier;
                end
                assert(isempty(r) && strcmp(id,[m{1} ':NonFiniteStart']),'%s, a starting value of %g, RealMin = %d: expected the error %s:NonFiniteStart, got "%s" (returned: %d).',...
                    m{1},bad,realMin,m{1},id,~isempty(r));
            end
        end
        fprintf('HYBRID_NONFINITE_START_PASS %s\n',m{1});
    end
end

if ismember('approxhess',parts)
    for m = {'MIMIC','HMNL','HMXL'}
        F = hybrid_public_fixture(m{1});
        [r,text] = run(F,2,'ApproxHess',0,'trust',true);
        assert(r.EstimOpt.ApproxHess == 1 && contains(text,'user-supplied, BHHH') && ~contains(text,'user-supplied, analytical, '),...
            '%s, ApproxHess = 0: the output does not say that the supplied Hessian is BHHH.',m{1});
        fprintf('HYBRID_APPROXHESS_PASS %s\n',m{1});
    end
end

if ismember('arguments',parts)
    F = hybrid_public_fixture('MIMIC');
    a = run(F,3,'noB0',true); b = run(F,3,'three',true);
    assert(isequal(a.bhat,b.bhat) && isequal(a.LL,b.LL),'MIMIC(INPUT,EstimOpt,OptimOpt) differs from the call with Results_old: LL %.6f and %.6f.',b.LL,a.LL);
    for m = {'HMNL','HMXL'}
        message = '';
        try
            run(hybrid_public_fixture(m{1}),1,'three',true);
        catch ex
            message = ex.message;
        end
        assert(contains(message,'No starting values available'),'%s(INPUT,EstimOpt,OptimOpt): expected the message about starting values, got "%s".',m{1},message);
    end
    fprintf('HYBRID_THREE_ARGUMENTS_PASS LL %.4f\n',b.LL);
end

if ismember('meaexp',parts)
    for m = {'MIMIC','HMNL','HMXL','HLC'}
        F = hybrid_public_fixture(strrep(m{1},'HLC','MIMIC'),'mea',[0 0 0],'Q',2);
        for bad = {[1 0 0;0 1 1],[1 0 1;0 1 1;1 1 0],[1 0],[1 0 1 1]}
            message = '';
            if strcmp(m{1},'HLC'), F.model = 'HLC'; F.EstimOpt.NClass = 2; F.EstimOpt.WTP_space = 0; end
            try
                run(F,1,'MeaExpMatrix',bad{1});
            catch ex
                message = ex.message;
            end
            assert(contains(message,'one element per indicator'),'%s with MeaExpMatrix = %s: expected the message about its size, got "%s".',m{1},mat2str(bad{1}),message);
        end
        fprintf('HYBRID_MEAEXPMATRIX_PASS %s\n',m{1});
    end
    F = hybrid_public_fixture('MIMIC','mea',[0 0 0],'Q',2); keep = true(numel(F.b0),1); keep([10 11 15 16]) = false; F.b0 = F.b0(keep); % covariates in the first equation only
    a = run(F,1,'MeaExpMatrix',[1 0 0]); b = run(F,1,'MeaExpMatrix',[1;0;0]);
    assert(numel(a.bhat) == 13 && isequal(a.bhat,b.bhat) && isequal(a.LL,b.LL) && size(a.Xmea1,1) == 5 && size(a.Xmea2,1) == 3,'MIMIC: MeaExpMatrix as a row and as a column differ, or the covariates are not in the first equation only.');
end
end

function [r,text] = run(F,iterations,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
% 'noStart',true: no b0; Results holds an HMNL with bhat only.
% 'noB0',true: no b0 at all; 'three',true: neither, and Results_old is not an argument.
% 'trust',true: trust-region algorithm with the Hessian supplied by the model.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir; noStart = false; noB0 = false; three = false; trust = false;
for k = 1:2:numel(varargin)
    switch varargin{k}
        case 'noStart', noStart = varargin{k+1};
        case 'noB0', noB0 = varargin{k+1};
        case 'three', three = varargin{k+1};
        case 'trust', trust = varargin{k+1};
        otherwise, E.(varargin{k}) = varargin{k+1};
    end
end
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
if trust, O.Algorithm = 'trust-region'; O.Hessian = 'user-supplied'; end
if noStart
    R.HMNL = struct('bhat',zeros(10,1),'EstimOpt',E);
elseif ~noB0
    R.(F.field).b0 = F.b0;
end
B_backup = [];
if three, [text,r] = evalc('feval(F.model,I,E,O)'); else, [text,r] = evalc('feval(F.model,I,R,E,O)'); end
B_backup = [];
end

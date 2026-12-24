function test_hybrid_constraints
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
state = rng; restoreRng = onCleanup(@() rng(state)); %#ok<NASGU>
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

function r = run(F,iterations,varargin)
% DataCleanDCE and the entry function from the data-generating values, quietly.
global B_backup %#ok<GVMIS>
E = F.EstimOpt; E.OutputDir = tempdir;
[~,I,R,E,O] = evalc('DataCleanDCE(F.INPUT,E)');
for k = 1:2:numel(varargin), E.(varargin{k}) = varargin{k+1}; end
O.MaxIterations = iterations; O.Display = 'off'; O.OutputFcn = [];
R.(F.field).b0 = F.b0;
B_backup = [];
[~,r] = evalc('feval(F.model,I,R,E,O)');
B_backup = [];
end

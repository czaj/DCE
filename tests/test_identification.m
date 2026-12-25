function test_identification
% A model that is not identified reports no standard errors, whatever the sign of
% the numerical noise, and an identified one with nearly collinear variables does.
% In the direction in which the likelihood does not change the curvature should
% be 0; the finite differences of HessEstFix 0, 3 and 5 leave a small number of
% either sign there. When it was positive the model reported standard errors in
% the hundreds or thousands and ValidInference = 1 (about every second sample).
% Tools decides (hessianInverse, and hessianDiagnostics with the scores); the
% models withhold the standard errors. MNL, MXL_d, LC, MIMIC and MDCEV.
global B_backup %#ok<GVMIS>
kept = B_backup; state = warning; restore = onCleanup(@() tidy(kept,state)); %#ok<NASGU>
warning('off','hessianInverse:InvalidInference'); warning('off','hessianInverse:IllConditioned');
NP = 150; T = 4; J = 3; n = NP*T*J; E = struct('NP',NP,'NCT',T,'NAlt',J,'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'CheckSeparation',0);
asc = repmat(eye(J),NP*T,1); count = [0 0 0];
for seed = 1:10
    rng(seed); q = double(rand(n,1) < .5); p = randi(5,n,1); year = repelem(randi([2018 2020],NP,1),T*J,1); age = repelem(20+50*rand(NP,1),T*J,1);
    V = reshape([asc(:,1:2),q,p]*[.3;-.2;.7;-.35],J,[]); [~,c] = max(V-log(-log(rand(size(V)))),[],1); Y = reshape(double((1:J)' == c),[],1);
    X = {[asc,q,p],[asc(:,1:2),q,p,age],[asc(:,3),asc(:,3).*year,q,p]}; % three constants; a characteristic of the respondent, without any effect; identified
    exact = estimate('MNL',struct('Y',Y,'Xa',X{3}),E,struct('HessEstFix',4));
    for k = 1:3
        for h = [0 3 5]
            r = estimate('MNL',struct('Y',Y,'Xa',X{k}),E,struct('HessEstFix',h)); valid = r.HessDiagnostics.ValidInference;
            assert(valid == any(isfinite(r.std)) && r.diagnostics.NNonFiniteSE == sum(isnan(r.std)),'MNL: ValidInference %d, %d parameters without a standard error, reported %d.',valid,sum(isnan(r.std)),r.diagnostics.NNonFiniteSE);
            if k == 1, count(1) = count(1)+any(isfinite(r.std)); elseif k == 2, count(2) = count(2)+isfinite(r.std(5)); else, count(3) = count(3)+~(max(abs(r.std./exact.std-1)) < .05); end
        end
    end
end
assert(count(1) == 0,'MNL: %d of 30 models with three constants report standard errors.',count(1));
assert(count(2) == 0,'MNL: %d of 30 models report a standard error for a variable that is the same for all alternatives.',count(2));
assert(count(3) == 0,'MNL: %d of 30 identified models with a constant and the year have no or wrong standard errors.',count(3));
fprintf('IDENTIFICATION_MNL_PASS\n');

male = repelem(double(rand(NP,1) < .5),T*J,1); I = struct('Y',Y,'Xa',[asc(:,1:2),q,p]);
for h = [0 5]
    r = estimate('MXL',struct('Y',Y,'Xa',[asc,q,p]),E,struct('HessEstFix',h,'NRep',30,'Dist',[-1 -1 -1 0 0],'FullCov',0,'GPU','cpu')); none(r,'MXL_d with three constants');
    r = estimate('MXL',I,E,struct('HessEstFix',h,'NRep',30,'Dist',[-1 -1 0 0],'FullCov',0,'GPU','cpu')); assert(r.HessDiagnostics.ValidInference && all(isfinite(r.std([1:4 7:8]))),'MXL_d: identified, HessEstFix %d.',h);
    K = I; K.Xc = [male,1-male]; r = estimate('LC',K,E,struct('HessEstFix',h,'NClass',2)); none(r,'LC with all categories in Xc');
end
fprintf('IDENTIFICATION_MXL_LC_PASS\n');

F = hybrid_public_fixture('MIMIC','NP',150); F.INPUT.Xstr = [1-2*(F.INPUT.Xstr(:,1) > 0),F.INPUT.Xstr(:,1) > 0]*1; F.EstimOpt.OutputDir = tempdir;
for h = [0 3 5], r = estimate('MIMIC',F.INPUT,F.EstimOpt,struct('HessEstFix',h),struct('MIMIC',struct('b0',F.b0))); none(r,'MIMIC with all categories in Xstr'); end
x = randn(n,1); Q = max(0,round(4*rand(n,1).*exp([asc(:,1:2),x]*[.4;-.3;.5])-1,1)); Q(3:3:end) = Q(3:3:end)+.5; % equal prices: the scale is not identified
for h = [0 5]
    r = estimate('MDCEV',struct('Y',Q,'Xa',[asc(:,1:2),x],'priceMat',ones(n,1),'I',200*ones(n,1)),E,struct('HessEstFix',h,'Profile',1,'SpecProfile',[1 1 1;0 0 0])); none(r,'MDCEV without price variation');
end
fprintf('IDENTIFICATION_MIMIC_MDCEV_PASS\n');
end

function none(r,name)
assert(~r.HessDiagnostics.ValidInference && all(isnan(r.std)) && r.diagnostics.NNonFiniteSE == r.diagnostics.NFree,'%s, HessEstFix %d: standard errors %s.',name,r.EstimOpt.HessEstFix,mat2str(r.std',3));
end

function r = estimate(model,I,E,options,start) %#ok<INUSD>
global B_backup %#ok<GVMIS>
B_backup = [];
if strcmp(model,'MDCEV'), clean = 'DataCleanDCE_MDCEV'; else, clean = 'DataCleanDCE'; end
[~,I,R,E,O] = evalc([clean '(I,E)']); O.Display = 'off'; O.OutputFcn = [];
if any(strcmp(model,{'MXL','LC'})), [~,R.MNL] = evalc('MNL(I,R,E,O)'); B_backup = []; end
if nargin > 4, for f = fieldnames(start)', R.(f{1}) = start.(f{1}); end, end
for f = fieldnames(options)', E.(f{1}) = options.(f{1}); end
if strcmp(model,'LC'), O.FunValCheck = 'off'; end
if strcmp(model,'MDCEV'), [~,r] = evalc('MDCEV(I,E,O)'); else, [~,r] = evalc('feval(model,I,R,E,O)'); end
end

function tidy(kept,state)
global B_backup %#ok<GVMIS>
B_backup = kept;
warning(state);
end

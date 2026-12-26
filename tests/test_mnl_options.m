function test_mnl_options(parts)
% Options of MNL on small simulated data, against direct computations or the same model
% estimated in another way.
% 'underflow'   the log-probability of an alternative far below the best one is finite, and
%               ConstVarActive = 1 (fmincon) gives the estimates of BActive. Before, fmincon stopped
%               at its first step ("returned Inf or -Inf") on ordinary data.
% 'optimizer'   NumGrad = 1, ConstVarActive = 1 and L-BFGS with HessEstFix = 0 give the
%               standard errors of the observed Hessian. Before, the difference of a numerical
%               gradient (off by up to 24%, or not available), the quasi-Newton approximation of
%               fmincon, and an error after the estimation with L-BFGS.
% 'robust'      RobustStd = 1 with a numerical gradient. Before, standard errors of the order of 1e7.
% 'held'        ExpB with BActive = 0 or ConstVarActive = 1: the parameter stays at its starting value
%               (before, it was estimated); a negative regression coefficient gives a real start.
% 'trust'       a parameter with BActive = 0 stays with trust-region and the built-in Hessian (it moved).
% 'wtp'         Results.WTP has the non-monetary attributes also with Xm and Xs. Before, the cost and
%               the interactions as well, without the last parameters.
% 'zeros'       zeros in one of two Box-Cox attributes are shifted.
% 'checks'      invalid NLTVariables, ExpB, HessEstFix and ConstVarActive stop before the estimation;
%               WTP_matrix as a column or empty; a warning if Xm has a wrong number of rows.
% 'expb'        ExpB: the table shows the coefficients of the model, not their logarithms.
% 'labels'      the output names the Hessian the standard errors come from.
% 'backup'      a matrix in the global B_backup, as GWMNL leaves it, is not taken for starting values.
% 'arguments'   the call with three arguments, MNL(INPUT,EstimOpt,OptimOpt).
% 'monetary'    WTP_space = 2 with a single non-monetary attribute (the gradient stopped).
% 'reject'      a trial point without a finite likelihood (a covariate of scale with values up to 1000)
%               is rejected, before it stopped the estimation; starting values without one are an error;
%               a warning if the optimizer stops before the maximum (cost in thousands).
% 'linesearch'  default standard errors when the last line search of fminunc failed (exit flag 5): it returned
%               the Hessian of another trial point (in R2026b), and they were up to 49% off, or missing.
% 'undefined'   RealMin = 1 gives no value to an undefined probability (it was realmin).
% 'zero'        an attribute that is 0 everywhere has no standard error, the others keep theirs (none had).
% 'respondent'  Xm that describe the respondent, in WTP-space: the respondents have their own values. From
%               e867667 (September 2022) to 7dd3ecd (July 2026) most had those of others. Also with unanswered
%               choice tasks and unavailable alternatives (NaN in Xm), which DataCleanDCE puts last in the task.
if nargin < 1, parts = {'underflow','optimizer','robust','held','trust','wtp','zeros','checks','expb','labels','backup','arguments','monetary','reject','linesearch','undefined','zero','respondent'}; end
for p = cellstr(parts), feval(['part_' p{1}]); end
end

function part_underflow()
s = RandStream('mt19937ar','Seed',3); A = 3; T = 50; K = 2; X = [randn(s,A*T,1),1000*randn(s,A*T,1)]; [~,c] = max(rand(s,A,T),[],1); y = zeros(A,T); y(sub2ind([A,T],c,1:T)) = 1;
for t = 3:9:T, y(mod(c(t),A)+1,t) = NaN; end, X(isnan(y),:) = NaN; Y = y(:); Xm = zeros(A*T,0);
E = struct('RealMin',0,'NVarA',K,'NVarM',0,'NVarS',0,'WTP_space',0,'WTP_matrix',[],'NP',T,'NAlt',A,'NCTMiss',ones(T,1),'NVarNLT',0,'NumGrad',0,'ExpB',[],'mCT',0);
b = [.5;1]; [f,g] = LL_mnl(Y,X,Xm,Xm,E,b); v = reshape(X*b,A,T); v(isnan(v)) = -Inf; d = v(y == 1)-max(v,[],1)'-log(sum(exp(v-max(v,[],1)),1))'; J = zeros(size(g));
for k = 1:K, e = zeros(K,1); e(k) = 1e-6; J(:,k) = (LL_mnl(Y,X,Xm,Xm,E,b+e)-LL_mnl(Y,X,Xm,Xm,E,b-e))/2e-6; end
assert(min(d) < -745 && max(abs(f(:)-d)./max(1,abs(d))) < 1e-12 && max(abs(g-J)./max(1,abs(J)),[],'all') < 1e-4,'LL_mnl far from the maximum: log-likelihood %.4g, direct %.4g, gradient differs by %.2g.',sum(f),sum(d),max(abs(g-J),[],'all'));
D = choices(606,200); b0 = [.1;.1;.3;.1]; a = estimate(D,struct('BActive',[1 1 0 1],'HessEstFix',4),b0); c = estimate(D,struct('BActive',[1 1 0 1],'ConstVarActive',1,'HessEstFix',4),b0);
assert(c.exitf > 0 && abs(c.bhat(3)-.3) < 1e-10 && max(abs(c.bhat-a.bhat)) < 1e-4 && abs(c.LL-a.LL) < 1e-6,'MNL, ConstVarActive = 1: held parameter %.4f, LL %.5f instead of %.5f.',c.bhat(3),c.LL,a.LL);
fprintf('MNL_UNDERFLOW_PASS smallest log-probability %.0f, ConstVarActive = 1: LL %.4f\n',min(d),c.LL);
end

function part_optimizer()
for space = 0:1
    D = choices(31+space,300); a = estimate(D,struct('WTP_space',space,'HessEstFix',5)); [c,text] = estimate(D,struct('WTP_space',space,'HessEstFix',0,'NumGrad',1,'Display',1)); gap = max(abs(c.std./a.std-1));
    assert(abs(c.LL-a.LL) < 1e-5 && gap < 5e-3 && c.EstimOpt.HessEstFix == 3 && contains(text,'HessEstFix from 0 to 3'),'MNL, WTP_space %d, NumGrad = 1: SE differ by %.2g from those of the analytical gradient.',space,gap);
    fprintf('MNL_NUMERICAL_GRADIENT_SE_PASS WTP_space %d: SE differ by %.1e\n',space,gap);
end
D = choices(606,200); b0 = [.1;.1;.3;.1]; k = [1 2 4]; a = estimate(D,struct('BActive',[1 1 0 1],'HessEstFix',4),b0); c = estimate(D,struct('BActive',[1 1 0 1],'HessEstFix',0,'ConstVarActive',1),b0); gap = max(abs(c.std(k)./a.std(k)-1));
assert(gap < 1e-3 && c.EstimOpt.HessEstFix == 5,'MNL, ConstVarActive = 1: SE differ by %.2g.',gap);
for h = {'lbfgs',{'lbfgs',5}}, c = estimate(D,struct('BActive',[1 1 0 1],'HessEstFix',0,'HessianApproximation',h),b0); gap(end+1) = max(abs(c.std(k)./a.std(k)-1)); assert(gap(end) < 1e-3 && c.EstimOpt.HessEstFix == 5,'MNL, L-BFGS: SE differ by %.2g.',gap(end)); end %#ok<AGROW>
fprintf('MNL_CONSTRAINED_SE_PASS SE differ by %.1e, with L-BFGS by %.1e and %.1e\n',gap);
end

function part_robust()
D = choices(41,200); D.W = repelem(.5+mod((1:200)',3)/2,18); % weights, NCT*NAlt = 18
a = estimate(D,struct('RobustStd',1,'HessEstFix',3)); c = estimate(D,struct('RobustStd',1,'NumGrad',1,'HessEstFix',3)); gap = max(abs(c.std./a.std-1)); % the same Hessian, scores from differences
assert(gap < 1e-4,'MNL, RobustStd = 1 with NumGrad = 1: standard errors up to %.3g, with the analytical gradient up to %.3g.',max(c.std),max(a.std));
fprintf('MNL_ROBUST_NUMERICAL_GRADIENT_PASS SE differ by %.1e\n',gap);
end

function part_held()
D = choices(606,200); b0 = [.1;.1;.3;log(.3)]; F = struct('ExpB',[0 0 0 1],'BActive',[1 1 0 1],'HessEstFix',5);
a = estimate(D,struct('BActive',[1 1 0 1],'HessEstFix',4),[.1;.1;.3;.3]); c = estimate(D,F,b0); F.ConstVarActive = 1; d = estimate(D,F,b0);
assert(c.bhat(3) == .3 && abs(c.LL-a.LL) < 1e-5 && abs(exp(c.bhat(4))-a.bhat(4)) < 1e-4,'MNL, ExpB with BActive: held parameter %.4f, LL %.5f instead of %.5f.',c.bhat(3),c.LL,a.LL);
assert(abs(d.bhat(3)-.3) < 1e-10 && abs(d.LL-a.LL) < 1e-5,'MNL, ExpB with ConstVarActive = 1: held parameter %.4f, LL %.5f instead of %.5f.',d.bhat(3),d.LL,a.LL);
D.Xa(:,3) = -D.Xa(:,3); r = estimate(D,struct('ExpB',[0 0 1 0],'HessEstFix',5)); % negative coefficient of attribute 3
assert(isreal(r.b0_old) && r.b0_old(3) == 1 && isreal(r.bhat),'MNL, ExpB: starting value %s for a negative regression coefficient.',num2str(r.b0_old(3)));
fprintf('MNL_EXPB_HELD_PASS held at %.2f, LL %.4f\n',c.bhat(3),c.LL);
end

function part_trust()
for k = 1:2
    D = choices(k,200); F = struct('BActive',[1 1 0 1],'HessEstFix',4); b = [.1;.1;.3;.1]; a = estimate(D,F,b); F.Algorithm = 'trust-region'; c = estimate(D,F,b);
    assert(c.bhat(3) == .3 && abs(c.LL-a.LL) < 1e-3,'MNL, trust-region, sample %d: the parameter held at 0.3 ended at %.4f, LL %.4f instead of %.4f.',k,c.bhat(3),c.LL,a.LL);
end
fprintf('MNL_TRUST_REGION_HELD_PASS\n');
end

function part_wtp()
D = choices(51,150); s = RandStream('mt19937ar','Seed',5); D.Xs = repelem(randn(s,150,1)/3,18); D.Xm = repelem(double(rand(s,150,1) > .5),18);
r = estimate(D,struct('WTP_space',1)); z = norminv(.975); want = [r.bhat(1:3),r.std(1:3),r.bhat(1:3)-z*r.std(1:3),r.bhat(1:3)+z*r.std(1:3)];
assert(isequal(size(r.WTP),[3 4]) && max(abs(r.WTP-want),[],'all') < 1e-12,'Results.WTP: %s.',mat2str(r.WTP,3));
fprintf('MNL_WTP_PASS %d rows for %d parameters\n',size(r.WTP,1),numel(r.bhat));
end

function part_zeros()
D = choices(61,100); D.Xa = abs(D.Xa)+.1; D.Xa(1:3:end,2) = 0; [r,text] = estimate(D,struct('NLTVariables',[1;2],'NLTType',1,'Display',1,'MaxIter',5));
assert(min(r.INPUT.Xa(:,2)) == 1e-5 && min(r.INPUT.Xa(:,1)) > .1 && contains(text,'shifted'),'MNL: zeros in one of two Box-Cox attributes were not shifted.');
fprintf('MNL_BOX_COX_ZEROS_PASS\n');
end

function part_checks()
F = {struct('NLTVariables',[1;7]),struct('NLTVariables',[1;1]),struct('ExpB',2),struct('HessEstFix',6),struct('ConstVarActive',2)}; message = {'Incorrect non-linear variable','Incorrect non-linear variable','ExpB must only include','HessEstFix must be','ConstVarActive must be'};
D = choices(62,100);
for k = 1:numel(F)
    err = ''; try, estimate(D,F{k}); catch ME, err = ME.message; end, name = char(fieldnames(F{k}));
    assert(contains(err,message{k}),'MNL with EstimOpt.%s = %s: "%s".',name,mat2str(F{k}.(name)),err);
end
a = estimate(D,struct('WTP_space',1)); b = estimate(D,struct('WTP_space',1,'WTP_matrix',[4;4;4])); c = estimate(D,struct('WTP_space',1,'WTP_matrix',[]));
assert(isequal(a.bhat,b.bhat,c.bhat),'MNL: EstimOpt.WTP_matrix as a column or empty.');
D.Xm = randn(100,1); lastwarn(''); r = estimate(D,struct()); [~,id] = lastwarn;
assert(numel(r.bhat) == 4 && strcmp(id,'MNL:Xm'),'MNL: no warning that INPUT.Xm with a wrong number of rows is left out (last warning ''%s'').',id);
fprintf('MNL_CHECKS_PASS\n');
end

function part_expb()
D = choices(606,200); a = estimate(D,struct('HessEstFix',4)); c = estimate(D,struct('ExpB',[0 0 1 1],'HessEstFix',5),[.1;.1;-1;-1]);
gap = max(abs(c.DetailsA(:,[1 3])./a.DetailsA(:,[1 3])-1),[],'all');
assert(gap < 5e-3 && max(abs(exp(c.bhat(3:4))-a.bhat(3:4))) < 1e-4 && isequal(c.bhat,c.R(:,1)),'MNL, ExpB: coefficients and SE of the table differ by %.2g from those of the model without ExpB.',gap);
fprintf('MNL_EXPB_TABLE_PASS table differs from the model without ExpB by %.1e\n',gap);
end

function part_labels()
D = choices(62,100); F = struct('HessEstFix',0,'Algorithm','trust-region','Hessian','user-supplied','ApproxHess',0,'Display',1); [r,text] = estimate(D,F); a = estimate(D,struct('HessEstFix',1));
assert(max(abs(r.std./a.std-1)) < 1e-4 && ~contains(text,'user-supplied, analytical,') && contains(text,'user-supplied, BHHH'),'MNL, user-supplied Hessian: the output does not say that it is the BHHH matrix.');
[r,text] = estimate(D,struct('WTP_space',1,'HessEstFix',4,'Display',1)); assert(r.EstimOpt.HessEstFix == 5 && ~contains(text,'calculated analytically') && contains(text,'differences of the analytical gradient'),'MNL, HessEstFix = 4 in WTP-space: label of the Hessian.');
[~,text] = estimate(D,struct('NumGrad',1,'HessEstFix',5,'Display',1)); assert(contains(text,'central differences of the log-likelihood') && ~contains(text,'HessEstFix from'),'MNL, HessEstFix = 5 with NumGrad = 1: label of the Hessian.');
assert(numel(strfind(estimateText(D,struct('WTP_space',1)),'max|dB|')) == 1,'MNL in WTP-space: the iterations of the auxiliary model are printed.');
fprintf('MNL_LABELS_PASS\n');
end

function part_backup()
D = choices(62,60); a = estimate(D,struct()); b = [.6;-.4;.8;.5];
c = estimate(D,struct('B_backup',b*ones(1,60))); d = estimate(D,struct('B_backup',b)); % one column for each respondent, one column
assert(isequal(a.b0_old,c.b0_old) && isequal(a.bhat,c.bhat) && isequal(d.b0_old,b),'MNL: starting values with a matrix or a vector in B_backup.');
fprintf('MNL_BACKUP_MATRIX_PASS\n');
end

function part_arguments()
D = choices(62,60); a = estimate(D,struct()); b = estimate(D,struct('Arguments',3));
assert(isequal(a.bhat,b.bhat) && isequal(a.LL,b.LL),'MNL(INPUT,EstimOpt,OptimOpt): LL %.6f, with Results_old %.6f.',b.LL,a.LL);
fprintf('MNL_THREE_ARGUMENTS_PASS\n');
end

function part_monetary()
D = choices(5,200); D.Xa = D.Xa(:,[1 3 4]); a = estimate(D,struct('HessEstFix',5));
for m = 2:3 % the attribute in which the WTP is expressed
    c = estimate(D,struct('WTP_space',2,'WTP_matrix',m,'HessEstFix',5));
    assert(abs(c.LL-a.LL) < 1e-6 && abs(c.bhat(1)-a.bhat(1)/a.bhat(m)) < 1e-3,'MNL, WTP_space = 2, WTP_matrix = %d: LL %.6f instead of %.6f, WTP %.4f instead of %.4f.',m,c.LL,a.LL,c.bhat(1),a.bhat(1)/a.bhat(m));
end
fprintf('MNL_TWO_MONETARY_PASS LL %.4f\n',c.LL);
end

function part_reject()
D = choices(6,200); D.Xs = repelem(rand(RandStream('mt19937ar','Seed',8),200,1),18); F = struct('HessEstFix',5); a = estimate(D,F); D.Xs = 1000*D.Xs; [c,text] = estimate(D,F);
assert(c.RejectedEvaluations > 0 && contains(text,'rejected by the optimizer') && abs(c.LL-a.LL) < 1e-3 && abs(1000*c.bhat(5)-a.bhat(5)) < 1e-2,'MNL, covariate of scale up to 1000: %d points rejected, LL %.4f instead of %.4f.',c.RejectedEvaluations,c.LL,a.LL);
message = ''; try, estimate(D,F,[a.bhat(1:4);5]); catch ME, message = ME.identifier; end
assert(strcmp(message,'MNL:NonFiniteStart') && a.RejectedEvaluations == 0,'MNL, starting values without a finite likelihood: "%s".',message);
D = choices(1,200); b = estimate(D,struct()); D.Xa(:,4) = 1000*D.Xa(:,4); lastwarn('',''); d = estimate(D,struct()); [~,id] = lastwarn;
assert(d.LL > b.LL-1e-3 || strcmp(id,'MNL:NotAtMaximum'),'MNL, cost in thousands: LL %.4f instead of %.4f without a warning (last: "%s").',d.LL,b.LL,id);
fprintf('MNL_REJECTED_POINTS_PASS %d rejected, LL %.4f\n',c.RejectedEvaluations,c.LL);
end

function part_linesearch()
changed = 0;
for seed = [2 44 207 505 529 602] % samples in which it happened in R2026b
    D = choices(seed,40); a = estimate(D,struct('WTP_space',1,'HessEstFix',0)); c = estimate(D,struct('WTP_space',1,'HessEstFix',5)); gap = max(abs(a.std./c.std-1)); changed = changed+(a.EstimOpt.HessEstFix == 5);
    assert(isequal(a.bhat,c.bhat) && gap < 1e-3,'MNL, sample %d, exit flag %d: SE with HessEstFix = 0 %s, with HessEstFix = 5 %s.',seed,a.exitf,mat2str(a.std',3),mat2str(c.std',3));
end
r = struct('hess',diag([4 100]),'g',[1e-6;0]); assert(hessian_at_solution(r,r.g,[true true]) && ~hessian_at_solution(r,[0;0],[true true]) && hessian_at_solution(r,[0;0],[false true]) && hessian_at_solution(r,r.g+1e-13,[true true]),'hessian_at_solution');
fprintf('MNL_LINE_SEARCH_HESSIAN_PASS HessEstFix changed in %d of 6 samples\n',changed);
end

function part_undefined()
D = choices(62,60); D.Xs = repelem((1:60)'/30-1,18); r = estimate(D,struct()); E = r.EstimOpt; I = r.INPUT; f = zeros(360,2);
for k = 0:1, E.RealMin = k; f(:,k+1) = LL_mnl(I.Y,I.Xa,I.Xm,1e4*I.Xs,E,[r.bhat(1:4);1]); end % exp() overflows for half of the respondents
assert(any(isnan(f(:,1))) && isequal(isnan(f(:,1)),isnan(f(:,2))),'MNL, undefined probabilities: %d with RealMin = 0, %d with RealMin = 1.',sum(isnan(f(:,1))),sum(isnan(f(:,2))));
fprintf('MNL_UNDEFINED_PROBABILITY_PASS %d of 360 tasks\n',sum(isnan(f(:,1))));
end

function part_zero()
D = choices(62,200); Q = D; Q.Xa(:,3) = []; D.Xa(:,3) = 0; k = [1 2 4]; worst = 0;
for h = [0 1 3 4 5]
    c = estimate(D,struct('HessEstFix',h)); a = estimate(Q,struct('HessEstFix',max(h,5*(h == 0)))); gap = max(abs(c.std(k)./a.std-1)); worst = max(worst,gap);
    assert(isnan(c.std(3)) && gap < 1e-3 && abs(c.LL-a.LL) < 1e-6 && c.EstimOpt.Params == 4,'MNL, an attribute that is always 0, HessEstFix = %d: SE %s, without it %s.',h,mat2str(c.std',3),mat2str(a.std',3));
end
c = estimate(D,struct('BActive',[0 1 1 1]),[0;.1;.1;.1]); assert(isequal(isnan(c.std)',logical([1 0 1 0])) && c.EstimOpt.Params == 3,'MNL, a parameter held at 0 and an attribute that is always 0: SE %s.',mat2str(c.std',3));
fprintf('MNL_ZERO_PARAMETER_PASS SE differ by %.1e\n',worst);
end

function part_respondent()
% With a dummy, WTP-space and preference space (interactions in Xa) are the same model.
N = 200; s = RandStream('mt19937ar','Seed',71); z = repelem(double(rand(s,N,1) > .5),18,1); worst = [0 0];
for missing = 0:2 % 1: unanswered choice tasks, 2: also unavailable alternatives
    D = choices(71,N); D.Xm = z; v = reshape(sum(D.Xa.*([.6 -.4 .8 .5]+z*[.6 .6 -.5 .3]),2),3,[]); gone = false(3,6*N);
    if missing > 0, gone(:,1:9:end) = true; end, if missing > 1, gone(1,2:5:end) = true; gone(2,3:5:end) = true; D.Xm(gone(:)) = NaN; end
    v(gone) = -Inf; [~,k] = max(v-log(-log(rand(s,3,6*N))),[],1); Y = zeros(3,6*N); Y(sub2ind(size(Y),k,1:6*N)) = 1; Y(gone) = NaN; D.Y = Y(:); D.MissingInd = double(gone(:));
    a = estimate(D,struct()); c = estimate(D,struct('WTP_space',1)); b = [a.bhat(1:4),a.bhat(1:4)+a.bhat(5:8)]; w = [c.bhat(1:4),c.bhat(1:4)+c.bhat(5:8)];
    gap = [abs(c.LL-a.LL),max(abs(w(1:3,:)-b(1:3,:)./b(4,:)),[],'all')]; worst = max(worst,gap);
    assert(gap(1) < 1e-5 && gap(2) < 1e-2,'MNL in WTP-space, Xm by respondent, missing %d: LL %.4f instead of %.4f, WTP differ by %.2g.',missing,c.LL,a.LL,gap(2));
    assert(a.exitf > 0 && c.exitf > 0 && c.EstimOpt.mCT == 0 && isequal(c.INPUT.Xm,z(1:18:end)),'MNL, Xm by respondent, missing %d: exit flags %d and %d, or the covariates in Results.INPUT.Xm.',missing,a.exitf,c.exitf);
end
fprintf('MNL_RESPONDENT_COVARIATES_PASS LL differ by %.1e, WTP by %.1e\n',worst);
end

function text = estimateText(D,F)
[~,text] = estimate(D,F);
end

function D = choices(seed,N)
% Three normal attributes and minus the cost; 6 choice tasks, 3 alternatives.
s = RandStream('mt19937ar','Seed',seed); n = 18*N; D.Xa = [randn(s,n,3),-.5-3.5*rand(s,n,1)]; v = reshape(D.Xa*[.6;-.4;.8;.5],3,[]);
[~,k] = max(v-log(-log(rand(s,3,6*N))),[],1); Y = zeros(3,6*N); Y(sub2ind(size(Y),k,1:6*N)) = 1; D.Y = Y(:);
end

function [r,text] = estimate(I,F,b0)
% DataCleanDCE and MNL, quietly. ConstVarActive is set before DataCleanDCE, which needs it; the other
% options, and an Xm of a wrong size, are set after it.
global B_backup %#ok<GVMIS>
kept = B_backup; putBack = onCleanup(@() setBackup(kept)); %#ok<NASGU>
E = struct('NP',numel(I.Y)/18,'NCT',6,'NAlt',3,'Display',0,'SaveTxtOutput',0,'OutputDir',tempdir,'ProjectName','mnl_options','CheckSeparation',0);
if isfield(F,'ConstVarActive') && F.ConstVarActive == 1, E.ConstVarActive = 1; end
Xm = []; if isfield(I,'Xm') && size(I.Xm,1) ~= numel(I.Y), Xm = I.Xm; I = rmfield(I,'Xm'); end
[~,I,~,E,O] = evalc('DataCleanDCE(I,E)'); O.Display = 'off'; if ~isempty(Xm), I.Xm = Xm; end
backup = []; if isfield(F,'B_backup'), backup = F.B_backup; F = rmfield(F,'B_backup'); end
for f = fieldnames(F)', if any(strcmp(f{1},{'Algorithm','Hessian','HessianApproximation','MaxIter'})), O.(f{1}) = F.(f{1}); else, E.(f{1}) = F.(f{1}); end, end
R = struct(); if nargin > 2, R.MNL.b0 = b0; end
if E.Display ~= 0, E.OutputDir = tempname; mkdir(E.OutputDir); remove = onCleanup(@() rmdir(E.OutputDir,'s')); end %#ok<NASGU>
B_backup = backup; if isfield(E,'Arguments'), E = rmfield(E,'Arguments'); [text,r] = evalc('MNL(I,E,O)'); else, [text,r] = evalc('MNL(I,R,E,O)'); end
end

function setBackup(b)
global B_backup %#ok<GVMIS>
B_backup = b;
end

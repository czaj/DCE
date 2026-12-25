function test_hybrid_public_options(outDir)
% Public preprocessing -> optimization -> native tables, with mean interactions.
if ~isfolder(outDir), mkdir(outDir); end
settings=parallel.Settings; previous=settings.Pool.AutoCreate;
cleanup=onCleanup(@() restore(settings,previous)); %#ok<NASGU>
settings.Pool.AutoCreate=false;
C=hybrid_fixture('HMXL',0,1,0,0,0,0);a=C.Args;T=9;N=4;
I=struct('Y',a{1}(:),'Xa',reshape(permute(a{2},[1 3 2]),T*N,3),...
 'Xm',repelem([-.4;-.1;.3;.8],T,1),'Xstr',repelem(a{5}(:,2),T,1),...
 'Xmea',repelem([0 2;1 0;2 1;1 2],T,1));
base=struct('NAlt',3,'NCT',3,'NP',N,'NLatent',1,'NRep',32,'Draws',6,...
 'Seed1',1234,'FullCov',1,'WTP_space',0,'StrNorm',0,'MeaSpecMatrix',[2 2],...
 'MeaMatrix',[1 1],'Display',0,'SaveTxtOutput',0,'Scores',0,'HessEstFix',5,...
 'MaxExp',[],'RobustStd',0,'NumGrad',0,'CheckSeparation',0,'GPU','cpu','OutputDir',outDir);
b=a{10};b(end-4)=[];
b=[b(1:9);.05;.06;.07;b(10:end-3);.4;-.3;log(.8);.5;.2;log(1.1)];
for model={'HMXL','HMNL','MIMIC'}
 name=model{1}; e=base; bb=b; ii=I;
 if strcmp(name,'HMNL'), bb(4:9)=[]; end
 if strcmp(name,'MIMIC'), bb=bb(end-6:end);ii=rmfield(ii,'Xm');end
 e.BActive=ones(size(bb));e.BActive(end-2)=0; % nonzero fixed second loading
 if ~strcmp(name,'MIMIC'),e.LVMatrix=[1;0;1];end
 for method=1:3
  ee=e;ee.ProjectName=sprintf('public_%s_%d',name,method);
  ee.HybridOptimize=method~=2;ee.ConstVarActive=method==2;
  if method==3,ee.HybridFitOnly=1;ee.HessEstFix=0;ee.HybridStartHessian=2*eye(numel(bb));end
  [input,old,ee,oo]=DataCleanDCE(ii,ee);oo.MaxIterations=1;oo.Display='off';
  if method~=2,oo.Algorithm='quasi-newton';else,oo.Algorithm='sqp';end
  old.(name)=struct('b0',bb);
  % Explicit start fields differ across HMXL variants; B_backup is its public fallback.
  global B_backup;B_backup=bb;clearStart=onCleanup(@() resetStart); %#ok<NASGU>
  r=feval(name,input,old,ee,oo);B_backup=[];
  assert(r.exitf~=-999 && abs(r.bhat(end-2)-bb(end-2))<1e-12);
  if method~=2,assert(r.output.hybridActiveParameters==nnz(r.EstimOpt.BActive));end
  if ~strcmp(name,'MIMIC')
   ix=hybrid_lv_indices(name,r.EstimOpt);
   assert(r.EstimOpt.BActive(ix(2))==0 && abs(r.bhat(ix(2))-bb(ix(2)))<1e-12);
  end
  if method==3
   assert(~isfield(r,'hess') && ~isfield(r,'std') && ~isfield(r,'DetailsM') && isfield(r,'InferenceStatus'));
   assert(r.output.hybridPreconditioned);
   fprintf('HYBRID_SCREENING_PASS %s\n',name);
   continue
  end
  offset=numel(r.bhat)-size(r.DetailsM,1);
  for item=1:2
   idx=(item-1)*3+(2:3);raw=r.bhat(offset+idx);
   gradient=[1 exp(raw(2))];expected=sqrt(gradient*r.ihess(offset+idx,offset+idx)*gradient');
   assert(abs(r.DetailsM(idx(2),1)-(raw(1)+exp(raw(2))))<1e-10);
   if isreal(expected)&&isfinite(expected)&&expected>0
    assert(abs(r.DetailsM(idx(2),3)-expected)<1e-8);
   else
    assert(isnan(r.DetailsM(idx(2),3)));
   end
  end
  assert(isequaln(r.DetailsOP,r.DetailsM([2 3 5 6],:)),'%s: Results.DetailsOP differs from the cutoffs in the table.',name);
  save(fullfile(outDir,[ee.ProjectName '.mat']),'r');
  fprintf('HYBRID_PUBLIC_OPTIONS_PASS %s %d\n',name,method);
 end
end
% Standard errors of the cutoffs: with the four respondents above there are none, here there must be.
for model={'HMXL','HMNL','MIMIC'}
 more={};if ~strcmp(model{1},'MIMIC'),more={'M',1};end
 if strcmp(model{1},'HMXL'),more=[more {'FullCov',1}];end %#ok<AGROW>
 F=hybrid_public_fixture(model{1},'NP',200,'mea',[2 2],more{:});
 ee=F.EstimOpt;ee.OutputDir=outDir;ee.NRep=32;ee.HessEstFix=5;
 [~,input,old,ee,oo]=evalc('DataCleanDCE(F.INPUT,ee)');oo.MaxIterations=1;oo.Display='off';oo.OutputFcn=[];
 old.(F.field).b0=F.b0;B_backup=[];
 [~,r]=evalc('feval(model{1},input,old,ee,oo)');
 offset=numel(r.bhat)-size(r.DetailsM,1);
 for item=1:2
  idx=(item-1)*4+(2:4);raw=r.bhat(offset+idx);
  J=[1 0 0;1 exp(raw(2)) 0;1 exp(raw(2)) exp(raw(3))];
  expected=sqrt(diag(J*r.ihess(offset+idx,offset+idx)*J'));
  assert(isreal(expected) && all(isfinite(expected) & expected>0),'%s: no standard errors of the cutoffs.',model{1});
  assert(max(abs(r.DetailsM(idx,1)-[raw(1);raw(1)+exp(raw(2));raw(1)+exp(raw(2))+exp(raw(3))]))<1e-10);
  assert(max(abs(r.DetailsM(idx,3)-expected),[],'includenan')<1e-8,'%s: standard errors of the cutoffs %s, expected %s.',model{1},mat2str(r.DetailsM(idx,3)',4),mat2str(expected',4));
 end
 assert(isequaln(r.DetailsOP,r.DetailsM([2:4 6:8],:)),'%s: Results.DetailsOP differs from the cutoffs in the table.',model{1});
 fprintf('HYBRID_CUTOFF_SE_PASS %s\n',model{1});
end
end
function restore(settings,value)
settings.Pool.AutoCreate=value;
end
function resetStart
global B_backup;B_backup=[];
end

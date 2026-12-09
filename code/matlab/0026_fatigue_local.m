function report = fatigue_local(stageRoot, force)
if nargin<1 || isempty(stageRoot), stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath')))); end
if nargin<2, force=false; end
timer=tic; module=fullfile(stageRoot,'03_local_only'); out=fullfile(module,'results_matlab');
if ~isfolder(out), mkdir(out); end
cfg=jsondecode(fileread(fullfile(module,'protocol.json')));
assert(cfg.BaseLength_mm==200,'Fatigue:LocalScale','Raw q and p definitions bind to 200 mm.');
root=fullfile(fileparts(stageRoot),cfg.SourceRootRelativeToProject);
inputPath=fullfile(root,cfg.InputRelativeToSourceRoot); X=jsondecode(fileread(inputPath));
mfpath=fullfile(fileparts(inputPath),'source_manifest.json'); mf=jsondecode(fileread(mfpath));
assert(strcmp(sha(inputPath),mf.InputSHA256));
assert(strcmp(sha(fullfile(root,X.PlanPath)),X.PlanSHA256));
assert(strcmp(X.PlanSHA256,mf.PlanSHA256));
bindings=struct([]);
for i=1:numel(mf.Files)
 f=mf.Files(i); h=sha(fullfile(root,f.Path)); assert(strcmp(h,f.SHA256),'Source hash mismatch: %s',f.Path);
 bindings=push(bindings,struct('Path',f.Path,'SHA256',h));
end
versionKey=shaText([version,computer,sha(fullfile(module,'protocol.json')),sha([mfilename('fullpath') '.m']),sha(inputPath),sha(mfpath)]);
summaryPath=fullfile(out,'summary.json');
if isfile(summaryPath) && ~force
 old=jsondecode(fileread(summaryPath));
 if strcmp(old.CacheKey,versionKey)
  valid=true;
  for i=1:numel(old.OutputFiles)
   f=old.OutputFiles(i); p=fullfile(out,f.Name); valid=valid && isfile(p);
   if valid, valid=strcmp(sha(p),f.SHA256); end
  end
  if valid, report=old; disp('Verified local MATLAB cache hit.'); return; end
 end
end
checks=0; ep=containers.Map('KeyType','char','ValueType','any');
for i=1:numel(X.Endpoints)
 v=X.Endpoints(i); ev=jsondecode(fileread(fullfile(root,v.EvidencePath)));
 rec=jsondecode(fileread(fullfile(root,v.RecordPath))); assert(ev.ExtractionComplete && rec.NativeCompleted);
 s=ev.Steps.PROBE; p=[200*s.Port.RF(:);s.Port.RM(:)]; q=s.CoordinateState.q_dimensionless(:);
 verify(q,v.q(:),0,0); verify(p,v.p_Nmm(:),0,0);
 applied=[200*s.Port.AppliedSpatialForce_N(:);s.Port.AppliedSpatialMoment_Nmm(:)];
 reaction=[200*s.Port.ConstraintRF(:);s.Port.ConstraintRM(:)]; verify(applied+reaction,p);
 p0=[200*v.ReferencePort.RF(:);v.ReferencePort.RM(:)];
 ep(v.CaseID)=struct('q',q,'p',p,'p0',p0,'parent',v.ReferenceEvidenceSHA256);
end
matrices=struct([]); families={'A24','A20MATCH'};
for fi=1:2
 family=families{fi}; K=zeros(6); Kp=K; Km=K;
 for j=1:6
  vp=ep(sprintf('CTJ_%s_C%d_p050',family,j)); vm=ep(sprintf('CTJ_%s_C%d_m050',family,j));
  K(:,j)=(vp.p-vm.p)/(vp.q(j)-vm.q(j)); Kp(:,j)=(vp.p-vp.p0)/vp.q(j); Km(:,j)=(vm.p-vm.p0)/vm.q(j);
 end
 names={'central_half','positive_half','negative_half','symmetric_central_half'}; vals={K,Kp,Km,(K+K')/2};
 for j=1:4, matrices=push(matrices,struct('Family',family,'Name',names{j},'K',vals{j})); end
 if strcmp(family,'A24')
  Kf=zeros(6);
  for j=1:6
   vp=ep(sprintf('CTJ_%s_C%d_p100',family,j)); vm=ep(sprintf('CTJ_%s_C%d_m100',family,j)); Kf(:,j)=(vp.p-vm.p)/(vp.q(j)-vm.q(j));
  end
  matrices=push(matrices,struct('Family',family,'Name','central_full','K',Kf));
 end
end
for i=1:numel(X.Matrices)
 m=X.Matrices(i); verify(getK(matrices,m.Family,m.Name),m.K,1e-6,1e-13);
end
a=5; b=[1,2,3,4,6]; cases=struct([]); components=struct([]); decomp=struct([]); scales=struct([]); diagnostics=struct([]); synthetic=struct([]);
for i=1:numel(matrices)
 m=matrices(i); K=m.K; H=K(b,b); z=H'\K(a,b)'; Ks=K(a,a)-K(a,b)*(H\K(b,a)); K0=getK(matrices,m.Family,'central_half');
 diagnostics=push(diagnostics,struct('Mesh',m.Family,'Matrix',m.Name,'Schur_Nmm',Ks,'Clamped_Nmm',K(a,a),'SchurToClamped',Ks/K(a,a),...
  'ComplementCondition2',cond(H),'NonreciprocityFrobenius',norm(K-K','fro')/norm(K,'fro'),...
  'RelativeToCentralFrobenius',norm(K-K0,'fro')/norm(K0,'fro'),'AdjointNorm',norm(z)));
end
for i=1:numel(X.Pairs)
 pair=X.Pairs(i); v=ep(pair.CaseID); w=ep(pair.MixedID); assert(strcmp(v.parent,w.parent)); verify(v.p0,w.p0,0,0);
 e=v.q-w.q; d=v.p-w.p; alpha=w.q(a); K0=getK(matrices,pair.Family,'central_half');
 Ks0=K0(a,a)-K0(a,b)*(K0(b,b)\K0(b,a)); D=abs(Ks0*alpha); mixedIncrement=w.p(a)-w.p0(a);
 common=struct('CaseID',pair.CaseID,'MixedID',pair.MixedID,'Mesh',pair.Family,'Mode',pair.Mode,'Role',pair.Role,...
  'Amplitude_urad',alpha*1e6,'ParentGroupID',[pair.Family '_LOCK2_' v.parent(1:12)],'ReferenceParentSHA256',v.parent);
 factor=[200;200;200;1;1;1]; dim=d./factor; wm=w.p./factor;
 cases=push(cases,merge(common,struct('WeakError_Nmm',d(a),'WeakErrorPercent',pct(d(a),mixedIncrement),...
  'MixedWeakIncrement_Nmm',mixedIncrement,'SchurActionMagnitude_Nmm',D,'ComplementResidual_Nmm',norm(d(b)),...
  'ResidualPercentOfKsAlpha',pct(norm(d(b)),D),'ForceErrorNorm_N',norm(dim(1:3)),'MomentErrorNorm_Nmm',norm(dim(4:6)),...
  'ForceErrorPercentOfMixedForceNorm',pct(norm(dim(1:3)),norm(wm(1:3))),'FxErrorPercentOfMixed',pct(dim(1),wm(1)),'ControlMismatch_rad',e(a))));
 labels={'Fx','Fy','Fz','Mx','My','Mz'};
 for j=1:6
  unit='N mm'; if j<4, unit='N'; end
  components=push(components,merge(common,struct('Component',labels{j},'ComponentIndex',j,'Unit',unit,...
   'Candidate',v.p(j)/factor(j),'Mixed',w.p(j)/factor(j),'SignedError',d(j)/factor(j),'AbsoluteError',abs(d(j)/factor(j)),...
   'RelativeToMixedPercent',pct(d(j),w.p(j)))));
 end
 for j=1:numel(matrices)
  m=matrices(j); if ~strcmp(m.Family,pair.Family), continue; end
  K=m.K; H=K(b,b); z=H'\K(a,b)'; Ks=K(a,a)-K(a,b)*(H\K(b,a)); eta=d-K*e;
  projection=z'*d(b); control=Ks*e(a); direct=eta(a); projected=-z'*eta(b); closure=d(a)-projection-control-direct-projected;
  verify(d(a),projection+control+direct+projected); cosine=NaN; if norm(d(b))>0, cosine=projection/(norm(z)*norm(d(b))); end
  decomp=push(decomp,merge(common,struct('Matrix',m.Name,'ObservedWeakError_Nmm',d(a),'ProjectedResidual_Nmm',projection,...
   'ControlMismatch_Nmm',control,'DefectDirect_Nmm',direct,'DefectProjected_Nmm',projected,'DefectTotal_Nmm',direct+projected,...
   'Closure_Nmm',closure,'ProjectionDiscrepancyPercent',pct(projection+control-d(a),d(a)),'ProjectionCosine',cosine,...
   'EtaNorm_Nmm',norm(eta),'StateErrorNorm',norm(e(b)),'Schur_Nmm',Ks)));
  if ~strcmp(m.Name,'central_half'), continue; end
  for L=cfg.ScaleLengths_mm(:)'
   T=diag([200/L,200/L,200/L,1,1,1]); Ti=diag([L/200,L/200,L/200,1,1,1]); Kl=Ti'*K*Ti; dl=Ti'*d; Hl=Kl(b,b); zl=Hl'\Kl(a,b)';
   pl=zl'*dl(b); Tb=T(b,b); covariant=sqrt(dl(b)'*(Tb*Tb')*dl(b)); verify(pl,projection); verify(covariant,norm(d(b)));
   scales=push(scales,merge(common,struct('ScaleLength_mm',L,'EuclideanResidual_Nmm',norm(dl(b)),...
    'ResidualPercentOfKsAlpha',pct(norm(dl(b)),D),'CovariantResidual_Nmm',covariant,'CovariantResidualPercentOfKsAlpha',pct(covariant,D),...
    'ProjectedResidual_Nmm',pl,'ProjectionDrift_Nmm',pl-projection,'ComplementCondition2',cond(Hl))));
  end
 end
end
for fi=1:2
 family=families{fi}; K=getK(matrices,family,'central_half'); H=K(b,b); z=H'\K(a,b)'; u=z/norm(z); [~,idx]=min(abs(u)); basis=zeros(5,1); basis(idx)=1;
 v=basis-u*(u'*basis); v=v/norm(v); radius=cfg.SyntheticResidualNorm_Nmm;
 for angle=cfg.SyntheticAngles_deg(:)'
  residual=radius*(cosd(angle)*u+sind(angle)*v); state=H\residual; actual=K(a,b)*state; expected=radius*norm(z)*cosd(angle);
  verify(norm(residual),radius); verify(actual,expected);
  synthetic=push(synthetic,struct('Mesh',family,'Synthetic',true,'Meaning','fixed_chord_linear_construction_not_FE','Angle_deg',angle,...
   'ResidualNorm_Nmm',norm(residual),'ProjectionCosine',cosd(angle),'TargetError_Nmm',actual,'ExpectedTargetError_Nmm',expected,...
   'StateErrorNorm',norm(state),'DeltaFx_N',residual(1)/200,'DeltaFy_N',residual(2)/200,'DeltaFz_N',residual(3)/200,...
   'DeltaMx_Nmm',residual(4),'DeltaMz_Nmm',residual(5)));
 end
end
improvement=struct([]);
for i=1:numel(cases)
 r0=cases(i); if ~strcmp(r0.Mode,'B0') || ~strcmp(r0.Role,'primary'), continue; end
 ids=find(strcmp({cases.Mesh},r0.Mesh)&strcmp({cases.Mode},'B1')&abs([cases.Amplitude_urad]-r0.Amplitude_urad)<1e-6); assert(isscalar(ids)); r1=cases(ids);
 improvement=push(improvement,struct('Mesh',r0.Mesh,'Amplitude_urad',r0.Amplitude_urad,'B0WeakError_Nmm',r0.WeakError_Nmm,...
  'B1WeakError_Nmm',r1.WeakError_Nmm,'B0ResidualPercent',r0.ResidualPercentOfKsAlpha,'B1ResidualPercent',r1.ResidualPercentOfKsAlpha,...
  'WeakAbsoluteErrorRatioB1ToB0',abs(r1.WeakError_Nmm)/abs(r0.WeakError_Nmm),...
  'ResidualRatioB1ToB0',r1.ComplementResidual_Nmm/r0.ComplementResidual_Nmm,'WeakOutputImproved',abs(r1.WeakError_Nmm)<=abs(r0.WeakError_Nmm)));
end
names={'local_case_metrics','local_component_errors','local_projection_decomposition','normalization_sensitivity','matrix_diagnostics','synthetic_alignment','b0_b1_comparison'};
tables={cases,components,decomp,scales,diagnostics,synthetic,improvement}; outputFiles=struct([]);
for i=1:numel(names)
 name=[names{i} '.csv']; path=fullfile(out,name); writetable(struct2table(tables{i}),path,'Encoding','UTF-8'); outputFiles=push(outputFiles,struct('Name',name,'SHA256',sha(path)));
end
report=struct('Version',cfg.Version,'ExecutedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss')),...
 'CacheKey',versionKey,'MATLABVersion',version,'MATLABExecution',true,'NewFESolves',0,'EndpointCount',ep.Count,...
 'PrimaryPairs',sum(strcmp({cases.Role},'primary')),'ControlPairs',sum(strcmp({cases.Role},'control')),...
 'IndependentPhysicalSpecimens',0,'SourceHashesChecked',numel(bindings)+3,'Checks',checks,'AllChecksPassed',true,...
 'MaximumIdentityClosure_Nmm',max(abs([decomp.Closure_Nmm])),'MaximumScaleProjectionDrift_Nmm',max(abs([scales.ProjectionDrift_Nmm])),...
 'ElapsedSeconds',toc(timer),'OutputFiles',outputFiles,'Interpretation','Archived-point reanalysis of action discrepancies. A20MATCH changes both the mesh and assembly preload.');
writeJSON(summaryPath,report); writeJSON(fullfile(out,'source_bindings.json'),bindings);
save(fullfile(out,'local_results.mat'),'cfg','matrices','tables','report','bindings'); disp(report);
 function verify(got,want,atol,rtol)
  if nargin<3, atol=cfg.ImplementationAbsoluteTolerance_Nmm; end; if nargin<4, rtol=cfg.ImplementationRelativeTolerance; end
  assert(all(abs(got(:)-want(:))<=atol+rtol*abs(want(:))),'Implementation consistency check failed'); checks=checks+1;
 end
end
function K=getK(M,f,n), id=find(strcmp({M.Family},f)&strcmp({M.Name},n)); assert(isscalar(id)); K=M(id).K; end
function x=push(x,row), if isempty(x),x=row;else,x(end+1)=row;end;end
function a=merge(a,b), fields=fieldnames(b);for i=1:numel(fields),a.(fields{i})=b.(fields{i});end;end
function p=pct(a,b), if b==0,p=NaN;else,p=100*abs(a)/abs(b);end;end
function writeJSON(p,x), f=fopen(p,'w','n','UTF-8');assert(f>=0);c=onCleanup(@()fclose(f));fprintf(f,'%s',jsonencode(x,'PrettyPrint',true));end
function h=sha(p)
md=java.security.MessageDigest.getInstance('SHA-256'); f=fopen(p,'rb'); assert(f>=0); c=onCleanup(@()fclose(f));
while true,bytes=fread(f,1048576,'*uint8');if isempty(bytes),break;end;md.update(bytes);end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function h=shaText(s)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(s,'UTF-8'));h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

function data=rt_prepare_inputs(plan,out,inputRoot)
snap=fullfile(out,'archive_inputs.mat');
if iscell(plan.Sources),sources=plan.Sources;else,sources=num2cell(plan.Sources);end
for k=1:numel(sources),s=sources{k};assert(strcmp(rt_hash(fullfile(inputRoot,s.Path)),s.SHA256),'Source changed: %s',s.Path);end
data=struct();data.Cases=cell(4,1);
book='';kernel='';for k=1:numel(sources),s=sources{k};if isfield(s,'Role')&&strcmp(s.Role,'MarkovWorkbook'),book=fullfile(inputRoot,s.Path);end;if isfield(s,'Role')&&strcmp(s.Role,'FrozenKernel'),kernel=s.Path;end;end
for k=1:4
 s=sources{k};z=load(fullfile(inputRoot,s.Path),'analysis');a=z.analysis;
 cfg=a.Config.Fatigue;assert(strcmp(cfg.SNConvention,'continuous-intersection')&&~cfg.CompressiveMeanCorrection);
 c=struct('CaseID',s.CaseID,'Forces',a.Fatigue.SignedLocalEndForcePerNmm,'Directions',a.Fatigue.MyDirections_deg,...
   'Class',a.Model.Elements.MemberClass,'OriginalElementID',a.Model.Elements.OriginalElementID,...
   'Sections',a.Sections(a.SectionID(a.Model.Elements.GroupID),:),'EnvelopeMy',a.Fatigue.TransferMy_MPa_per_Nmm,...
   'EnvelopeMz',a.Fatigue.TransferMz_MPa_per_Nmm,'ArchivedEnvelopeIndex',a.Fatigue.MemberTotalDamage,...
   'Config',cfg,'SourceSHA256',s.SHA256);
 data.Cases{k}=c;
 if k==1
  for field={'My','Mz'}
   role=field{1};raw=readmatrix(book,'Sheet',cfg.([role,'Sheet']),'Range','A2:DY130');assert(isequal(size(raw),[129,129]));
   counts=raw(2:end,2:end);[i,j]=find(counts>0);means=raw(2:end,1);ranges=raw(1,2:end).';
   data.(role)=struct('Mean_Nmm',means(i)*1e6,'Amplitude_Nmm',ranges(j)*1e6,'Cycles',counts(sub2ind(size(counts),i,j)));
  end
 end
end
data.FrozenKernel=kernel;data.Sources=plan.Sources;save(snap,'data','-v7.3');
rt_json(fullfile(out,'input_snapshot.json'),struct('Path','archive_inputs.mat','SHA256',rt_hash(snap),'Meaning','Read-only extraction of solved unit-load coefficients; no structural solve.','Sources',{plan.Sources}));
end

function registry=fatigue_extra_figures(stageRoot,cfg)
out=fullfile(stageRoot,'06_figures','matlab');if ~isfolder(out),mkdir(out);end
colors=[0,114,178;213,94,0;0,158,115;204,121,167;230,159,0]/255;registry=struct([]);
local=fullfile(stageRoot,'03_local_only','attribution');res=fullfile(stageRoot,'05_results','formal');
f1=fullfile(local,'attribution_summary.csv');f2=fullfile(local,'correction_attribution.csv');
A=readData(f1);R=readData(f2);a=A(A.Mesh=="A20MATCH"&A.Matrix=="central_half"&A.Role=="primary",:);
r=R(R.Mesh=="A20MATCH"&R.Matrix=="central_half",:);amps=[100,-100];
[fig,layout]=canvas('Goal-error reversals: projection and cancellation',3);
ax=nexttile(layout,1);hold(ax,'on');keys={'ResidualRatio','AbsCosineRatio','AbsProjectionRatio','AbsObservedRatio'};
for j=1:2
    row=r(abs(r.Amplitude_urad-amps(j))<1e-5,:);assert(height(row)==1);v=zeros(1,4);
    for k=1:4,v(k)=row.(keys{k});end
    semilogy(ax,1:4,v,'-o','Color',colors(j,:),'DisplayName',sprintf('%+d microrad',amps(j)),'MarkerSize',3);
end
set(ax,'YScale','log');xticks(ax,1:4);xticklabels(ax,{'Norm','|cos angle|','|Projection|','|Goal error|'});
yline(ax,1,'k:','HandleVisibility','off');ylabel(ax,'B1 / B0 ratio');style(ax,'a  Magnitude and direction');legend(ax,'Location','northoutside','Box','off');
for j=1:2
    ax=nexttile(layout,j+1);v=zeros(3,2);
    for mode=1:2
        label=["B0","B1"];row=a(a.Mode==label(mode)&abs(a.Amplitude_urad-amps(j))<1e-5,:);assert(height(row)==1);
        v(:,mode)=[row.Projection_Nmm;row.Defect_Nmm;row.Observed_Nmm];
    end
    b=bar(ax,v,'grouped');for k=1:2,b(k).FaceColor=colors(k,:);end
    xticks(ax,1:3);xticklabels(ax,{'Projection','Defect','Observed'});ylabel(ax,'Signed error (N mm)');
    style(ax,sprintf('%c  Signed balance at %+d microrad','a'+j,amps(j)));legend(ax,{'B0','B1'},'Location','northoutside','Box','off');
end
ax=nexttile(layout,4);hold(ax,'on');
for j=1:2
    row=r(abs(r.Amplitude_urad-amps(j))<1e-5,:);plot(ax,[0,1],[row.CancellationB0,row.CancellationB1],'-o','Color',colors(j,:),'MarkerSize',3);
end
xticks(ax,[0,1]);xticklabels(ax,{'B0','B1'});ylim(ax,[0,1]);ylabel(ax,'Cancellation fraction');style(ax,'d  Cancellation is lost');
variants=["central_half","positive_half","negative_half","symmetric_central_half"];
for p=1:2
    ax=nexttile(layout,p+4);hold(ax,'on');keys={'AbsDefectRatio','AbsProjectionRatio'};
    for j=1:2
        v=zeros(4,1);
        for k=1:4,row=R(R.Mesh=="A20MATCH"&R.Matrix==variants(k)&abs(R.Amplitude_urad-amps(j))<1e-5,:);assert(height(row)==1);v(k)=row.(keys{p});end
        plot(ax,1:4,v,'-o','Color',colors(j,:),'MarkerSize',3);
    end
    if p==1,set(ax,'YScale','log');style(ax,'e  Defect decreases for all chords');else,style(ax,'f  Projection need not decrease');end
    xticks(ax,1:4);xticklabels(ax,{'Central','Positive','Negative','Symmetric'});xtickangle(ax,15);ylabel(ax,'B1 / B0 absolute ratio');
end
registry=append(registry,deliver(fig,out,'Figure10_goal_error_attribution',{f1,f2},stageRoot,cfg));
f1=fullfile(res,'core_cost_summary.csv');f2=fullfile(res,'core_cost_repeats.csv');f3=fullfile(res,'core_optimization_equivalence.csv');
C=readData(f1);T=readData(f2);O=readData(f3);methods=["direct","prediction","screened"];
[fig,layout]=canvas('Measured computation cost and kernel optimization',2);
cohorts=["regression","new_numerical_audit"];
for p=1:2
    ax=nexttile(layout,p);med=zeros(3,1);lo=med;hi=med;
    for j=1:3,row=C(C.Cohort==cohorts(p)&C.Method==methods(j),:);assert(height(row)==1);med(j)=row.MedianOnline_seconds;lo(j)=row.MinOnline_seconds;hi(j)=row.MaxOnline_seconds;end
    b=bar(ax,med);b.FaceColor='flat';b.CData=colors(1:3,:);hold(ax,'on');errorbar(ax,1:3,med,med-lo,hi-med,'k.','LineWidth',.7);
    xticks(ax,1:3);xticklabels(ax,{'Direct','First order','Bounded'});ylabel(ax,'Full cohort online time (s)');
    style(ax,sprintf('%c  %s','a'+p-1,strrep(cohorts(p),'_',' ')));
end
ax=nexttile(layout,3);v=zeros(3,5);keys={'Kernel_seconds','Linear_seconds','Bound_seconds','Fallback_seconds'};
for j=1:3
    row=T(T.Cohort=="new_numerical_audit"&T.Method==methods(j),:);total=sum(row.Online_seconds);
    for k=1:4,v(j,k)=sum(row.(keys{k}))/total;end
    v(j,5)=max(0,1-sum(v(j,1:4)));
end
b=bar(ax,v,'stacked');for j=1:5,b(j).FaceColor=colors(j,:);end
xticks(ax,1:3);xticklabels(ax,{'Direct','First order','Bounded'});ylabel(ax,'Fraction of online time');ylim(ax,[0,1]);
legend(ax,{'Kernel','Linear','Bounds','Fallback','Other'},'Location','northoutside','NumColumns',3,'Box','off');style(ax,'c  Spectrum evaluation is the bottleneck');
ax=nexttile(layout,4);plot(ax,1:height(O),O.Speedup,'o','Color',colors(3,:),'MarkerSize',4);yline(ax,1,'k:');
xlabel(ax,'Kernel / interval comparison');ylabel(ax,'Reference / optimized runtime');style(ax,'d  Local optimization, equal numerical values');
registry=append(registry,deliver(fig,out,'Figure11_cost_and_optimization',{f1,f2,f3},stageRoot,cfg));
f1=fullfile(res,'core_parameter_sensitivity_summary.csv');f2=fullfile(res,'core_parameter_sensitivity_members.csv');
S=readData(f1);M=readData(f2);cases=unique(S.CaseID,'stable');
scenarios=["S_corr_x0.8","S_corr_x1.0","S_corr_x1.2","S_corr_x1.5","range_only_same_archived_point"];
[fig,layout]=canvas('Inherited correction-scale sensitivity',2);ratios=zeros(5,numel(cases));tight=ratios;counts=zeros(5,1);
for c=1:numel(cases)
    base=S.SignedMaxAtArchivedPoints(S.CaseID==cases(c)&S.Scenario=="S_corr_x1.0");assert(isscalar(base));
    for j=1:5
        row=S(S.CaseID==cases(c)&S.Scenario==scenarios(j),:);assert(height(row)==1);
        ratios(j,c)=row.SignedMaxAtArchivedPoints/base;tight(j,c)=100*(row.UpperMax/row.SignedMaxAtArchivedPoints-1);counts(j)=counts(j)+row.PositiveEnvelopeBelowSigned;
    end
end
ax=nexttile(layout,1);hold(ax,'on');for c=1:numel(cases),plot(ax,1:5,ratios(:,c),'-o','Color',colors(c,:),'MarkerSize',3);end
scenarioAxis(ax);ylabel(ax,'Index / inherited index');style(ax,'a  Maximum over fixed archived points');
ax=nexttile(layout,2);hold(ax,'on');
for c=1:numel(cases),values=sort(M.SignedRatioToNominal(M.CaseID==cases(c)&M.Scenario=="S_corr_x0.8"));stairs(ax,values,(1:numel(values))/numel(values),'Color',colors(c,:));end
xlabel(ax,'Index ratio at correction scale 276 MPa');ylabel(ax,'Fraction of dependent rows');style(ax,'b  Memberwise sensitivity is heterogeneous');
ax=nexttile(layout,3);bar(ax,counts,'FaceColor',colors(2,:));scenarioAxis(ax);ylabel(ax,'Positive-envelope counterexamples');style(ax,'c  Removing mean correction removes reversals');
ax=nexttile(layout,4);hold(ax,'on');for c=1:numel(cases),plot(ax,1:5,tight(:,c),'-o','Color',colors(c,:),'MarkerSize',3);end
scenarioAxis(ax);ylabel(ax,'Maximum-index upper excess (%)');style(ax,'d  Bounds remain conditional');
registry=append(registry,deliver(fig,out,'Figure12_correction_scale_sensitivity',{f1,f2},stageRoot,cfg));
f1=fullfile(stageRoot,'01_scientific_audit','elasticity_decomposition.csv');E=readData(f1);
[fig,layout]=canvas('S-N branch weighting and mean-correction elasticity',2);channels=["My","Mz"];
ax=nexttile(layout,1);hold(ax,'on');
for c=1:2
    row=E(E.Channel==channels(c)&E.Variant=="original",:);plot(ax,row.CoefficientFactor,row.ElasticityA,'-','Color',colors(c,:));plot(ax,row.CoefficientFactor,row.SNElasticity,'--','Color',colors(c,:));
end
xlabel(ax,'Coefficient / archived coefficient');ylabel(ax,'Logarithmic index elasticity');style(ax,'a  Total (solid) and S-N base (dashed)');
ax=nexttile(layout,2);hold(ax,'on');for c=1:2,row=E(E.Channel==channels(c)&E.Variant=="original",:);plot(ax,row.CoefficientFactor,row.MeanAmplification,'Color',colors(c,:));end
xlabel(ax,'Coefficient / archived coefficient');ylabel(ax,'Mean-correction contribution');style(ax,'b  Mean correction adds a smaller increment');
ax=nexttile(layout,3);hold(ax,'on');variants=["original","zero_mean"];
for c=1:2,row=E(E.Channel=="Mz"&E.Variant==variants(c),:);plot(ax,row.CoefficientFactor,row.AboveKneeDamageFraction,'Color',colors(c,:),'DisplayName',variants(c));end
xlabel(ax,'Coefficient / archived coefficient');ylabel(ax,'Damage fraction above S-N knee');style(ax,'c  Branch migration changes the base');legend(ax,'Location','northoutside','Box','off');
ax=nexttile(layout,4);hold(ax,'on');x=unique(E.CoefficientFactor);keys={'DerivativeAbsoluteErrorA','DerivativeAbsoluteErrorS'};
for c=1:2,v=zeros(size(x));for j=1:numel(x),v(j)=max(E.(keys{c})(E.CoefficientFactor==x(j)));end;plot(ax,x,v,'.','Color',colors(c,:));end
xlabel(ax,'Coefficient / archived coefficient');ylabel(ax,'Absolute analytic / FD discrepancy');style(ax,'d  Independent central-difference check');
registry=append(registry,deliver(fig,out,'Figure13_elasticity_mechanism',{f1,fullfile(stageRoot,'01_scientific_audit','elasticity_validation.json')},stageRoot,cfg));
end
function scenarioAxis(ax)
xticks(ax,1:5);xticklabels(ax,{'0.8','1.0','1.2','1.5','Off'});xlabel(ax,'Correction scale / 345 MPa (or off)');
end
function T=readData(file),T=readtable(file,'TextType','string','VariableNamingRule','preserve');end
function [fig,layout]=canvas(name,rows)
height=7*rows;fig=figure('Visible','off','Color','white','Name',name,'Units','centimeters','Position',[2,2,18.4,height], ...
    'PaperUnits','centimeters','PaperSize',[18.4,height],'PaperPosition',[0,0,18.4,height]);layout=tiledlayout(fig,rows,2,'TileSpacing','compact','Padding','compact');
end
function style(ax,name)
set(ax,'FontName','Times New Roman','FontSize',8,'LineWidth',.7,'TickDir','out','Box','off');title(ax,name,'FontName','Times New Roman','FontSize',8.5,'FontWeight','bold','Interpreter','none');
end
function row=deliver(fig,out,id,sources,stageRoot,cfg)
cleanup=onCleanup(@()close(fig));folder=fullfile(out,id);if ~isfolder(folder),mkdir(folder);end
objects=findall(fig,'-property','FontName');set(objects,'FontName','Times New Roman');records=struct([]);
for i=1:numel(sources)
    [~,name,ext]=fileparts(sources{i});copyfile(sources{i},fullfile(folder,[name ext]));
    records=append(records,struct('Source',sources{i},'SHA256',sha(sources{i}),'AnalysisRuntime','Python Fatigue analysis; plotting does not change analysis provenance'));
end
sourceCaption=fullfile(stageRoot,'06_figures',id,'caption.md');assert(isfile(sourceCaption),'Fatigue:Caption','Missing reviewed scientific caption.');
copyfile(sourceCaption,fullfile(folder,'caption.md'));
savefig(fig,fullfile(folder,[id '.fig']));exportgraphics(fig,fullfile(folder,[id '.pdf']),'ContentType','vector');print(fig,fullfile(folder,[id '.svg']),'-dsvg');
exportgraphics(fig,fullfile(folder,[id '.png']),'Resolution',300);
fatigue_write_json(fullfile(folder,'provenance.json'),struct('Protocol',cfg.version,'Figure',id,'MATLABExecution',true, ...
    'RenderingRuntime',version,'Sources',records,'CaptionSHA256',sha(sourceCaption),'VisualQA','Pending actual render-and-review after MATLAB export'));
position=get(fig,'Position');row=struct('Figure',id,'NativeSource',[id '.fig'],'PDF',[id '.pdf'],'SVG',[id '.svg'], ...
    'CanvasWidth_cm',position(3),'CanvasHeight_cm',position(4),'Panels',numel(findall(fig,'Type','axes')),'QAStatus','Pending actual visual inspection');
end
function s=append(s,item),if isempty(s),s=item;else,s(end+1)=item;end,end
function value=sha(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(b);end
value=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

function report = fatigue_figures(stageRoot,cfg)
if nargin < 1 || isempty(stageRoot)
    stageRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
if nargin < 2 || isempty(cfg)
    cfg = jsondecode(fileread(fullfile(stageRoot,'02_protocol','protocol.json')));
end
timer = tic;
out = fullfile(stageRoot,'06_figures','matlab');
if ~isfolder(out), mkdir(out); end
palette = [0,114,178;213,94,0;0,158,115;204,121,167;230,159,0]/255;
[globalPath,globalRuntime] = chooseGlobal(stageRoot,'archive_summary.csv','archive_run.json');
[memberPath,memberRuntime] = chooseGlobal(stageRoot,'archive_member_analysis.csv','archive_run.json');
[casesPath,benchmarkRuntime] = chooseBenchmark(stageRoot,'cases');
[summaryPath,summaryRuntime] = chooseBenchmark(stageRoot,'summary');
[localPath,localRuntime] = chooseLocal(stageRoot,'local_case_metrics.csv');
[comparisonPath,comparisonRuntime] = chooseLocal(stageRoot,'b0_b1_comparison.csv');
[normalizationPath,normalizationRuntime] = chooseLocal(stageRoot,'normalization_sensitivity.csv');
[decompositionPath,decompositionRuntime] = chooseLocal(stageRoot,'local_projection_decomposition.csv');
[alignmentPath,alignmentRuntime] = chooseLocal(stageRoot,'synthetic_alignment.csv');
[matrixPath,matrixRuntime] = chooseLocal(stageRoot,'matrix_diagnostics.csv');
binsPath = fullfile(stageRoot,'05_results','formal','spectra_bins.csv');
budgetPath = fullfile(fileparts(stageRoot),'scalar_analysis','06_figures','Figure06_conditional_budget','margin_pilot_curves.csv');
budgetJson = fullfile(fileparts(stageRoot),'scalar_analysis','06_figures','Figure06_conditional_budget','margin_pilot_results.json');
A = readData(globalPath); M = readData(memberPath); B = readData(binsPath);
C = readData(casesPath); Q = readData(summaryPath); L = readData(localPath);
R = readData(comparisonPath); N = readData(normalizationPath); D = readData(decompositionPath);
Y = readData(alignmentPath); K = readData(matrixPath); Z = readData(budgetPath);
budget = jsondecode(fileread(budgetJson));
registry = struct([]);
[flow,flowCaption]=fatigue_flow_figure();
registry=append(registry,deliver(flow,out,'Figure01_method_flow',flowCaption, ...
    {fullfile(stageRoot,'02_protocol','protocol.json')},{'Fatigue analysis scientific protocol'},cfg));
[fig,layout] = canvas('Marginal spectra and archived tower indices');
channels = ["My","Mz"];
climits = [min(log10(B.Count)),max(log10(B.Count))];
for c = 1:2
    ax = nexttile(layout,c); keep = B.Channel == channels(c);
    scatter(ax,B.Mean_Nmm(keep)/1e9,B.Range_Nmm(keep)/1e9,6,log10(B.Count(keep)),'filled');
    colormap(ax,scientificMap()); clim(ax,climits); colorbar(ax);
    style(ax); xlabel(ax,'Mean moment (MN m)'); ylabel(ax,'Moment range (MN m)');
    panel(ax,char('a'+c-1),sprintf('%s: log_{10} cycle count',channels(c)));
end
ax = nexttile(layout,3); r = A(A.Spectrum=="original",:);
[~,ix] = sort(caseRank(r.CaseID)); r = r(ix,:);
bars = bar(ax,[r.PositiveEnvelopeMax,r.SignedMax,r.UpperMax],'grouped');
for j=1:3, bars(j).FaceColor=palette(j,:); end
xticks(ax,1:height(r)); xticklabels(ax,caseLabels(r.CaseID)); xtickangle(ax,20);
ylabel(ax,'Maximum nominal index'); style(ax); panel(ax,'c','Original marginal spectra');
legend(ax,{'Positive envelope','Signed point','Sign-complete bound'},'Location','northoutside','NumColumns',1,'Box','off');
ax = nexttile(layout,4); hold(ax,'on'); r = M(M.Spectrum=="original",:);
ids = unique(r.CaseID,'stable'); maxValue = max([r.Signed;r.PositiveEnvelope]);
plot(ax,[0,maxValue],[0,maxValue],'-','Color',[.35,.35,.35],'LineWidth',.7,'HandleVisibility','off');
for j=1:numel(ids)
    keep=r.CaseID==ids(j); scatter(ax,r.Signed(keep),r.PositiveEnvelope(keep),8,palette(j,:),'filled','DisplayName',caseLabels(ids(j)));
end
axis(ax,'equal'); style(ax); xlabel(ax,'Signed index at archived point'); ylabel(ax,'Positive-envelope index');
panel(ax,'d','Dependent memberwise comparisons');
caption = ['Marginal spectra and archived nominal fatigue indices. (a,b) Positive-count bins in the two separate moment spectra; joint phase and cycle order are unavailable. ' ...
    '(c) Maximum indices for four inherited tower release schemes. (d) Memberwise positive-envelope and signed-point indices; the diagonal denotes equality. ' ...
    'Points share structures and input spectra and are not independent experiments. The sign-complete bound is conditional on the supplied linear coefficient envelopes.'];
registry = append(registry,deliver(fig,out,'Figure02_spectra_and_tower',caption, ...
    {binsPath,globalPath,memberPath},{'Portable real-spectrum bins',globalRuntime,memberRuntime},cfg));
[fig,layout] = canvas('Local endpoint accuracy and normalization');
primary = L(L.Role=="primary",:);
ax=nexttile(layout,1); groupedLines(ax,primary,'WeakErrorPercent',palette,true);
ylabel(ax,'Absolute weak-output error (%)'); xlabel(ax,'Controlled rotation (\murad)'); panel(ax,'a','Matched direct endpoints');
ax=nexttile(layout,2); groupedLines(ax,primary,'ResidualPercentOfKsAlpha',palette,true);
ylabel(ax,'Complement norm / |K_s\alpha| (%)'); xlabel(ax,'Controlled rotation (\murad)'); panel(ax,'b','Residual under the 200 mm scale');
ax=nexttile(layout,3); t=R(R.Mesh=="A20MATCH",:); [~,ix]=sort(t.Amplitude_urad);t=t(ix,:);
bars=bar(ax,[abs(t.B0WeakError_Nmm),abs(t.B1WeakError_Nmm)],'grouped');
bars(1).FaceColor=palette(1,:);bars(2).FaceColor=palette(2,:);
xticks(ax,1:height(t));xticklabels(ax,compose('%+.0f',t.Amplitude_urad));
style(ax);xlabel(ax,'A20MATCH rotation (\murad)');ylabel(ax,'Absolute weak-output error (N mm)');
legend(ax,{'Frozen B0','One update B1'},'Location','northoutside','Box','off');panel(ax,'c','Retained output-worsening cases');
ax=nexttile(layout,4); keep=N.Mesh=="A24" & N.Mode=="B0" & abs(N.Amplitude_urad+200)<1e-6;
t=N(keep,:);[~,ix]=sort(t.ScaleLength_mm);t=t(ix,:);
loglog(ax,t.ScaleLength_mm,t.EuclideanResidual_Nmm,'-o','Color',palette(1,:),'MarkerSize',3);hold(ax,'on');
loglog(ax,t.ScaleLength_mm,t.CovariantResidual_Nmm,'--s','Color',palette(2,:),'MarkerSize',3);
style(ax);xlabel(ax,'Reference length (mm)');ylabel(ax,'Residual measure (N mm)');
legend(ax,{'Euclidean','Covariant to 200 mm'},'Location','northoutside','Box','off');panel(ax,'d','Same physical endpoint, changed coordinates');
caption = ['Local endpoint errors and coordinate scaling. (a,b) Weak-output errors and complementary residual norms use the same candidate–mixed endpoint pairs. ' ...
    '(c) A20MATCH cases in which a frozen-matrix update reduces the residual while increasing the small weak-output error. ' ...
    '(d) Re-expression of one A24 endpoint under different reference lengths changes the Euclidean residual norm while the covariant norm is invariant. ' ...
    'A20MATCH changes both the mesh and assembly state. Percentages quantify the compared endpoint responses.'];
registry=append(registry,deliver(fig,out,'Figure03_local_goal_accuracy',caption, ...
    {localPath,comparisonPath,normalizationPath},{localRuntime,comparisonRuntime,normalizationRuntime},cfg));
[fig,layout]=canvas('Target projection and boundary-condition effects');
ax=nexttile(layout,1);keep=D.Matrix=="central_half" & D.Role=="primary";t=D(keep,:);hold(ax,'on');
v=[t.ObservedWeakError_Nmm;t.ProjectedResidual_Nmm];limits=[min(v),max(v)];
plot(ax,limits,limits,'-','Color',[.4,.4,.4],'HandleVisibility','off');
for j=1:2
    mode=["B0","B1"];selected=t.Mode==mode(j);
    scatter(ax,t.ObservedWeakError_Nmm(selected),t.ProjectedResidual_Nmm(selected),18,palette(j,:),'filled','DisplayName',mode(j));
end
style(ax);xlabel(ax,'Observed weak-output error (N mm)');ylabel(ax,'Projected residual (N mm)');
legend(ax,'Location','northoutside','Box','off');panel(ax,'a','Projection alone is not an exact predictor');
ax=nexttile(layout,2);keep=D.Mesh=="A24" & D.Matrix=="central_half" & D.Role=="primary" & abs(D.Amplitude_urad+200)<1e-6;
t=D(keep,:);[~,ix]=sort(t.Mode);t=t(ix,:);
bars=bar(ax,[t.ProjectedResidual_Nmm,t.DefectTotal_Nmm,t.ControlMismatch_Nmm],'stacked');
for j=1:3,bars(j).FaceColor=palette(j,:);end
hold(ax,'on');plot(ax,1:height(t),t.ObservedWeakError_Nmm,'kd','MarkerFaceColor','w','MarkerSize',4);
style(ax);xticks(ax,1:height(t));xticklabels(ax,t.Mode);ylabel(ax,'Signed contribution (N mm)');
legend(ax,{'Projection','Matrix defect','Control mismatch','Observed'},'Location','northoutside','NumColumns',2,'Box','off');panel(ax,'b','A24, -200 \murad: full identity');
ax=nexttile(layout,3);hold(ax,'on');families=unique(Y.Mesh,'stable');
for j=1:numel(families)
    t=Y(Y.Mesh==families(j),:);[~,ix]=sort(t.Angle_deg);t=t(ix,:);
    plot(ax,t.Angle_deg,t.TargetError_Nmm,'-o','Color',palette(j,:),'MarkerSize',3,'DisplayName',families(j));
end
style(ax);xlabel(ax,'Residual–adjoint angle (degrees)');ylabel(ax,'Constructed target error (N mm)');
legend(ax,'Location','northoutside','Box','off');panel(ax,'c','Synthetic equal-norm residuals');
ax=nexttile(layout,4);t=K(K.Matrix=="central_half",:);
bars=bar(ax,[t.Clamped_Nmm,t.Schur_Nmm]/1e6,'grouped');bars(1).FaceColor=palette(1,:);bars(2).FaceColor=palette(2,:);
xticks(ax,1:height(t));xticklabels(ax,t.Mesh);style(ax);ylabel(ax,'Chord stiffness (MN mm)');
legend(ax,{'Clamped complement','Held-action complement'},'Location','northoutside','Box','off');panel(ax,'d','Boundary-condition contrast');
caption=['Target projection and local model interpretation. (a) Projected complementary residual against the observed weak-output error. ' ...
    '(b) Projection, control mismatch and matrix-defect terms close the observed endpoint identity; the defect is computed using the direct endpoint and is not an available online estimator. ' ...
    '(c) Fixed-chord algebraic residual constructions with identical norms but varying alignment; these are not additional finite-element observations. ' ...
    '(d) Clamped and held-action chord stiffnesses refer to different complementary boundary conditions, not interchangeable universal joint springs.'];
registry=append(registry,deliver(fig,out,'Figure04_projection_and_mechanism',caption, ...
    {decompositionPath,alignmentPath,matrixPath},{decompositionRuntime,alignmentRuntime,matrixRuntime},cfg));
[fig,layout]=canvas('Controlled SPD screening benchmark');
t=C(C.Cohort=="new_numerical_audit",:);ax=nexttile(layout,1);
scatter(ax,t.Reference,t.FirstOrderPrediction,20,t.Rho,'filled');hold(ax,'on');
v=[t.Reference;t.FirstOrderPrediction];plot(ax,[min(v),max(v)],[min(v),max(v)],'k-','LineWidth',.7);
xline(ax,cfg.threshold,'--','Color',palette(2,:));yline(ax,cfg.threshold,'--','Color',palette(2,:));
colormap(ax,scientificMap());cb=colorbar(ax);cb.Label.String='Perturbation norm';
style(ax);xlabel(ax,'Direct nominal index');ylabel(ax,'Unbounded first-order prediction');panel(ax,'a','Four new synthetic audit families');
ax=nexttile(layout,2);rhos=unique(t.Rho);medianError=zeros(size(rhos));maximumError=medianError;
for j=1:numel(rhos)
    values=100*t.PredictionRelativeError(t.Rho==rhos(j));medianError(j)=median(values);maximumError(j)=max(values);
end
semilogy(ax,rhos,maximumError,'-o','Color',palette(2,:),'MarkerSize',3);hold(ax,'on');
semilogy(ax,rhos,medianError,'--s','Color',palette(1,:),'MarkerSize',3);style(ax);
xlabel(ax,'Perturbation spectral norm');ylabel(ax,'First-order index error (%)');
legend(ax,{'Maximum across cases','Median across cases'},'Location','northoutside','Box','off');panel(ax,'b','Dependent deterministic cases');
ax=nexttile(layout,3);orders=0:cfg.controlled_benchmark.maximum_series_order;counts=zeros(numel(orders),2);
roles=["regression","new_numerical_audit"];
for j=1:2
    for k=1:numel(orders),counts(k,j)=sum(C.Cohort==roles(j) & C.LastOrder==orders(k));end
end
bars=bar(ax,orders,counts,'grouped');bars(1).FaceColor=palette(1,:);bars(2).FaceColor=palette(2,:);
style(ax);xlabel(ax,'Last evaluated series order');ylabel(ax,'Number of cases');
legend(ax,cellstr(roles),'Location','northoutside','Box','off');panel(ax,'c','Refinement order, including any fallback');
ax=nexttile(layout,4);
if ismember('DirectTotal_seconds',Q.Properties.VariableNames)
    cost=[Q.DirectTotal_seconds,Q.PredictionTotal_seconds,Q.CertifiedTotal_seconds];costLabels=Q.Cohort;
else
    costPath=fullfile(stageRoot,'05_results','formal','core_cost_summary.csv');costTable=readData(costPath);
    costLabels=unique(costTable.Cohort,'stable');cost=zeros(numel(costLabels),3);methods=["direct","prediction","screened"];
    for ci=1:numel(costLabels)
        for mj=1:3
            selected=costTable.Cohort==costLabels(ci)&costTable.Method==methods(mj);
            assert(sum(selected)==1,'Fatigue:CostRows','Ambiguous timing row.');cost(ci,mj)=costTable.MedianTotalWithShared_seconds(selected);
        end
    end
end
bars=bar(ax,cost,'grouped');for j=1:3,bars(j).FaceColor=palette(j,:);end
xticks(ax,1:numel(costLabels));xticklabels(ax,strrep(costLabels,'_',' '));xtickangle(ax,15);style(ax);ylabel(ax,'Recorded total time (s)');
legend(ax,{'Direct','First order','Bounded + fallback'},'Location','northoutside','NumColumns',1,'Box','off');panel(ax,'d','Implementation timing with stated overhead');
caption=['Controlled screening using synthetic positive-definite matrix families and real marginal spectra. ' ...
    '(a,b) First-order predictions and direct-reference errors for four separately generated synthetic audit families; repeated loads and perturbations within each family are dependent. ' ...
    '(c) Refinement order recorded by the interval algorithm. Cases unresolved at the final order use an actual direct solve. ' ...
    '(d) Timings include shared preparation/allocation, output evaluation and actual fallback; independent coverage audit is excluded and reported separately. Both implementations use repeated-call cohort medians under their documented input-construction scope. ' ...
    'These small dense systems validate the conditional numerical construction, not CTJ mechanics or full-tower computational speed.'];
costSources={casesPath,summaryPath};costRuntimes={benchmarkRuntime,summaryRuntime};
if exist('costPath','var'),costSources{end+1}=costPath;costRuntimes{end+1}='Fatigue analysis Python repeated timing';end
registry=append(registry,deliver(fig,out,'Figure05_controlled_screening',caption,costSources,costRuntimes,cfg));
[fig,layout]=canvas('Conditional coefficient-error budget');ids=unique(Z.CaseID,'stable');
ax=nexttile(layout,1);hold(ax,'on');
for j=1:numel(ids)
    t=Z(Z.CaseID==ids(j),:);plot(ax,100*t.epsilon,t.nominal_upper_bound,'-','Color',palette(j,:),'DisplayName',caseLabels(ids(j)));
end
yline(ax,cfg.threshold,'k--','HandleVisibility','off');style(ax);xlabel(ax,'Assumed envelope expansion (%)');ylabel(ax,'Nominal upper bound');
legend(ax,'Location','northoutside','NumColumns',2,'Box','off');panel(ax,'a','Exploratory assumed-error sweep');
ax=nexttile(layout,2);limits=100*[budget.cases.conditional_epsilon_limit];
labels=caseLabels(string({budget.cases.CaseID})');bars=bar(ax,limits);bars.FaceColor='flat';bars.CData=palette(1:numel(limits),:);
xticks(ax,1:numel(limits));xticklabels(ax,labels);xtickangle(ax,20);style(ax);ylabel(ax,'Expansion at nominal threshold (%)');panel(ax,'b','Threshold-crossing budget');
ax=nexttile(layout,3);hold(ax,'on');
for j=1:numel(ids)
    t=Z(Z.CaseID==ids(j),:);stairs(ax,100*t.epsilon,t.controlling_element,'-','Color',palette(j,:));
end
style(ax);xlabel(ax,'Assumed envelope expansion (%)');ylabel(ax,'Controlling archived member ID');panel(ax,'c','Location of the upper-bound maximum');
ax=nexttile(layout,4);hold(ax,'on');
for j=1:numel(ids)
    t=Z(Z.CaseID==ids(j),:);plot(ax,100*t.epsilon,t.minimum_denominator,'-','Color',palette(j,:));
end
yline(ax,0,'k--');style(ax);xlabel(ax,'Assumed envelope expansion (%)');ylabel(ax,'Minimum correction denominator');panel(ax,'d','Finite-kernel domain check');
caption=['Conditional fatigue-index budgets from the exploratory transfer-error calculation. ' ...
    '(a) Upper indices under prescribed expansion of archived transfer envelopes. (b) Expansion at which the nominal threshold is reached. ' ...
    '(c) Controlling member identity. (d) Minimum mean-correction denominator along the sweep. ' ...
    'The expansion is an assumed mathematical uncertainty budget, not measured CTJ error, an inferred probability distribution or a certified engineering safety tolerance.'];
registry=append(registry,deliver(fig,out,'Figure06_conditional_budget',caption, ...
    {budgetPath,budgetJson},{'Python transfer-error calculation','Python transfer-error calculation'},cfg));
[componentPath,componentRuntime]=chooseLocal(stageRoot,'local_component_errors.csv');
components=readData(componentPath);components=components(components.Role=="primary",:);
[fig,layout]=canvas('Physical port-action errors',3);names=["Fx","Fy","Fz","Mx","My","Mz"];
for j=1:6
    ax=nexttile(layout,j);t=components(components.Component==names(j),:);
    groupedLines(ax,t,'SignedError',palette,false);xlabel(ax,'Controlled rotation (\murad)');
    if j<=3,unit='N';else,unit='N mm';end
    ylabel(ax,['Signed error (' unit ')']);panel(ax,char('a'+j-1),[char(names(j)) ' physical component']);
    yline(ax,0,':','Color',[.45,.45,.45],'HandleVisibility','off');
end
caption=['Physical candidate-minus-reference action components. (a-c) Force errors in N; (d-f) moment errors in N mm. ' ...
    'Curves connect prescribed rotations from shared parent states. A20MATCH includes a changed mesh and assembly state. ' ...
    'The local retained My axis is not the tower-global My without an interface mapping. ' ...
    'A percentage of a mixed scaled norm is not the physical relative error of every component.'];
registry=append(registry,deliver(fig,out,'Figure07_physical_components',caption,{componentPath},{componentRuntime},cfg));
[responsePath,responseRuntime]=chooseExtension(stageRoot,'kernel_mechanism','signed_response.csv');
[intervalPath,intervalRuntime]=chooseExtension(stageRoot,'kernel_mechanism','fixed_point_intervals.csv');
[relaxationPath,relaxationRuntime]=chooseExtension(stageRoot,'kernel_mechanism','binwise_relaxation.csv');
[weightedPath,weightedRuntime]=chooseExtension(stageRoot,'kernel_mechanism','weighted_range.csv');
response=readData(responsePath);intervals=readData(intervalPath);relaxation=readData(relaxationPath);weighted=readData(weightedPath);
[fig,layout]=canvas('Mechanisms of the inherited nominal functional');
ax=nexttile(layout,1);hold(ax,'on');
for j=1:2
    t=response(response.Channel==channels(j),:);plot(ax,t.Multiplier,t.NormalizedDamage,'-','Color',palette(j,:),'DisplayName',channels(j));
end
style(ax);xlabel(ax,'Signed coefficient / envelope C');ylabel(ax,'Channel index / index at +C');
legend(ax,'Location','northoutside','Box','off');panel(ax,'a','Polarity-dependent mean correction');
ax=nexttile(layout,2);plot(ax,100*intervals.Epsilon,intervals.Lower,'-','Color',palette(1,:));hold(ax,'on');
plot(ax,100*intervals.Epsilon,intervals.Upper,'-','Color',palette(2,:));
plot(ax,100*intervals.Epsilon,intervals.Reference,'k--');style(ax);
xlabel(ax,'Coefficient radius / envelope (%)');ylabel(ax,'Same-point nominal index');
legend(ax,{'Lower','Upper','Archived reference'},'Location','northoutside','Box','off');panel(ax,'b','Fixed member 148, archived point');
ax=nexttile(layout,3);t=relaxation(relaxation.Spectrum=="original",:);ids=unique(t.CaseID,'stable');hold(ax,'on');
for j=1:numel(ids)
    values=sort(t.BinwiseExtraPercent(t.CaseID==ids(j)));stairs(ax,values,(1:numel(values))/numel(values),'-','Color',palette(j,:),'DisplayName',caseLabels(ids(j)));
end
style(ax);xlabel(ax,'Binwise relaxation above shared bound (%)');ylabel(ax,'Fraction of dependent member rows');
legend(ax,'Location','northoutside','NumColumns',2,'Box','off');panel(ax,'c','Cost of relaxing the shared coefficient');
ax=nexttile(layout,4);plot(ax,weighted.CorrectedRange_MPa,weighted.CumulativeCycleFraction,'-','Color',palette(1,:));hold(ax,'on');
plot(ax,weighted.CorrectedRange_MPa,weighted.CumulativeDamageFraction,'--','Color',palette(2,:));style(ax);
xlabel(ax,'Corrected nominal range (MPa)');ylabel(ax,'Cumulative fraction');
legend(ax,{'Cycle weighted','Index weighted'},'Location','northoutside','Box','off');panel(ax,'d','Selected Mz channel: unequal bin influence');
caption=['Exploratory mechanisms of the inherited nominal index. (a) Signed-coefficient responses using real marginal spectra. ' ...
    '(b) Exact shared-coefficient interval extrema around the fixed archived point of data-selected member 148; these are not whole-tower response bands. ' ...
    '(c) Additional conservatism when the inherited shared-sign coefficient constraint is relaxed independently by bin. ' ...
    '(d) Cycle- and index-weighted distributions of corrected range for the selected Mz channel. ' ...
    'The selected critical point is already inspected; these panels diagnose the mathematical functional and do not independently identify a material fatigue mechanism.'];
registry=append(registry,deliver(fig,out,'Figure08_kernel_mechanism',caption, ...
    {responsePath,intervalPath,relaxationPath,weightedPath},{responseRuntime,intervalRuntime,relaxationRuntime,weightedRuntime},cfg));
[phasePath,phaseRuntime]=chooseExtension(stageRoot,'joint_loading_nonidentifiability','phase_analysis.csv');
[historyPath,historyRuntime]=chooseExtension(stageRoot,'joint_loading_nonidentifiability','history_extremes.csv');
phases=readData(phasePath);history=readData(historyPath);zero=history(history.Phase_deg==0,:);opposite=history(history.Phase_deg==180,:);
[fig,layout]=canvas('Identical marginal cycles, different synchronous targets');
ax=nexttile(layout,1);plot(ax,zero.TimeFraction,zero.M1,'-','Color',palette(1,:));hold(ax,'on');
plot(ax,zero.TimeFraction,zero.M2,'--','Color',palette(2,:));plot(ax,opposite.TimeFraction,opposite.M2,':','Color',palette(3,:));
style(ax);xlabel(ax,'Time / period');ylabel(ax,'Dimensionless channel value');
legend(ax,{'M1','M2, phase 0 degrees','M2, phase 180 degrees'},'Location','northoutside','Box','off');panel(ax,'a','Same marginal range, mean and cycle count');
ax=nexttile(layout,2);plot(ax,zero.TimeFraction,zero.Stress,'-','Color',palette(1,:));hold(ax,'on');
plot(ax,opposite.TimeFraction,opposite.Stress,'--','Color',palette(2,:));style(ax);
xlabel(ax,'Time / period');ylabel(ax,'Synthetic stress M1 + 0.5 M2');
legend(ax,{'Phase 0 degrees','Phase 180 degrees'},'Location','northoutside','Box','off');panel(ax,'b','Synchronous stress ranges differ');
ax=nexttile(layout,3);plot(ax,phases.Phase_deg,phases.AnalyticStressRange,'-','Color',palette(1,:));hold(ax,'on');
plot(ax,phases.Phase_deg,phases.NumericalStressRange,'o','Color',palette(2,:),'MarkerSize',3);style(ax);
xlabel(ax,'Relative phase (degrees)');ylabel(ax,'Combined dimensionless stress range');
legend(ax,{'Analytic','Dense periodic grid'},'Location','northoutside','Box','off');panel(ax,'c','Analytic and numerical range');
ax=nexttile(layout,4);semilogy(ax,phases.Phase_deg,phases.NormalizedPurePowerDamage_p3,'-','Color',palette(1,:));hold(ax,'on');
semilogy(ax,phases.Phase_deg,phases.NormalizedPurePowerDamage_p5,'--','Color',palette(2,:));style(ax);
xlabel(ax,'Relative phase (degrees)');ylabel(ax,'Pure-power index / value at 180 degrees');
legend(ax,{'p = 3: extremal ratio 27','p = 5: extremal ratio 243'},'Location','northoutside','Box','off');panel(ax,'d','Illustrative power-law amplification');
caption=['Synthetic analytic non-identifiability counterexample. (a) Both channels have one zero-mean sinusoidal cycle of range two at every relative phase. ' ...
    '(b,c) Their synchronous weighted sum has range 2 sqrt(1.25 + cos(phi)), ranging from one to three. ' ...
    '(d) Illustrative pure-power indices amplify that range ratio to 27 and 243 for powers three and five. ' ...
    'The dimensionless analytical construction isolates phase dependence under a pure-power law. ' ...
    'They establish that marginal cycles do not identify this synchronous target; they do not invalidate a separately defined marginal-channel nominal index.'];
registry=append(registry,deliver(fig,out,'Figure09_joint_loading',caption,{phasePath,historyPath},{phaseRuntime,historyRuntime},cfg));
extra=fatigue_extra_figures(stageRoot,cfg);registry=[registry,extra];
writetable(struct2table(registry),fullfile(out,'figure_registry_matlab.csv'));
report=struct('Status','figures_generated_not_yet_visually_reviewed','MATLABExecution',true, ...
    'MATLABVersion',version,'Figures',numel(registry),'OutputDirectory',out, ...
    'ElapsedSeconds',toc(timer),'NativeEditableFiles','Actual MATLAB .fig generated during this call', ...
    'NextVerification','Render and inspect every generated page; inspect native .fig and SVG/PDF vector objects before treating MATLAB exports as publication ready.');
writeJson(fullfile(out,'figure_run.json'),report);
end
function [fig,layout]=canvas(name,rows)
if nargin<2,rows=2;end
height=7*rows;
fig=figure('Visible','off','Color','w','Name',name,'Units','centimeters','Position',[2,2,18.4,height], ...
    'PaperUnits','centimeters','PaperSize',[18.4,height],'PaperPosition',[0,0,18.4,height], ...
    'InvertHardcopy','off');
layout=tiledlayout(fig,rows,2,'TileSpacing','compact','Padding','compact');
end
function style(ax)
set(ax,'FontName','Times New Roman','FontSize',8,'LineWidth',.7,'TickDir','out', ...
    'Box','off','XGrid','off','YGrid','off');
end
function panel(ax,letter,heading)
title(ax,[letter '  ' heading],'FontName','Times New Roman','FontSize',9,'FontWeight','bold','Interpreter','tex');
end
function groupedLines(ax,T,column,palette,logarithmic)
hold(ax,'on');groups=["A24|B0","A24|B1","A20MATCH|B0","A20MATCH|B1"];markers={'o','s','^','d'};
for j=1:numel(groups)
    pieces=split(groups(j),'|');r=T(T.Mesh==pieces(1)&T.Mode==pieces(2),:);[~,ix]=sort(r.Amplitude_urad);r=r(ix,:);
    plot(ax,r.Amplitude_urad,r.(column),['-' markers{j}],'Color',palette(j,:),'MarkerSize',3,'DisplayName',strrep(groups(j),'|',' '));
end
if logarithmic,set(ax,'YScale','log');end
style(ax);legend(ax,'Location','northoutside','NumColumns',2,'Box','off');
end
function [path,runtime]=chooseGlobal(stageRoot,name,runFile)
matlabFolder=fullfile(stageRoot,'05_results','matlab','formal');
if isfile(fullfile(matlabFolder,name)) && isfile(fullfile(matlabFolder,runFile))
    path=fullfile(matlabFolder,name);runtime='MATLAB archived-coefficient reanalysis';
else
    path=fullfile(stageRoot,'05_results','formal',name);runtime='Fatigue analysis Python archived-coefficient reanalysis';
end
assert(isfile(path),'Fatigue:FigureInput','Figure data are missing: %s',path);
end
function [path,runtime]=chooseBenchmark(stageRoot,kind)
folder=fullfile(stageRoot,'05_results','matlab','formal');name=['benchmark_' kind '.csv'];
if isfile(fullfile(folder,name)) && isfile(fullfile(folder,'benchmark_run.json'))
    path=fullfile(folder,name);runtime='MATLAB controlled SPD benchmark';
else
    path=fullfile(stageRoot,'05_results','formal',['benchmark_' kind '.csv']);runtime='Fatigue analysis Python controlled SPD benchmark';
end
assert(isfile(path),'Fatigue:FigureInput','Figure data are missing: %s',path);
end
function [path,runtime]=chooseLocal(stageRoot,name)
folder=fullfile(stageRoot,'03_local_only','results_matlab');
if isfile(fullfile(folder,name)) && isfile(fullfile(folder,'summary.json'))
    path=fullfile(folder,name);runtime='MATLAB archived local-endpoint reanalysis';
else
    path=fullfile(stageRoot,'03_local_only','results',name);runtime='Python archived local-endpoint reanalysis';
end
assert(isfile(path),'Fatigue:FigureInput','Figure data are missing: %s',path);
end
function [path,runtime]=chooseExtension(stageRoot,extension,name)
base=fullfile(stageRoot,'05_results','matlab','extensions');folder=fullfile(base,extension);
if isfile(fullfile(folder,name)) && isfile(fullfile(base,'extensions_run.json'))
    path=fullfile(folder,name);runtime=['MATLAB exploratory extension: ' extension];
else
    path=fullfile(stageRoot,'07_extensions',extension,name);runtime=['Python exploratory extension: ' extension];
end
assert(isfile(path),'Fatigue:ExtensionFigureInput','Extension figure data are missing: %s',path);
end
function tableValue=readData(path)
tableValue=readtable(path,'TextType','string','VariableNamingRule','preserve');
end
function rank=caseRank(ids)
rank=4*ones(size(ids));rank(contains(ids,'legacy'))=1;rank(contains(ids,'plate_to_leg'))=2;rank(contains(ids,'plate_all_conditional'))=3;
end
function labels=caseLabels(ids)
ids=string(ids);labels=repmat("Rigid",size(ids));labels(contains(ids,'legacy'))="Inherited";
labels(contains(ids,'plate_to_leg'))="Leg plate";labels(contains(ids,'plate_all_conditional'))="Leg + X";
end
function map=scientificMap()
anchors=[68,1,84;59,82,139;33,145,140;94,201,98;253,231,37]/255;
map=interp1(linspace(0,1,size(anchors,1)),anchors,linspace(0,1,256));
end
function row=deliver(fig,out,id,caption,sources,runtimes,cfg)
closeOnExit=onCleanup(@() close(fig));
folder=fullfile(out,id);if ~isfolder(folder),mkdir(folder);end
sourceRecords=struct([]);
for i=1:numel(sources)
    [~,name,extension]=fileparts(sources{i});destination=fullfile(folder,[name extension]);
    copyfile(sources{i},destination);
    sourceRecords=append(sourceRecords,struct('Source',sources{i},'CopiedFile',[name extension], ...
        'SHA256',shaFile(sources{i}),'AnalysisRuntime',runtimes{i}));
end
fontObjects=findall(fig,'-property','FontName');set(fontObjects,'FontName','Times New Roman');
savefig(fig,fullfile(folder,[id '.fig']));
exportgraphics(fig,fullfile(folder,[id '.pdf']),'ContentType','vector','BackgroundColor','white');
svgMethod='exportgraphics';
try
    exportgraphics(fig,fullfile(folder,[id '.svg']),'ContentType','vector','BackgroundColor','white');
catch
    print(fig,fullfile(folder,[id '.svg']),'-dsvg');
    svgMethod='print -dsvg';
end
exportgraphics(fig,fullfile(folder,[id '.png']),'Resolution',300,'BackgroundColor','white');
fid=fopen(fullfile(folder,'caption.md'),'w','n','UTF-8');assert(fid>=0);
fprintf(fid,'%s\n',caption);fclose(fid);
provenance=struct('Figure',id,'Protocol',cfg.version,'RenderingRuntime',['MATLAB ' version], ...
    'CreatedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z''')), ...
    'NativeSource','Actual MATLAB .fig saved from this figure object','SVGExportMethod',svgMethod, ...
    'PDFExport','exportgraphics ContentType=vector','Sources',sourceRecords, ...
    'VisualQA','Not yet visually inspected; actual render-and-review required', ...
    'DataIntegrity','Plots use recorded numerical data; no generated images or traced curves');
writeJson(fullfile(folder,'provenance.json'),provenance);
position=get(fig,'Position');
panels=numel(findall(fig,'Type','axes'));if startsWith(id,'Figure01'),panels=1;end
row=struct('Figure',id,'NativeSource',[id '.fig'],'PDF',[id '.pdf'],'SVG',[id '.svg'], ...
    'CanvasWidth_cm',position(3),'CanvasHeight_cm',position(4),'Panels',panels,'QAStatus','Pending actual visual inspection');
end
function s=append(s,item)
if isempty(s),s=item;else,s(end+1)=item;end
end
function hash=shaFile(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>=0);closer=onCleanup(@()fclose(fid));
while true,bytes=fread(fid,1048576,'*uint8');if isempty(bytes),break;end;md.update(bytes);end
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function writeJson(path,value)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);closer=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value,PrettyPrint=true));
end

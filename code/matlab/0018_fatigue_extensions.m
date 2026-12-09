function report = fatigue_extensions(stageRoot,cfg)
if nargin<1 || isempty(stageRoot),stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2 || isempty(cfg),cfg=jsondecode(fileread(fullfile(stageRoot,'02_protocol','protocol.json')));end
timer=tic;out=fullfile(stageRoot,'05_results','matlab','extensions');
kernelOut=fullfile(out,'kernel_mechanism');jointOut=fullfile(out,'joint_loading_nonidentifiability');
if ~isfolder(kernelOut),mkdir(kernelOut);end
if ~isfolder(jointOut),mkdir(jointOut);end
dataRoot=fullfile(fileparts(stageRoot),'Submission Materials','Code and Data');
A=readtable(fullfile(dataRoot,'expected_target','global_coverage','all_four_step_decomposition.csv'),'TextType','string');
B=readtable(fullfile(stageRoot,'05_results','matlab','input','spectra_bins.csv'),'TextType','string');
selected=A.CaseID=="D17_section_legacy" & A.Spectrum=="original";representatives=A(selected,:);
[~,index]=max(representatives.J4CommonSigned);rep=representatives(index,:);member=rep.ElementID;
assert(member==148 && rep.MemberClass==2,'Fatigue:RepresentativeChanged','The frozen inspected representative is member 148, FAT45.');
files=dir(fullfile(dataRoot,'assembled_model','beam_model','reference','formal_continuous','04_results','formal','D17_section_legacy','**','member_summary.csv'));
assert(isscalar(files),'Fatigue:ThicknessSource','Expected a unique member summary.');
members=readtable(fullfile(files.folder,files.name));thickness=members.T_mm(members.ElementID==member);
assert(isscalar(thickness),'Fatigue:RepresentativeThickness','Expected one representative thickness.');
fp=cfg.fatigue_parameters;
beta=fp.beta_base*max(1,(thickness/fp.thickness_reference_mm)^fp.thickness_exponent);Scorr=fp.S_corr_MPa;
channels=["My","Mz"];spectra=cell(1,2);response=struct([]);intervals=struct([]);
for c=1:2
    selected=B.Channel==channels(c);spectra{c}=[B.Mean_Nmm(selected),B.Range_Nmm(selected),B.Count(selected)];
    envelope=rep.(['EnvelopeTransfer' char(channels(c))]);den=fatigue_damage(envelope,spectra{c},beta,Scorr,45,fp);
    for multiplier=linspace(-1.2,1.2,121)
        value=fatigue_damage(multiplier*envelope,spectra{c},beta,Scorr,45,fp);
        response=append(response,struct('Channel',char(channels(c)),'ElementID',member,'Multiplier',multiplier, ...
            'Coefficient',multiplier*envelope,'Damage',value,'NormalizedDamage',value/den));
    end
end
reference=fatigue_damage(rep.SignedTransferMy,spectra{1},beta,Scorr,45,fp)+fatigue_damage(rep.SignedTransferMz,spectra{2},beta,Scorr,45,fp);
for epsilon=linspace(0,.25,51)
    lower=0;upper=0;
    for c=1:2
        a=rep.(['SignedTransfer' char(channels(c))]);envelope=rep.(['EnvelopeTransfer' char(channels(c))]);
        [lo,hi]=fatigue_interval(a-epsilon*envelope,a+epsilon*envelope,spectra{c},beta,Scorr,45,fp);
        lower=lower+lo;upper=upper+hi;
    end
    assert(lower<=reference+1e-12 && reference<=upper+2e-12,'Fatigue:ExtensionBounds','Fixed-point interval does not cover the recomputed reference.');
    intervals=append(intervals,struct('ElementID',member,'Epsilon',epsilon,'Lower',lower,'Upper',upper,'Reference',reference));
end
[la3,la5]=fatigue_intercepts(45,fp);[lb3,lb5]=fatigue_intercepts(71,fp);
assert(fp.beta_base==1.265&&fp.S_corr_MPa==345&&fp.thickness_reference_mm==25&&fp.thickness_exponent==.25 ...
    &&la3==11.261&&la5==14.101&&lb3==11.855&&lb5==15.091, ...
    'Fatigue:InheritedComparisonParameters','Archived relaxation columns bind to inherited parameters; recompute their full source before changing this comparison.');
assert(all(A.JBin>=A.JPlusMinus-1e-12),'Fatigue:BinRelaxation','Binwise relaxation cannot reduce the shared-sign upper bound.');
extra=zeros(height(A),1);positive=A.JPlusMinus>0;extra(positive)=100*(A.JBin(positive)./A.JPlusMinus(positive)-1);
relaxation=table(A.CaseID,A.Spectrum,A.ElementID,A.JPlusMinus,A.JBin,extra, ...
    'VariableNames',{'CaseID','Spectrum','ElementID','SharedUpper','BinwiseUpper','BinwiseExtraPercent'});
sp=spectra{2};a=rep.SignedTransferMz;den=1-max(a*sp(:,1)/Scorr,0);assert(all(den>0));
x=beta*abs(a)*sp(:,2)./den;knee=10^((la5-la3)/2);
life=zeros(size(x));low=x<knee;life(low)=x(low).^5/10^la5;life(~low)=x(~low).^3/10^la3;
damage=sp(:,3).*life;[ranges,order]=sort(x);counts=sp(order,3);contributions=damage(order);
weighted=table(repmat(member,numel(order),1),repmat("Mz",numel(order),1),ranges,counts,contributions, ...
    cumsum(counts)/sum(counts),cumsum(contributions)/sum(contributions), ...
    'VariableNames',{'ElementID','Channel','CorrectedRange_MPa','CycleCount','DamageContribution','CumulativeCycleFraction','CumulativeDamageFraction'});
assert(abs(sum(damage)-fatigue_damage(a,sp,beta,Scorr,45,fp))<1e-12,'Fatigue:BinSum','Bin and channel kernel totals differ.');
writetable(struct2table(response),fullfile(kernelOut,'signed_response.csv'));
writetable(struct2table(intervals),fullfile(kernelOut,'fixed_point_intervals.csv'));
writetable(relaxation,fullfile(kernelOut,'binwise_relaxation.csv'));writetable(weighted,fullfile(kernelOut,'weighted_range.csv'));
kernel=struct('status','executed_and_checked_exploratory','MATLABExecution',true,'selected_member',member, ...
    'class',rep.MemberClass,'T_mm',thickness,'beta',beta,'FAT45_knee_MPa',knee, ...
    'max_binwise_extra_percent',max(extra),'domain_min_denominator',min(den), ...
    'bin_damage_sum',sum(damage),'kernel_damage',fatigue_damage(a,sp,beta,Scorr,45,fp),'new_FE_solves',0, ...
    'Selection','Largest inspected legacy/original archived signed index; data-selected representative, not independent', ...
    'BinwiseAnalysis','Relaxes inherited shared-sign upper and binwise upper values; does not repeat structural or material-point searches');
writeJson(fullfile(kernelOut,'results.json'),kernel);
jointCfg=jsondecode(fileread(fullfile(fileparts(stageRoot),'scalar_analysis','07_extensions','joint_loading_nonidentifiability','protocol.json')));
angles=jointCfg.Construction.JointPhases_deg(:);phi=angles*pi/180;
analytic=2*sqrt(1.25+cos(phi));convergence=struct([]);phaseRows=struct([]);previous=Inf;
for n=jointCfg.GridSizes(:)'
    time=2*pi*(0:n-1)/n;m1=sin(time);m2=sin(phi+time);stress=m1+.5*m2;
    r1=max(m1)-min(m1);r2=max(m2,[],2)-min(m2,[],2);rs=max(stress,[],2)-min(stress,[],2);
    e1=abs(r1-2);e2=abs(r2-2);es=abs(rs-analytic);oneMinusCos=2*sin(pi/(2*n))^2;
    marginalBound=2*oneMinusCos;stressBound=analytic*oneMinusCos;
    excess=max([0;e1-marginalBound;e2-marginalBound;es-stressBound]);
    means=max([abs(mean(m1));abs(mean(m2,2));abs(mean(stress,2))]);
    assert(excess<=1e-12 && means<=1e-12 && max(es)<=previous+1e-12,'Fatigue:JointGrid','Synthetic range/mean bound or nested-grid check failed.');
    previous=max(es);
    convergence=append(convergence,struct('GridSize',n,'MaxStressRangeError',max(es),'MaxM1RangeError',e1, ...
        'MaxM2RangeError',max(e2),'MaxStressRangeBound',max(stressBound),'MarginalRangeBound',marginalBound, ...
        'MaxMeanError',means,'RangeErrorBoundExcess',excess));
    if n==max(jointCfg.GridSizes)
        for j=1:numel(angles)
            phaseRows=append(phaseRows,struct('Phase_deg',angles(j),'Synthetic',true,'GridSize',n, ...
                'AnalyticMarginalRange',2,'AnalyticMarginalMean',0,'AnalyticCountPerPeriod',1, ...
                'NumericalM1Range',r1,'NumericalM2Range',r2(j),'NumericalM1Mean',mean(m1),'NumericalM2Mean',mean(m2(j,:)), ...
                'AnalyticStressRange',analytic(j),'NumericalStressRange',rs(j),'StressRangeAbsoluteError',es(j), ...
                'NormalizedPurePowerDamage_p3',analytic(j)^3,'NormalizedPurePowerDamage_p5',analytic(j)^5));
        end
    end
end
assert(previous<jointCfg.Verification.FinestGridMaximumRangeError);
ratio=analytic(1)/analytic(end);assert(abs(ratio-3)<1e-12 && abs(ratio^3-27)<1e-12 && abs(ratio^5-243)<1e-12);
history=struct([]);
for angle=[0,180]
    for fraction=linspace(0,1,513)
        t=2*pi*fraction;m1=sin(t);m2=sin(t+angle*pi/180);
        history=append(history,struct('Phase_deg',angle,'TimeFraction',fraction,'M1',m1,'M2',m2,'Stress',m1+.5*m2,'Synthetic',true));
    end
end
writetable(struct2table(phaseRows),fullfile(jointOut,'phase_analysis.csv'));
writetable(struct2table(convergence),fullfile(jointOut,'grid_convergence.csv'));
writetable(struct2table(history),fullfile(jointOut,'history_extremes.csv'));
joint=struct('Status','executed_analytic_counterexample_verified','MATLABExecution',true, ...
    'RangeRatio',ratio,'PurePowerRatio_p3',ratio^3,'PurePowerRatio_p5',ratio^5, ...
    'FinestGridMaximumRangeError',previous,'PhysicalTowerData',false,'RainflowImplementationValidated',false, ...
    'Interpretation','Identical analytic marginal cycles do not identify a synchronous combined target; the separately defined marginal-channel nominal index remains a different valid quantity.');
writeJson(fullfile(jointOut,'validation.json'),joint);
report=struct('Status','executed_exploratory_extensions','MATLABExecution',true,'MATLABVersion',version, ...
    'Protocol',cfg.version,'ElapsedSeconds',toc(timer),'Kernel',kernel,'JointCounterexample',joint, ...
    'FormalBenchmarkChanged',false,'NewPhysicalObservations',0,'NewFESolves',0);
writeJson(fullfile(out,'extensions_run.json'),report);
end
function s=append(s,item)
if isempty(s),s=item;else,s(end+1)=item;end
end
function writeJson(file,value)
fid=fopen(file,'w','n','UTF-8');assert(fid>=0);closer=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value,PrettyPrint=true));
end

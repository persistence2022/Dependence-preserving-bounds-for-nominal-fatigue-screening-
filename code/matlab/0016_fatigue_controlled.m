function result = fatigue_controlled(stageRoot,cfg,mode)
if nargin<1||isempty(stageRoot),stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
if nargin<2||isempty(cfg),cfg=jsondecode(fileread(fullfile(stageRoot,'02_protocol','protocol.json')));end
if nargin<3,mode='formal';end
mode=validatestring(mode,{'smoke','formal'});total=tic;
out=fullfile(stageRoot,'05_results','matlab',mode);if ~isfolder(out),mkdir(out);end
input=fullfile(stageRoot,'05_results',mode);bc=cfg.controlled_benchmark;fp=cfg.fatigue_parameters;
readClock=tic;spectra=fatigue_read_spectra(fullfile(stageRoot,'05_results','matlab','input','spectra_bins.csv'));
entries=readtable(fullfile(input,'benchmark_model_entries.csv'),'TextType','string');
needed={'Cohort','Family','Type','I','J','Value'};
assert(all(ismember(needed,entries.Properties.VariableNames)),'Fatigue:ModelColumns','Missing model columns.');
models=readModels(entries,bc);readSeconds=toc(readClock);
if strcmp(mode,'formal')
    assert(isequal(unique(entries.Family)',0:(bc.families+bc.new_audit_families-1)), ...
        'Fatigue:ExpectedFamilies','Formal CSV does not contain every declared old and new family.');
end
rhos=bc.rho_values(:)';loads=bc.load_scale_values(:)';
assert(all(rhos>=0&rhos<1),'Fatigue:RhoDomain','rho must be in [0,1).');
if strcmp(mode,'smoke'),models=models(1);rhos=rhos(1);loads=loads(1);end
rows=struct([]);traces=struct([]);timings=struct([]);
for mi=1:numel(models)
    mo=models{mi};fam=mo.family;cohort=mo.cohort;
    if strcmp(cohort,'regression'),role='regression_existing';else,role='all_new_audit';end
    for rho=rhos
        for loadScale=loads
            t=tic;E=rho*mo.Ebase;F=loadScale*mo.F;K=mo.S*(eye(size(E))+E)*mo.S;
            uref=K\F;reference=mo.H*uref;[jref,refValid]=fatigue_goal(reference,spectra,fp);directSeconds=toc(t);
            t=tic;Ep=rho*mo.Ebase;yp=mo.Sinv*(loadScale*mo.F);hp=mo.H*mo.Sinv;
            prediction=hp*(yp-Ep*yp);[jpred,predValid]=fatigue_goal(prediction,spectra,fp);predictionSeconds=toc(t);
            t=tic;screen=fatigue_screen(mo,rho,loadScale,spectra,cfg,true);screenSeconds=toc(t);
            referenceAuditSeconds=directSeconds+predictionSeconds+screenSeconds;
            samples=zeros(bc.timing_repeats,3);names={'direct','prediction','screened'};
            for repeat=1:(bc.timing_warmups+bc.timing_repeats)
                order=circshift(1:3,[0,mod(repeat-1,3)]);
                for method=order
                    watch=tic;
                    switch method
                        case 1,value=directValue(mo,rho,loadScale,spectra,fp);
                        case 2,value=predictValue(mo,rho,loadScale,spectra,fp);
                        case 3,observed=fatigue_screen(mo,rho,loadScale,spectra,cfg);value=observed.Upper;
                    end
                    seconds=toc(watch);
                    expected=[jref,jpred,screen.Upper];
                    assert(isequaln(value,expected(method))||abs(value-expected(method))<=bc.numeric_tolerance, ...
                        'Fatigue:TimingConsistency','Repeated call changed its numerical output.');
                    if repeat>bc.timing_warmups
                        ri=repeat-bc.timing_warmups;samples(ri,method)=seconds;
                        tt=struct('Cohort',cohort,'Family',fam,'Rho',rho,'LoadScale',loadScale, ...
                            'Repeat',ri,'Method',names{method},'Online_seconds',seconds);
                        if isempty(timings),timings=tt;else,timings(end+1)=tt;end
                    end
                end
            end
            directSeconds=median(samples(:,1));predictionSeconds=median(samples(:,2));screenSeconds=median(samples(:,3));
            t=tic;eq=norm(K*uref-F,'fro')/norm(F,'fro');amax=0;normalizedMax=0;uvmax=0;lvmax=0;
            for hi=1:numel(screen.History)
                h=screen.History(hi);lo=h.CoefficientLower;up=h.CoefficientUpper;
                violation=max(max(lo-reference,reference-up),0);
                scale=max(max(abs(reference),abs(lo)),abs(up));
                tolerance=bc.coefficient_absolute_tolerance+bc.coefficient_relative_tolerance*scale;
                assert(all(violation<=tolerance,'all'),'Fatigue:CoefficientCoverage','Coefficient enclosure failed.');
                av=max(violation,[],'all');nv=max(violation./tolerance,[],'all');
                if refValid&&h.DomainValid
                    uv=max(jref-h.Upper,0);lv=max(h.Lower-jref,0);
                    assert(uv<=bc.numeric_tolerance&&lv<=bc.numeric_tolerance,'Fatigue:GoalCoverage','Goal enclosure failed.');
                else
                    uv=NaN;lv=NaN;
                end
                amax=max(amax,av);normalizedMax=max(normalizedMax,nv);
                if isfinite(uv),uvmax=max(uvmax,uv);lvmax=max(lvmax,lv);end
                tr=struct('Cohort',cohort,'Family',fam,'Role',role,'Rho',rho,'LoadScale',loadScale, ...
                    'Order',h.Order,'Reference',jref,'Lower',h.Lower,'Upper',h.Upper,'Width',h.Width, ...
                    'MaxCoefficientRadius',h.MaxCoefficientRadius,'CoefficientViolation',av, ...
                    'CoefficientToleranceRatio',nv,'UpperViolation',uv,'LowerViolation',lv,'DomainValid',h.DomainValid);
                if isempty(traces),traces=tr;else,traces(end+1)=tr;end
            end
            wp=refValid&&strcmp(screen.Decision,'pass')&&jref>cfg.threshold+bc.numeric_tolerance;
            wf=refValid&&strcmp(screen.Decision,'fail')&&jref<cfg.threshold-bc.numeric_tolerance;
            assert(~wp&&~wf,'Fatigue:Decision','Incorrect nominal classification.');
            if ~refValid,assert(strcmp(screen.Decision,'domain_invalid'),'Fatigue:DomainDecision','Invalid target classified as pass/fail.');end
            auditSeconds=toc(t);
            r=struct('Cohort',cohort,'Family',fam,'Role',role,'Rho',rho,'LoadScale',loadScale, ...
                'Reference',jref,'ReferenceDomainValid',refValid,'FirstOrderPrediction',jpred, ...
                'PredictionRelativeError',abs(jpred-jref)/max(abs(jref),realmin), ...
                'PredictionWrongPass',refValid&&predValid&&jpred<=cfg.threshold&&jref>cfg.threshold+bc.numeric_tolerance, ...
                'PredictionWrongFail',refValid&&predValid&&jpred>cfg.threshold&&jref<cfg.threshold-bc.numeric_tolerance, ...
                'Lower',screen.Lower,'Upper',screen.Upper,'Decision',screen.Decision, ...
                'WrongPass',wp,'WrongFail',wf,'Fallback',screen.Fallback,'LastOrder',screen.LastOrder, ...
                'MatrixVectorProducts',screen.MatrixVectorProducts,'CoefficientViolation',amax, ...
                'CoefficientToleranceRatio',normalizedMax,'UpperViolation',uvmax,'LowerViolation',lvmax, ...
                'EquilibriumRelativeResidual',eq,'Direct_seconds',directSeconds,'Certified_seconds',screenSeconds, ...
                'Prediction_seconds',predictionSeconds,'Audit_seconds',auditSeconds, ...
                'ReferenceAudit_seconds',referenceAuditSeconds,'SharedConstruction_seconds',0);
            if isempty(rows),rows=r;else,rows(end+1)=r;end
        end
    end
end
cases=struct2table(rows);trace=struct2table(traces);timingTable=struct2table(timings);summary=struct([]);
cohorts=unique(string(cases.Cohort),'stable');
for ci=1:numel(cohorts)
    r=cases(string(cases.Cohort)==cohorts(ci),:);allocation=readSeconds*numel(unique(r.Family))/numel(models);
    totals=zeros(bc.timing_repeats,3);
    for rep=1:bc.timing_repeats
        for method=1:3
            keep=string(timingTable.Cohort)==cohorts(ci)&timingTable.Repeat==rep&string(timingTable.Method)==string(names{method});
            totals(rep,method)=sum(timingTable.Online_seconds(keep));
        end
    end
    med=median(totals,1);
    row=struct('Cohort',char(cohorts(ci)),'Role',char(string(r.Role(1))),'Families',numel(unique(r.Family)), ...
        'Cases',height(r),'WrongPass',sum(r.WrongPass),'WrongFail',sum(r.WrongFail), ...
        'FirstOrderWrongPass',sum(r.PredictionWrongPass),'FirstOrderWrongFail',sum(r.PredictionWrongFail), ...
        'Fallback',sum(r.Fallback),'MeanLastOrder',mean(r.LastOrder),'MaxUpperViolation',max(r.UpperViolation), ...
        'MaxLowerViolation',max(r.LowerViolation),'MaxCoefficientViolation',max(r.CoefficientViolation), ...
        'MaxEquilibriumResidual',max(r.EquilibriumRelativeResidual),'MaxFirstOrderRelativeError',max(r.PredictionRelativeError), ...
        'Direct_seconds',med(1),'Certified_seconds',med(3),'Prediction_seconds',med(2), ...
        'Audit_seconds',sum(r.Audit_seconds),'ReferenceAudit_seconds',sum(r.ReferenceAudit_seconds), ...
        'AllocatedPortableReadSetup_seconds',allocation,'DirectTotal_seconds',med(1)+allocation, ...
        'CertifiedTotal_seconds',med(3)+allocation,'PredictionTotal_seconds',med(2)+allocation);
    if isempty(summary),summary=row;else,summary(end+1)=row;end
end
writetable(cases,fullfile(out,'benchmark_cases.csv'));writetable(trace,fullfile(out,'benchmark_refinement.csv'));
writetable(struct2table(summary),fullfile(out,'benchmark_summary.csv'));
writetable(timingTable,fullfile(out,'benchmark_timing_repeats.csv'));
result=struct('Status','executed_and_checked','MATLABExecution',true,'MATLABVersion',version,'Mode',mode, ...
    'Cases',height(cases),'TraceRows',height(trace),'PortableReadAndQC_seconds',readSeconds, ...
    'ElapsedSeconds',toc(total),'Summaries',summary,'PhysicalValidation',false, ...
    'InputOrigin','Frozen Python-generated synthetic matrix fixtures; no MATLAB model generation', ...
    'TimingRepeats',bc.timing_repeats,'TimingWarmups',bc.timing_warmups, ...
    'TimingScope','Rotating method-order calls; cohort totals use median of sums across repeated complete calls. Each method constructs needed maps; portable input QC allocated equally. Audit is separate. No Python model-generation cost relabelled as MATLAB work.', ...
    'CohortMeaning','Regression families were previously inspected. New numerical audit families use a separate seed but are synthetic, not new physical evidence.');
fatigue_write_json(fullfile(out,'benchmark_run.json'),result);
end
function value=directValue(mo,rho,loadScale,spectra,fp)
E=rho*mo.Ebase;F=loadScale*mo.F;K=mo.S*(eye(size(E))+E)*mo.S;
value=fatigue_goal(mo.H*(K\F),spectra,fp);
end
function value=predictValue(mo,rho,loadScale,spectra,fp)
E=rho*mo.Ebase;y=mo.Sinv*(loadScale*mo.F);h=mo.H*mo.Sinv;
value=fatigue_goal(h*(y-E*y),spectra,fp);
end
function models=readModels(T,bc)
ids=unique(T.Family)';models=cell(1,numel(ids));types={'K0','S','Sinv','Ebase','F','H'};
assert(all(ids==fix(ids)&ids>=0),'Fatigue:FamilyID','Family IDs must be nonnegative integers.');
for ii=1:numel(ids)
    cohort=unique(T.Cohort(T.Family==ids(ii)));assert(isscalar(cohort),'Fatigue:FamilyCohort','A family must have one cohort.');
    mo=struct('family',ids(ii),'cohort',char(cohort));
    for ti=1:numel(types)
        typ=types{ti};r=T(T.Family==ids(ii)&T.Type==string(typ),:);
        assert(~isempty(r),'Fatigue:MissingMatrix','Missing matrix.');
        assert(all(r.I>=1&r.I==fix(r.I))&&all(r.J>=1&r.J==fix(r.J)),'Fatigue:MatrixIndex','Indices must be one-based integers.');
        nr=max(r.I);nc=max(r.J);index=sub2ind([nr,nc],r.I,r.J);
        assert(numel(unique(index))==nr*nc&&height(r)==nr*nc,'Fatigue:MatrixCoverage','Dense matrix entries duplicated or missing.');
        A=zeros(nr,nc);A(index)=r.Value;assert(all(isfinite(A),'all'),'Fatigue:MatrixFinite','Matrix has nonfinite entries.');mo.(typ)=A;
    end
    n=bc.dimension;p=bc.output_points;c=bc.channels;
    assert(isequal(size(mo.K0),[n,n])&&isequal(size(mo.S),[n,n])&&isequal(size(mo.Sinv),[n,n]) ...
        &&isequal(size(mo.Ebase),[n,n])&&isequal(size(mo.F),[n,c])&&isequal(size(mo.H),[p,n]),'Fatigue:MatrixShape','Protocol dimensions differ.');
    assert(norm(mo.K0-mo.K0','fro')/norm(mo.K0,'fro')<1e-12&&norm(mo.Ebase-mo.Ebase','fro')<1e-12,'Fatigue:Symmetry','Matrix is not symmetric.');
    assert(norm(mo.S*mo.S-mo.K0,'fro')/norm(mo.K0,'fro')<1e-12&&norm(mo.S*mo.Sinv-eye(n),'fro')<1e-10,'Fatigue:MatrixFactor','Root/inverse factors inconsistent.');
    assert(norm(mo.Ebase,2)<=1+1e-12,'Fatigue:MatrixNorm','Perturbation norm exceeds one.');
    [~,flag]=chol((mo.K0+mo.K0')/2);assert(flag==0,'Fatigue:SPD','Fixture is not SPD.');models{ii}=mo;
end
end

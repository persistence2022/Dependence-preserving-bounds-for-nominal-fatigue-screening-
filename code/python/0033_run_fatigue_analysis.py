from pathlib import Path
from datetime import datetime, timezone
import argparse, csv, hashlib, io, json, os, platform, sys, time, zipfile
import xml.etree.ElementTree as ET
import numpy as np
from fatigue_core import (spectrum, parameters, beta_for_thickness, damage,
    damage_reference, interval, goal, goal_domain, goal_interval, coefficient_audit)

STAGE = Path(__file__).resolve().parents[2]
ROOT = STAGE.parent
DATA = ROOT/'Submission Materials'/'Code and Data'
NS = {'s': 'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
OUT = None
WRITTEN = []

def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def relative(p): return str(Path(p).relative_to(ROOT)).replace('\\', '/')
def load_rows(p):
    with Path(p).open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def write(name, records):
    if not records: return
    p = OUT/name
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0])); w.writeheader(); w.writerows(records)
    WRITTEN.append(p)
def numeric_region(xml):
                                                                                     
    a = np.full((130,129), np.nan)
    for c in ET.fromstring(xml).findall('.//s:c', NS):
        ref = c.attrib['r']; j = 0
        for x in ref:
            if x.isalpha(): j = 26*j+ord(x.upper())-64
        i = int(''.join(x for x in ref if x.isdigit()))
        required = (i == 2 and 2 <= j <= 129) or (3 <= i <= 130 and 1 <= j <= 129)
        if not required: continue
        v = c.find('s:v', NS)
        if c.attrib.get('t') not in (None, 'n') or v is None or c.find('s:f', NS) is not None:
            raise ValueError('Expected explicit numeric spectrum cell at '+ref)
        try: a[i-1,j-1] = float(v.text)
        except (ValueError, TypeError): raise ValueError('Invalid numeric spectrum cell '+ref)
    if not np.all(np.isfinite(a[1,1:])) or not np.all(np.isfinite(a[2:,:])):
        raise ValueError('Missing or non-finite numeric spectrum cell; blank is not zero')
    return a

def read_spectra():
    pp = DATA/'Raw_Data/original_matlab/data/Markov_matrices.xlsx'
    out = {}; qc = []; bins = []
    with zipfile.ZipFile(pp) as z:
        rels = {e.attrib['Id']:e.attrib['Target'] for e in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        for sh in ET.fromstring(z.read('xl/workbook.xml')).find('s:sheets', NS):
            ch = sh.attrib['name']
            if ch not in ('My','Mz'): continue
            target = rels[sh.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']].lstrip('/')
            if not target.startswith('xl/'): target = 'xl/'+target
            a = numeric_region(z.read(target)); n = a[2:,1:]
            if np.any(n < 0) or np.any(a[1,1:] < 0): raise ValueError('Negative count/range in '+ch)
            mm = np.repeat(a[2:,0],128)*1e6; rr = np.tile(a[1,1:],128)*1e6
            sp = spectrum(mm, rr, n.ravel()); out[ch] = sp
            for m,r,c in zip(sp.mean,sp.range,sp.count): bins.append(dict(Channel=ch,Mean_Nmm=m,Range_Nmm=r,Count=c))
            qc.append(dict(Channel=ch,NumericDataCells=16640,PositiveBins=len(sp.count),ZeroCountBins=sp.dropped_zero_count,TotalCount=float(sum(sp.count)),ZeroRangePositiveBins=int(sum(sp.range==0)),MissingNumericCells=0,NegativeCounts=0,Policy='All 16640 required cells explicit finite numeric; zero count omitted only after validation'))
    if set(out) != {'My','Mz'}: raise ValueError('Exactly My and Mz sheets required')
    write('spectra_bins.csv',bins); write('spectra_qc.csv',qc)
    return out

def validate_modules(specs,cfg):
    checks = []
    def record(name,passed,detail=''):
        assert passed, name+': '+detail
        checks.append(dict(Test=name,Passed=bool(passed),Detail=detail))
    def rejects(name,fn):
        try: fn()
        except (ValueError,FloatingPointError): record(name,True); return
        record(name,False,'invalid input accepted')
    rejects('length_mismatch',lambda:spectrum([1,2],[1],[1]))
    rejects('negative_count',lambda:spectrum([1],[1],[-1]))
    rejects('negative_range',lambda:spectrum([1],[-1],[1]))
    rejects('nan_mean',lambda:spectrum([np.nan],[1],[1]))
    rejects('inf_count',lambda:spectrum([1],[1],[np.inf]))
    rejects('nonvector_input',lambda:spectrum([[1]],[[1]],[[1]]))
    rejects('nan_coefficient',lambda:damage([np.nan],specs['My'],cfg))
    rejects('inverted_interval',lambda:interval([1],[0],specs['My'],cfg))
    rejects('missing_numeric_cell',lambda:numeric_region('<worksheet xmlns="'+NS['s']+'"><sheetData/></worksheet>'))
    sc = cfg['fatigue_parameters']['S_corr_MPa']
    z = spectrum([1,0],[0,1],[0,1]);d,v=damage([sc],z,cfg,return_domain=True)
    record('zero_count_pole_ignored',bool(v[0] and np.isfinite(d[0])))
    d,v=damage([sc],spectrum([1],[0],[1]),cfg,return_domain=True)
    record('positive_count_zero_range_pole_invalid',bool(not v[0] and np.isinf(d[0])))
    d,v=damage([sc],spectrum([1],[1],[1]),cfg,return_domain=True)
    record('positive_count_positive_range_pole_invalid',bool(not v[0] and np.isinf(d[0])))
    d,v=damage([sc],spectrum([1],[1],[0]),cfg,return_domain=True)
    record('all_zero_count_zero_damage',bool(v[0] and d[0]==0))
                                                                            
    av,ex,n = coefficient_audit(np.array([0.,1e-8]),np.array([1e6,1e-8]),np.array([1e6,0.]),1e-20,1e-10)
    record('componentwise_mixed_scale_tolerance',n==1 and ex>0)
    testcfg=json.loads(json.dumps(cfg));testcfg['fatigue_parameters']['beta_base']*=1.1
    a=np.array([1e-9]);base=damage(a,specs['My'],cfg)[0]
    record('beta_configuration_drives_kernel',damage(a,specs['My'],testcfg)[0]>base)
    testcfg=json.loads(json.dumps(cfg));testcfg['fatigue_parameters']['S_corr_MPa']*=1.1
    record('Scorr_configuration_drives_kernel',damage(a,specs['My'],testcfg)[0]<base)
    testcfg=json.loads(json.dumps(cfg));testcfg['fatigue_parameters']['sn_classes']['other']['log10_a1']+=.1;testcfg['fatigue_parameters']['sn_classes']['other']['log10_a2']+=.1
    record('SN_configuration_drives_kernel',np.allclose(damage(a,specs['My'],testcfg),base*10**(-.1),rtol=3e-15,atol=0))
    rng=np.random.default_rng(410)
    for k in range(80):
        s=specs[('My','Mz')[k%2]];l,u=np.sort(rng.uniform(-3e-9,3e-9,2));L,U,_=interval([l],[u],s,cfg)
        vv=damage(np.linspace(l,u,101),s,cfg);err=max(float(L[0]-min(vv)),float(max(vv)-U[0]),0.)
        pol=max(abs(damage([l,u],s,cfg)-damage([-l,-u],spectrum(-s.mean,s.range,s.count),cfg)))
        record('interval_polarity_'+str(k),err<=1e-10 and pol<=1e-10,'bound_error='+str(err)+';polarity_error='+str(pol))
    write('module_checks.csv',checks)
    return len(checks)

def import_models():
    rr=load_rows(STAGE/'00_baseline/benchmark_model_entries.csv');models=[]
    for family in sorted({int(r['Family']) for r in rr}):
        mo=dict(family=family,cohort='regression')
        for typ in ('K0','S','Sinv','Ebase','F','H'):
            vv=[r for r in rr if int(r['Family'])==family and r['Type']==typ]
            a=np.full((max(int(r['I']) for r in vv),max(int(r['J']) for r in vv)),np.nan)
            for r in vv:a[int(r['I'])-1,int(r['J'])-1]=float(r['Value'])
            if np.any(~np.isfinite(a)):raise ValueError('Missing model entry')
            mo[typ]=a
        models.append(mo)
    return models

def new_models(cfg,specs):
    rng=np.random.default_rng(cfg['new_audit_seed']);bc=cfg['controlled_benchmark'];n=bc['dimension'];p=bc['output_points'];models=[]
    for local in range(bc['new_audit_families']):
        q,_=np.linalg.qr(rng.normal(size=(n,n)));lam=np.geomspace(1.,10**(2+local%4),n)
        s=(q*np.sqrt(lam))@q.T;si=(q/np.sqrt(lam))@q.T;k0=(q*lam)@q.T
        v,_=np.linalg.qr(rng.normal(size=(n,n)));ev=np.linspace(-1,1,n);rng.shuffle(ev);eb=(v*ev)@v.T
        y,_=np.linalg.qr(rng.normal(size=(n,2)));f=s@y
        h=rng.normal(size=(p,2))@y.T+.3*rng.normal(size=(p,n))/np.sqrt(n);raw=h@y
        low=0.;high=1e-7/max(abs(raw).ravel())
        for _ in range(42):
            mid=(low+high)/2
            if goal(raw*mid,specs,cfg)<bc['nominal_preparation_target']:low=mid
            else:high=mid
        h*=(low+high)/2
        models.append(dict(family=8+local,cohort='new_numerical_audit',K0=k0,S=s,Sinv=si,Ebase=eb,F=f,H=h@s))
    return models

def export_models(models):
    entries=[]
    for mo in models:
        for typ in ('K0','S','Sinv','Ebase','F','H'):
            for i in range(mo[typ].shape[0]):
                for j in range(mo[typ].shape[1]):entries.append(dict(Cohort=mo['cohort'],Family=mo['family'],Type=typ,I=i+1,J=j+1,Value=float(mo[typ][i,j])))
    write('benchmark_model_entries.csv',entries)

def construct(mo,rho,load):
    E=rho*mo['Ebase'];K=mo['S']@(np.eye(E.shape[0])+E)@mo['S']
    return dict(E=E,K=K,F=load*mo['F'],H=mo['H'],Sinv=mo['Sinv'],rho=rho)

def direct(problem,specs,cfg):
    t=time.perf_counter();u=np.linalg.solve(problem['K'],problem['F']);a=problem['H']@u;linear=time.perf_counter()-t
    t=time.perf_counter();J=goal(a,specs,cfg);kernel=time.perf_counter()-t
    return dict(J=J,a=a,u=u,linear=linear,kernel=kernel,bound=0.,fallback=0.)

def prediction(problem,specs,cfg):
    t=time.perf_counter();y=problem['Sinv']@problem['F'];h=problem['H']@problem['Sinv'];a=h@(y-problem['E']@y);linear=time.perf_counter()-t
    t=time.perf_counter();J=goal(a,specs,cfg);kernel=time.perf_counter()-t
    return dict(J=J,a=a,linear=linear,kernel=kernel,bound=0.,fallback=0.)

def screened(problem,specs,cfg,capture=False):

    E=problem['E'];rho=problem['rho'];tau=cfg['threshold'];bc=cfg['controlled_benchmark']
    if not np.isfinite(rho) or not 0<=rho<1:raise ValueError('Certified synthetic rho must lie in [0,1)')
    linear=kernel=bound=fallback_time=0.;trace=[]
    t=time.perf_counter();y=problem['Sinv']@problem['F'];h=problem['H']@problem['Sinv'];v=y.copy();x=v.copy();hn=np.linalg.norm(h,axis=1);linear+=time.perf_counter()-t
    dec='unresolved';nprod=0
    for order in range(bc['maximum_series_order']+1):
        t=time.perf_counter();nxt=-E@v;nprod+=y.shape[1];a=h@x;linear+=time.perf_counter()-t
        t=time.perf_counter();rad=hn[:,None]*np.linalg.norm(nxt,axis=0)[None,:]/(1-rho);lo=a-rad;hi=a+rad;bound+=time.perf_counter()-t
        t=time.perf_counter();L,U,domain=goal_interval(lo,hi,specs,cfg);kernel+=time.perf_counter()-t
        if order==0:initial=(L,U)
        if capture:trace.append(dict(Order=order,Lower=L,Upper=U,Width=U-L,MaxCoefficientRadius=float(rad.max()),lo=lo.copy(),hi=hi.copy(),DomainValid=domain))
        numerically_finite=bool(np.isfinite(L) and np.isfinite(U))
        if domain and numerically_finite and U<=tau:dec='pass';break
        if domain and numerically_finite and L>tau:dec='fail';break
        x+=nxt;v=nxt
    fallback=dec=='unresolved';J=np.nan;interval_domain=domain;reference_domain=None
    if fallback:
        t=time.perf_counter();rr=direct(problem,specs,cfg);J=rr['J']
        reference_domain=goal_domain(rr['a'],specs,cfg);domain=reference_domain
        fallback_time=time.perf_counter()-t
        dec=('pass' if J<=tau else 'fail') if domain and np.isfinite(J) else ('domain_invalid' if not domain else 'numerical_invalid')
    return dict(Lower=L,Upper=U,InitialLower=initial[0],InitialUpper=initial[1],Decision=dec,Fallback=fallback,LastOrder=order,MatrixVectorProducts=nprod,DomainValid=domain,IntervalDomainValid=interval_domain,ReferenceDomainValid=reference_domain,J=J,linear=linear,kernel=kernel,bound=bound,fallback=fallback_time,trace=trace)

def optimization_audit(specs,cfg):
    records=[];rng=np.random.default_rng(6731)
    for ch,sp in specs.items():
        for count in (8,228):
            a=rng.uniform(-3e-9,3e-9,count);cls=rng.integers(1,4,count);b=cfg['fatigue_parameters']['beta_base']*rng.uniform(1,1.3,count)
            for mean in (True,False):
                old=damage_reference(a,sp,cfg,cls,b,mean);new=damage(a,sp,cfg,cls,b,mean)
                err=float(max(abs(old-new)));rel=float(max(abs(old-new)/np.maximum(abs(old),1e-300)))
                assert np.allclose(old,new,rtol=3e-14,atol=1e-15)
                times={}
                for name,fn in [('unoptimized',damage_reference),('optimized',damage)]:
                    samples=[]
                    for _ in range(5):
                        t=time.perf_counter();fn(a,sp,cfg,cls,b,mean);samples.append(time.perf_counter()-t)
                    times[name]=float(np.median(samples))
                records.append(dict(Test='kernel',Channel=ch,Rows=count,MeanCorrection=mean,AbsoluteError=err,RelativeError=rel,Legacy_seconds=times['unoptimized'],Optimized_seconds=times['optimized'],Speedup=times['unoptimized']/times['optimized'],Passed=True))
            lo=a-rng.uniform(0,1e-9,count);hi=a+rng.uniform(0,1e-9,count)
            def old_interval():
                lower=damage_reference(np.clip(0.,lo,hi),sp,cfg,cls,b)
                upper=np.maximum(damage_reference(lo,sp,cfg,cls,b),damage_reference(hi,sp,cfg,cls,b))
                return np.r_[lower,upper]
            def fast_interval():
                lower,upper,_=interval(lo,hi,sp,cfg,cls,b)
                return np.r_[lower,upper]
            old=old_interval();new=fast_interval();err=float(max(abs(old-new)));rel=float(max(abs(old-new)/np.maximum(abs(old),1e-300)))
            assert np.allclose(old,new,rtol=3e-14,atol=1e-15)
            times={}
            for name,fn in [('unoptimized',old_interval),('optimized',fast_interval)]:
                samples=[]
                for _ in range(5):
                    t=time.perf_counter();fn();samples.append(time.perf_counter()-t)
                times[name]=float(np.median(samples))
            records.append(dict(Test='interval',Channel=ch,Rows=count,MeanCorrection=True,AbsoluteError=err,RelativeError=rel,Legacy_seconds=times['unoptimized'],Optimized_seconds=times['optimized'],Speedup=times['unoptimized']/times['optimized'],Passed=True))
    write('core_optimization_equivalence.csv',records)
    return dict(cases=len(records),max_relative_error=max(r['RelativeError'] for r in records))

def benchmark(models,specs,cfg,quick=False):
    bc=cfg['controlled_benchmark'];allrows=[];traces=[];cost=[];branch=[];tola=bc['coefficient_absolute_tolerance'];tolr=bc['coefficient_relative_tolerance'];tol=bc['numeric_tolerance']
    selected=models[:1] if quick else models
    for mo in selected:
        for rho in bc['rho_values'][:1] if quick else bc['rho_values']:
            for load in bc['load_scale_values'][:1] if quick else bc['load_scale_values']:
                identity=dict(Cohort=mo['cohort'],Family=mo['family'],Role='regression_existing' if mo['cohort']=='regression' else 'new_numerical_audit',Rho=rho,LoadScale=load)
                t=time.perf_counter();problem=construct(mo,rho,load);construct_seconds=time.perf_counter()-t
                t=time.perf_counter();ref=direct(problem,specs,cfg);reference_seconds=time.perf_counter()-t
                pred=prediction(problem,specs,cfg)
                screen=screened(problem,specs,cfg,capture=True)
                audit_start=time.perf_counter();av=ev=uv=lv=0.;nfail=0
                for r in screen['trace']:
                    cv,ex,n=coefficient_audit(r['lo'],r['hi'],ref['a'],tola,tolr);av=max(av,cv);ev=max(ev,ex);nfail+=n
                    uv=max(uv,max(ref['J']-r['Upper'],0.));lv=max(lv,max(r['Lower']-ref['J'],0.))
                    traces.append(dict(**identity,**{k:v for k,v in r.items() if k not in ('lo','hi')},Reference=ref['J'],CoefficientViolation=cv,CoefficientToleranceExcess=ex,CoefficientComponentsOutsideTolerance=n,UpperViolation=max(ref['J']-r['Upper'],0.),LowerViolation=max(r['Lower']-ref['J'],0.)))
                wrongpass=screen['Decision']=='pass' and ref['J']>cfg['threshold']+tol;wrongfail=screen['Decision']=='fail' and ref['J']<cfg['threshold']-tol
                assert ev==0 and uv<=tol and lv<=tol and not wrongpass and not wrongfail
                audit_seconds=time.perf_counter()-audit_start
                eq=float(np.linalg.norm(problem['K']@ref['u']-problem['F'])/np.linalg.norm(problem['F']))
                out=dict(**identity,Reference=ref['J'],FirstOrderPrediction=pred['J'],PredictionRelativeError=abs(pred['J']-ref['J'])/max(abs(ref['J']),1e-300),PredictionWrongPass=bool(pred['J']<=cfg['threshold'] and ref['J']>cfg['threshold']+tol),PredictionWrongFail=bool(pred['J']>cfg['threshold'] and ref['J']<cfg['threshold']-tol),Lower=screen['Lower'],Upper=screen['Upper'],InitialLower=screen['InitialLower'],InitialUpper=screen['InitialUpper'],InitialWidth=screen['InitialUpper']-screen['InitialLower'],FinalWidth=screen['Upper']-screen['Lower'],Decision=screen['Decision'],WrongPass=wrongpass,WrongFail=wrongfail,Fallback=screen['Fallback'],LastOrder=screen['LastOrder'],MatrixVectorProducts=screen['MatrixVectorProducts'],DomainStatus='valid' if screen['DomainValid'] else 'refined_or_fallback_required',CoefficientViolation=av,CoefficientToleranceExcess=ev,CoefficientComponentsOutsideTolerance=nfail,UpperViolation=uv,LowerViolation=lv,EquilibriumRelativeResidual=eq,SharedConstruction_seconds=construct_seconds,ReferenceAuditSolve_seconds=reference_seconds,CoverageAudit_seconds=audit_seconds)
                allrows.append(out)
                methods=[('direct',direct),('prediction',prediction),('screened',screened)]
                for _,fn in methods:
                    for _ in range(bc['timing_warmups']):fn(problem,specs,cfg)
                for rep in range(bc['timing_repeats']):
                    order=methods[rep%3:]+methods[:rep%3]
                    for method,fn in order:
                        t=time.perf_counter();rr=fn(problem,specs,cfg);elapsed=time.perf_counter()-t
                        cost.append(dict(**identity,Repeat=rep,Method=method,Online_seconds=elapsed,Linear_seconds=rr['linear'],Kernel_seconds=rr['kernel'],Bound_seconds=rr['bound'],Fallback_seconds=rr['fallback'],SharedConstruction_seconds=construct_seconds,TimingScope='Online method evaluation excluding reference comparison, verification and file output.'))
                branch.append(dict(**identity,InitialBranch=('pass' if screen['InitialUpper']<=cfg['threshold'] else 'fail' if screen['InitialLower']>cfg['threshold'] else 'unresolved'),FinalBranch=screen['Decision'],Order=screen['LastOrder'],InitialWidth=out['InitialWidth'],FinalWidth=out['FinalWidth'],Fallback=screen['Fallback']))
    write('benchmark_cases.csv',allrows);write('benchmark_refinement.csv',traces);write('core_cost_repeats.csv',cost);write('core_refinement_branches.csv',branch)
    summaries=[];costsum=[]
    for cohort in sorted({r['Cohort'] for r in allrows}):
        rr=[r for r in allrows if r['Cohort']==cohort]
        summaries.append(dict(Cohort=cohort,Families=len({r['Family'] for r in rr}),Cases=len(rr),WrongPass=sum(r['WrongPass'] for r in rr),WrongFail=sum(r['WrongFail'] for r in rr),FirstOrderWrongPass=sum(r['PredictionWrongPass'] for r in rr),FirstOrderWrongFail=sum(r['PredictionWrongFail'] for r in rr),Fallback=sum(r['Fallback'] for r in rr),MeanLastOrder=float(np.mean([r['LastOrder'] for r in rr])),MaxUpperViolation=max(r['UpperViolation'] for r in rr),MaxLowerViolation=max(r['LowerViolation'] for r in rr),MaxCoefficientViolation=max(r['CoefficientViolation'] for r in rr),MaxCoefficientToleranceExcess=max(r['CoefficientToleranceExcess'] for r in rr),MaxEquilibriumResidual=max(r['EquilibriumRelativeResidual'] for r in rr),MaxFirstOrderRelativeError=max(r['PredictionRelativeError'] for r in rr),InitialUnresolved=sum(r['InitialLower']<=cfg['threshold']<r['InitialUpper'] for r in rr)))
        for method in ('direct','prediction','screened'):
            cc=[r for r in cost if r['Cohort']==cohort and r['Method']==method];totals=[sum(r['Online_seconds'] for r in cc if r['Repeat']==i) for i in range(bc['timing_repeats'])]
            costsum.append(dict(Cohort=cohort,Method=method,Cases=len(rr),Repeats=bc['timing_repeats'],MedianOnline_seconds=float(np.median(totals)),MinOnline_seconds=min(totals),MaxOnline_seconds=max(totals),MedianLinear_seconds=float(np.median([sum(r['Linear_seconds'] for r in cc if r['Repeat']==i) for i in range(bc['timing_repeats'])])),MedianKernel_seconds=float(np.median([sum(r['Kernel_seconds'] for r in cc if r['Repeat']==i) for i in range(bc['timing_repeats'])])),MedianBound_seconds=float(np.median([sum(r['Bound_seconds'] for r in cc if r['Repeat']==i) for i in range(bc['timing_repeats'])])),MedianFallback_seconds=float(np.median([sum(r['Fallback_seconds'] for r in cc if r['Repeat']==i) for i in range(bc['timing_repeats'])])),SharedConstruction_seconds=sum(r['SharedConstruction_seconds'] for r in rr),ReferenceAuditSolve_seconds=sum(r['ReferenceAuditSolve_seconds'] for r in rr),CoverageAudit_seconds=sum(r['CoverageAudit_seconds'] for r in rr)))
    write('benchmark_summary.csv',summaries)
    return dict(cases=len(allrows),trace_rows=len(traces),summaries=summaries),costsum

def archive_analysis(specs,cfg):
    records=load_rows(DATA/'expected_target/global_coverage/all_four_step_decomposition.csv');sources={}
    for p in (DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal').rglob('member_summary.csv'):
        case=p.parents[1].name
        if case in {r['CaseID'] for r in records}:sources[case]={int(r['ElementID']):r for r in load_rows(p)}
    outputs=[];summary=[];errors=[]
    for case in sorted(sources):
        for transform in ('original','paired_symmetric','zero_mean','mean_reversed'):
            rr=[r for r in records if r['CaseID']==case and r['Spectrum']==transform];cls=np.array([int(r['MemberClass']) for r in rr]);tt=np.array([float(sources[case][int(r['ElementID'])]['T_mm']) for r in rr]);beta=beta_for_thickness(tt,cfg)
            signed=np.zeros(len(rr));upper=np.zeros(len(rr));pol=np.zeros(len(rr));no_mean=np.zeros(len(rr));positive=np.zeros(len(rr));positive_flip=np.zeros(len(rr))
            for ch,s in specs.items():
                m,r,n=s.mean,s.range,s.count
                if transform=='paired_symmetric':sp=spectrum(np.r_[m,-m],np.r_[r,r],np.r_[n/2,n/2])
                elif transform=='zero_mean':sp=spectrum(m*0,r,n)
                elif transform=='mean_reversed':sp=spectrum(-m,r,n)
                else:sp=s
                c=np.array([float(v['SignedTransfer'+ch]) for v in rr]);env=np.array([float(v['EnvelopeTransfer'+ch]) for v in rr]);rev=spectrum(-sp.mean,sp.range,sp.count)
                signed+=damage(c,sp,cfg,cls,beta);upper+=np.maximum(damage(env,sp,cfg,cls,beta),damage(-env,sp,cfg,cls,beta));no_mean+=damage(c,sp,cfg,cls,beta,False);pol+=damage(-c,rev,cfg,cls,beta);positive+=damage(env,sp,cfg,cls,beta);positive_flip+=damage(env,rev,cfg,cls,beta)
            expected=np.array([float(r['J4CommonSigned']) for r in rr]);eu=np.array([float(r['JPlusMinus']) for r in rr]);err=max(float(max(abs(signed-expected)/np.maximum(abs(expected),1e-300))),float(max(abs(upper-eu)/np.maximum(abs(eu),1e-300))))
            assert err<2e-12 and max(abs(pol-signed))<1e-10;errors.append(err)
            for k,r in enumerate(rr):outputs.append(dict(CaseID=case,Spectrum=transform,ElementID=int(r['ElementID']),MemberClass=int(cls[k]),Signed=signed[k],SignCompleteUpper=upper[k],NoMeanAtSameArchivedPoint=no_mean[k],PositiveEnvelope=positive[k],RelabelledPositiveEnvelope=positive_flip[k],PolarityDifference=pol[k]-signed[k],BoundRatio=upper[k]/max(signed[k],1e-300),PositiveEnvelopeBelowSigned=bool(positive[k]+1e-12<signed[k])))
            summary.append(dict(CaseID=case,Spectrum=transform,Rows=len(rr),SignedMax=float(max(signed)),UpperMax=float(max(upper)),PositiveEnvelopeMax=float(max(positive)),RelabelledPositiveEnvelopeMax=float(max(positive_flip)),Violations=int(sum(positive+1e-12<signed)),MaxBoundRatio=float(max(upper/np.maximum(signed,1e-300))),MedianBoundRatio=float(np.median(upper/np.maximum(signed,1e-300))),MaxReproductionRelativeError=err))
    write('archive_member_analysis.csv',outputs);write('archive_summary.csv',summary)
    return dict(rows=len(outputs),max_relative_error=max(errors),new_structural_solves=0)

def domain_cases(cfg):
    sc=cfg['fatigue_parameters']['S_corr_MPa'];rr=[]
    for label,m,r,n,a in [('valid',1.,1.,1.,sc*.5),('zero_count_pole',1.,0.,0.,sc),('zero_range_positive_count_pole',1.,0.,1.,sc),('positive_count_pole',1.,1.,1.,sc),('above_pole',1.,1.,1.,1.01*sc),('negative_branch',1.,1.,1.,-sc)]:
        d,v=damage([a],spectrum([m],[r],[n]),cfg,return_domain=True)
        rr.append(dict(Case=label,Mean_Nmm=m,Range_Nmm=r,Count=n,Coefficient=a,DomainValid=bool(v[0]),NominalIndex=float(d[0]),Decision=('pass' if d[0]<=cfg['threshold'] else 'fail') if v[0] else 'domain_invalid',PhysicalFailureClaim=False))
    write('core_domain_cases.csv',rr)

def parameter_sensitivity(specs,cfg):
                                                                                   
    records=[r for r in load_rows(DATA/'expected_target/global_coverage/all_four_step_decomposition.csv') if r['Spectrum']=='original'];sources={}
    for p in (DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal').rglob('member_summary.csv'):
        case=p.parents[1].name
        if case in {r['CaseID'] for r in records}:sources[case]={int(r['ElementID']):r for r in load_rows(p)}
    detail=[];summary=[]
    for case in sorted(sources):
        rr=[r for r in records if r['CaseID']==case];cls=np.array([int(r['MemberClass']) for r in rr]);tt=np.array([float(sources[case][int(r['ElementID'])]['T_mm']) for r in rr]);beta=beta_for_thickness(tt,cfg)
        baseline=None
                                                                              
        for factor,mean in [(1.,True),(.8,True),(1.2,True),(1.5,True),(1.,False)]:
            pcfg=json.loads(json.dumps(cfg));pcfg['fatigue_parameters']['S_corr_MPa']*=factor
            signed=np.zeros(len(rr));upper=np.zeros(len(rr));positive=np.zeros(len(rr));valid=np.ones(len(rr),dtype=bool)
            for ch,sp in specs.items():
                a=np.array([float(r['SignedTransfer'+ch]) for r in rr]);env=np.array([float(r['EnvelopeTransfer'+ch]) for r in rr])
                ds,vs=damage(a,sp,pcfg,cls,beta,mean,True);dp,vp=damage(env,sp,pcfg,cls,beta,mean,True);dn,vn=damage(-env,sp,pcfg,cls,beta,mean,True)
                signed+=ds;positive+=dp;upper+=np.maximum(dp,dn);valid &= vs&vp&vn
            if factor==1 and mean:baseline=signed.copy()
            label='S_corr_x'+str(factor) if mean else 'range_only_same_archived_point'
            for i,r in enumerate(rr):detail.append(dict(CaseID=case,ElementID=int(r['ElementID']),MemberClass=int(cls[i]),Scenario=label,S_corr_MPa=pcfg['fatigue_parameters']['S_corr_MPa'],MeanCorrection=mean,SignedAtSameArchivedPoint=signed[i],SignCompleteUpper=upper[i],PositiveEnvelope=positive[i],DomainValid=bool(valid[i]),SignedRatioToNominal=signed[i]/baseline[i],Interpretation='Exploratory deterministic scenario at the retained archived critical point.'))
            summary.append(dict(CaseID=case,Scenario=label,S_corr_MPa=pcfg['fatigue_parameters']['S_corr_MPa'],MeanCorrection=mean,Members=len(rr),SignedMaxAtArchivedPoints=float(max(signed)),UpperMax=float(max(upper)),PositiveEnvelopeMax=float(max(positive)),DomainInvalidMembers=int(sum(~valid)),PositiveEnvelopeBelowSigned=int(sum(positive+1e-12<signed)),MedianSignedRatioToNominal=float(np.median(signed/baseline)),MaxSignedRatioToNominal=float(max(signed/baseline)),Interpretation='Scenario comparisons at the same archived evaluation points.'))
    write('core_parameter_sensitivity_members.csv',detail);write('core_parameter_sensitivity_summary.csv',summary)
    return dict(scenarios=5,member_scenarios=len(detail),invalid=sum(not r['DomainValid'] for r in detail))

def model_checks(models,specs,cfg):
    rr=[]
    for mo in models:
        s=mo['S'];si=mo['Sinv'];k=mo['K0'];e=mo['Ebase'];n=len(k)
        inverse=float(np.linalg.norm(si@s-np.eye(n),2));square=float(np.linalg.norm(s@s-k,2)/np.linalg.norm(k,2));rho=float(np.linalg.norm(e,2));mineig=float(np.linalg.eigvalsh(k).min())
        nominal=goal(mo['H']@np.linalg.solve(k,mo['F']),specs,cfg)
        target=cfg['controlled_benchmark']['nominal_preparation_target'] if mo['cohort']=='new_numerical_audit' else .65
        target_error=abs(nominal-target)

        target_ok=target_error<1e-9 if mo['cohort']=='new_numerical_audit' else True
        passed=inverse<1e-11 and square<1e-11 and abs(rho-1)<1e-12 and mineig>0 and target_ok
        assert passed
        rr.append(dict(Cohort=mo['cohort'],Family=mo['family'],Dimension=n,OutputPoints=mo['H'].shape[0],InverseResidualNorm=inverse,SquareRelativeResidualNorm=square,EbaseSpectralNorm=rho,K0MinimumEigenvalue=mineig,NominalGoal=nominal,PreparationTarget=target,PreparationTargetError=target_error,Passed=passed,PhysicalCalibration=False))
    write('core_model_checks.csv',rr)

def runtime():
    buf=io.StringIO()
    from contextlib import redirect_stdout
    with redirect_stdout(buf):np.show_config()
    return dict(python=sys.version,executable=sys.executable,numpy=np.__version__,platform=platform.platform(),numpy_config=buf.getvalue(),thread_environment={k:os.environ.get(k) for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS')})

def main():
    global OUT
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['modules','smoke','formal'],default='formal');ap.add_argument('--force',action='store_true');opt=ap.parse_args()
    OUT=STAGE/'05_results'/opt.mode;OUT.mkdir(parents=True,exist_ok=True)
    configpath=STAGE/'02_protocol/protocol.json';cfg=json.loads(configpath.read_text(encoding='utf-8'));parameters(cfg)

    p=cfg['fatigue_parameters'];expected=(345.,1.265,25.,.25,11.855,15.091,11.261,14.101)
    actual=(p['S_corr_MPa'],p['beta_base'],p['thickness_reference_mm'],p['thickness_exponent'],p['sn_classes']['1']['log10_a1'],p['sn_classes']['1']['log10_a2'],p['sn_classes']['other']['log10_a1'],p['sn_classes']['other']['log10_a2'])
    if opt.mode=='formal' and actual!=expected:raise ValueError('Formal archive regression requires inherited fatigue parameters. Use a separately versioned sensitivity workflow for changed material values; modules/smoke accept them.')

    candidates=[configpath,DATA/'Raw_Data/original_matlab/data/Markov_matrices.xlsx',Path(__file__),Path(__file__).with_name('fatigue_core.py')]
    if opt.mode!='modules':candidates+=[STAGE/'00_baseline/benchmark_model_entries.csv']
    if opt.mode=='formal':candidates+=[DATA/'expected_target/global_coverage/all_four_step_decomposition.csv']+sorted((DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal').rglob('member_summary.csv'))
    bindings=[dict(path=relative(p),sha256=digest(p)) for p in candidates];env=runtime()
    identity=hashlib.sha256(json.dumps(dict(mode=opt.mode,bindings=bindings,runtime=env),sort_keys=True).encode()).hexdigest()
    logfile=OUT/'run.json'
    if logfile.exists() and not opt.force:
        old=json.loads(logfile.read_text(encoding='utf-8'))
        if old.get('cache_key')==identity and old.get('output_hashes') and all((OUT/k).exists() and digest(OUT/k)==v for k,v in old['output_hashes'].items()):
            event=dict(status='verified_cache_hit_not_new_execution',mode=opt.mode,cache_key=identity,verified_utc=datetime.now(timezone.utc).isoformat(),original_run_id=old['run_id'])
            (OUT/'cache_event.json').write_text(json.dumps(event,indent=2),encoding='utf-8');print(json.dumps(event));return
    start=time.perf_counter();began=datetime.now(timezone.utc);run_id=began.strftime('%Y%m%dT%H%M%S%fZ')
    sp=read_spectra();result=dict(module_tests=validate_modules(sp,cfg));domain_cases(cfg)
    if opt.mode!='modules':
        result['optimization']=optimization_audit(sp,cfg)
        t=time.perf_counter();oldmodels=import_models();import_seconds=time.perf_counter()-t
        t=time.perf_counter();freshmodels=new_models(cfg,sp);generation_seconds=time.perf_counter()-t
        models=oldmodels+freshmodels;model_checks(models,sp,cfg);export_models(models)
        result['preparation']=dict(regression_input_import_seconds=import_seconds,new_audit_model_generation_seconds=generation_seconds)
        result['benchmark'],costs=benchmark(models,sp,cfg,opt.mode=='smoke')
        for r in costs:
            shared=import_seconds if r['Cohort']=='regression' else generation_seconds
            r['SharedModelPreparation_seconds']=shared;r['MedianTotalWithShared_seconds']=r['MedianOnline_seconds']+r['SharedConstruction_seconds']+shared
            r['Scope']='Input import or synthetic model generation is allocated equally across methods within each cohort. Online cost excludes independent verification.'
        write('core_cost_summary.csv',costs)
    if opt.mode=='formal':
        result['archive']=archive_analysis(sp,cfg)
        result['parameter_sensitivity']=parameter_sensitivity(sp,cfg)
    result.update(status='fresh_executed_and_numerically_verified',mode=opt.mode,run_id=run_id,started_utc=began.isoformat(),finished_utc=datetime.now(timezone.utc).isoformat(),elapsed_seconds=time.perf_counter()-start,matlab_executed=False,cache_key=identity,runtime=env,source_bindings=bindings,output_hashes={p.name:digest(p) for p in WRITTEN},output_policy='Only files written by this exact mode/run are bound; unrelated or stale CSVs are excluded.')
    raw=json.dumps(result,indent=2,ensure_ascii=False);logfile.write_text(raw,encoding='utf-8')
    records=OUT/'run_records';records.mkdir(exist_ok=True);(records/(run_id+'.json')).write_text(raw,encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k not in ('runtime','source_bindings','output_hashes')},ensure_ascii=False,indent=2))

if __name__=='__main__':main()

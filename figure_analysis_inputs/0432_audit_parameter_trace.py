from pathlib import Path
from datetime import datetime, timezone
import csv, json, hashlib, re, sys, platform
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / 'Submission Materials/Code and Data'
def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
def write(name, data):
    with (HERE/name).open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(p): return p.relative_to(ROOT).as_posix()

protocol=dict(scope='Code/source semantics and same archived-point sensitivity; no new structural solve or new physical data',
    prior_scenario='S_corr=345 MPa for every member',
    comparison='S_corr=existing Q355 thickness-dependent Fy from code, interpreted hypothetically as a yield-based correction',
    frozen_point='Retain each archived critical point and My direction; no search for a new critical point',
    threshold=0.8, formal_parameter_change=False,
    independent_unit='Four release variants of one 228-member tower; 912 member-variant rows are correlated, not 912 experiments',
    no_substitution_to_510=True,
    additional_exploratory_scenario='470 MPa, stated Q355 lower tensile-strength bound in GB/T 1591-2018 Table 7 for these thicknesses; scenario, not measured calibration or automatic selection')
(HERE/'audit_protocol.json').write_text(json.dumps(protocol,ensure_ascii=False,indent=2),encoding='utf-8')

source=DATA/'expected_target/global_coverage/all_four_step_decomposition.csv'
rec=[r for r in rows(source) if r['Spectrum']=='original']
cases=sorted({r['CaseID'] for r in rec})
memfiles={p.parents[1].name:p for p in (DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal').rglob('member_summary.csv') if p.parents[1].name in cases}
assert len(memfiles)==4
cfgpath=DATA/'Raw_Data/original_matlab/embedded_definitions/lt_default_config.m'
cfg=cfgpath.read_text(encoding='utf-8-sig')
def vector(field):
    return [float(v.strip()) for v in re.search(r'cfg.Material.'+field+r' = \[([^\]]+)\]',cfg).group(1).split(',')]
thupper=vector('ThicknessUpper_mm'); fyvals=vector('Fy_MPa')
ultimate=float(re.search(r'cfg.Fatigue.UltimateStrength_MPa = ([\d.]+)',cfg).group(1))
assert ultimate==345
spfile=ROOT/'fatigue_analysis/05_results/formal/spectra_bins.csv'
spec={}
for ch in ('My','Mz'):
    rr=[r for r in rows(spfile) if r['Channel']==ch]
    spec[ch]=tuple(np.array([float(r[f]) for r in rr]) for f in ['Mean_Nmm','Range_Nmm','Count'])
def calc(a, sp, beta, a1, a2, sc):
    m,r,n=sp;den=1-np.maximum(a*m/sc,0)
    assert np.all(den>0)
    x=beta*abs(a)*r/den
    return float(np.sum(np.where(x < np.sqrt(a2/a1),n*x**5/a2,n*x**3/a1)))
detail=[];sens=[]
for case in cases:
    mr=rows(memfiles[case]); assert len(mr)==228
    mm={int(r['ElementID']):r for r in mr}
    for row in [r for r in rec if r['CaseID']==case]:
        e=int(row['ElementID']);m=mm[e];t=float(m['T_mm']);cl=int(row['MemberClass']);fy=fyvals[next(i for i,x in enumerate(thupper) if t<=x)]
        a1,a2=(10**11.855,10**15.091) if cl==1 else (10**11.261,10**14.101)
        beta=1.265*max(1,(t/25)**.25)
        d=dict(CaseID=case,ElementID=e,OriginalElementID=int(m['OriginalElementID']),MemberClass=cl,FAT=71 if cl==1 else 45,
            Diameter_mm=float(m['D_mm']),Thickness_mm=t,ConfigMaterial='Q355',ConfigFy_MPa=fy,FatigueScorr_MPa=ultimate,
            EqualToConfigFy=fy==ultimate,ThicknessFactor=max(1,(t/25)**.25),MemberSource=rel(memfiles[case]))
        detail.append(d)
        old=sum(calc(float(row['SignedTransfer'+ch]),sp,beta,a1,a2,345) for ch,sp in spec.items())
        new=sum(calc(float(row['SignedTransfer'+ch]),sp,beta,a1,a2,fy) for ch,sp in spec.items())
        ult470=sum(calc(float(row['SignedTransfer'+ch]),sp,beta,a1,a2,470) for ch,sp in spec.items())
        oldupper=sum(max(calc(float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,345),calc(-float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,345)) for ch,sp in spec.items())
        newupper=sum(max(calc(float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,fy),calc(-float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,fy)) for ch,sp in spec.items())
        ult470upper=sum(max(calc(float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,470),calc(-float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,470)) for ch,sp in spec.items())
        positives={sc:sum(calc(float(row['EnvelopeTransfer'+ch]),sp,beta,a1,a2,sc) for ch,sp in spec.items()) for sc in (345,470)}
        sens.append(dict(CaseID=case,ElementID=e,Thickness_mm=t,FAT=d['FAT'],HypotheticalScorr_MPa=fy,
            InheritedSamePoint=old,YieldScenarioSamePoint=new,RatioToInherited=new/old,
            InheritedUpper=oldupper,YieldScenarioUpper=newupper,
            Tensile470SamePoint=ult470,Tensile470RatioToInherited=ult470/old,Tensile470Upper=ult470upper,
            InheritedPositiveEnvelope=positives[345],Tensile470PositiveEnvelope=positives[470],
            ReproductionRelativeError=abs(old-float(row['J4CommonSigned']))/max(abs(old),1e-300),
            Interpretation='Exploratory parameter interpretation at retained points and directions.'))
write('member_parameter_coverage.csv',detail);write('yield_semantics_sensitivity.csv',sens)
coverage=[];summary=[]
for case in cases:
    rr=[r for r in detail if r['CaseID']==case];ss=[r for r in sens if r['CaseID']==case]
    for t in sorted({r['Thickness_mm'] for r in rr}):
        tr=[r for r in rr if r['Thickness_mm']==t]
        coverage.append(dict(CaseID=case,Thickness_mm=t,MemberCount=len(tr),FAT=tr[0]['FAT'],ConfigFy_MPa=tr[0]['ConfigFy_MPa'],InheritedScorr_MPa=345,EqualToConfigFy=tr[0]['EqualToConfigFy']))
    summary.append(dict(CaseID=case,Members=len(rr),FAT71=sum(r['FAT']==71 for r in rr),FAT45=sum(r['FAT']==45 for r in rr),
        ScorrEqualsFy=sum(r['EqualToConfigFy'] for r in rr),ScorrBelowFy=sum(r['FatigueScorr_MPa']<r['ConfigFy_MPa'] for r in rr),
        MaxSamePointRelativeChange=max(abs(r['RatioToInherited']-1) for r in ss),
        InheritedMax=max(r['InheritedSamePoint'] for r in ss),YieldScenarioMax=max(r['YieldScenarioSamePoint'] for r in ss),
        InheritedUpperMax=max(r['InheritedUpper'] for r in ss),YieldScenarioUpperMax=max(r['YieldScenarioUpper'] for r in ss),
        MemberPointThresholdClassificationChanges=sum((r['InheritedSamePoint']<=.8)!=(r['YieldScenarioSamePoint']<=.8) for r in ss),
        Tensile470Max=max(r['Tensile470SamePoint'] for r in ss),Tensile470UpperMax=max(r['Tensile470Upper'] for r in ss),
        Tensile470MaxSamePointRelativeChange=max(abs(r['Tensile470RatioToInherited']-1) for r in ss),
        Tensile470MemberPointThresholdClassificationChanges=sum((r['InheritedSamePoint']<=.8)!=(r['Tensile470SamePoint']<=.8) for r in ss),
        InheritedPositiveEnvelopeBelowSigned=sum(r['InheritedPositiveEnvelope']+1e-12<r['InheritedSamePoint'] for r in ss),
        Tensile470PositiveEnvelopeBelowSigned=sum(r['Tensile470PositiveEnvelope']+1e-12<r['Tensile470SamePoint'] for r in ss)))
write('thickness_FAT_coverage.csv',coverage);write('case_summary.csv',summary)
sourcefiles=[source,cfgpath,spfile,*memfiles.values(),DATA/'assembled_model/beam_model/config/global_cases_config.json',
 DATA/'assembled_model/03_inputs/recovery/nominal_nominal_damage_kernel.m',DATA/'assembled_model/02_code/recovery_theory/rt_prepare_inputs.m',
 DATA/'02_code/global_coverage/gc_member.m',DATA/'assembled_model/beam_model/code/engine/vendor/legacy_src/lt_material_strength.m',
 DATA/'assembled_model/beam_model/code/engine/vendor/legacy_src/lt_read_markov.m',DATA/'assembled_model/beam_model/code/engine/vendor/legacy_src/lt_check_element_batch.m']
write('source_bindings.csv',[dict(Path=rel(p),SHA256=sha(p),Bytes=p.stat().st_size) for p in sourcefiles])
status=dict(ExecutedUTC=datetime.now(timezone.utc).isoformat(),Runtime=platform.python_version(),NumPy=np.__version__,MATLABExecuted=False,
    OriginalCodeModified=False,MemberVariantRows=len(detail),UniqueTowerMemberIDs=len({r['ElementID'] for r in detail}),
    CaseCount=len(cases),ScorrEqualsConfigFy=sum(r['EqualToConfigFy'] for r in detail),ScorrBelowConfigFy=sum(r['FatigueScorr_MPa']<r['ConfigFy_MPa'] for r in detail),
    MaxInheritedReproductionRelativeError=max(r['ReproductionRelativeError'] for r in sens),
    SamePointSensitivityInterpretation=protocol['comparison'],ParameterAdopted=False)
(HERE/'audit_execution.json').write_text(json.dumps(status,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(status,ensure_ascii=False,indent=2))
print(json.dumps(summary,ensure_ascii=False,indent=2))

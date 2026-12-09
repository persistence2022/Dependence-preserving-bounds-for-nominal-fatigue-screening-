from pathlib import Path
import csv, hashlib, json, sys, platform, itertools
from datetime import datetime, timezone
import numpy as np
from decimal import Decimal, getcontext
sys.dont_write_bytecode=True

import argparse,importlib.util
ROOT=Path(__file__).resolve().parents[2]
parser=argparse.ArgumentParser()
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args();OUT=args.output.resolve()
assert not OUT.exists(),'Use a new output directory.'
OUT.mkdir(parents=True)
source=ROOT/'code/python/0032_fatigue_core.py'
spec=importlib.util.spec_from_file_location('fatigue_core',source)
fc=importlib.util.module_from_spec(spec);sys.modules['fatigue_core']=fc;spec.loader.exec_module(fc)
getcontext().prec=70

def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name, rr):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
cfg=json.loads((ROOT/'config/0009_protocol.json').read_text(encoding='utf-8'))

def d_mp(a,sp,cls=2,beta=1.265):
    a=Decimal(float(a)); beta=Decimal(float(beta));sc=Decimal(345)
    z=cfg['fatigue_parameters']['sn_classes']['1' if cls==1 else 'other']
    a1=Decimal(10)**Decimal(str(z['log10_a1']));a2=Decimal(10)**Decimal(str(z['log10_a2']))
    knee=(a2/a1).sqrt();res=Decimal(0)
    for m,r,n in zip(sp.mean,sp.range,sp.count):
        den=1-max(a*Decimal(float(m))/sc,Decimal(0))
        if den<=0:return Decimal('Infinity')
        x=beta*abs(a)*Decimal(float(r))/den
        res+=Decimal(float(n))*(x**5/a2 if x<knee else x**3/a1)
    return res
rng=np.random.default_rng(20261014011)
scalar=[]
for case in range(120):
    means=rng.uniform(-5e9,5e9,9);ranges=rng.uniform(0,8e9,9);ranges[0]=0
    counts=rng.uniform(0.1,2000,9);sp=fc.spectrum(means,ranges,counts)
    endpoints=np.sort(rng.uniform(-6e-8,6e-8,2))
    if case%3==0:endpoints=np.array([-abs(endpoints[0]),abs(endpoints[1])])
    l,u=endpoints;cls=1 if case%2 else 2;beta=1.265*(1+0.2*rng.random())
    low,up,valid=fc.interval([l],[u],sp,cfg,cls,beta)
    probes=np.unique(np.r_[np.linspace(l,u,31),np.clip(0,l,u)])
    vals=[d_mp(a,sp,cls,beta) for a in probes]
    rlow=float(min(vals));rup=float(max(vals));scale=max(abs(rup),1e-300)
    er=max(abs(low[0]-rlow),abs(up[0]-rup))/scale
    scalar.append(dict(Case=case,LowerCoefficient=l,UpperCoefficient=u,DomainValid=bool(valid[0]),HighPrecisionDigits=70,ProbeCount=len(probes),RelativeExtremaDiscrepancy=er,Passed=bool(valid[0]) and er<2e-13))
assert all(r['Passed'] for r in scalar)
save('scalar_high_precision_checks.csv',scalar)

rho=0.2; e=0.2;k=6
center=sum((-e)**j for j in range(k+1));radius=abs((-e)**(k+1))/(1-rho)
fixed=1/(1+e);other=1/(1-rho)
meaning=[dict(Rho=rho,FixedE=e,Order=k,Center=center,Radius=radius,Lower=center-radius,Upper=center+radius,FixedEExact=fixed,OtherAdmissibleE=-rho,OtherExact=other,FixedResponseInside=center-radius<=fixed<=center+radius,OtherBallResponseOutside=other>center+radius)]
assert meaning[0]['FixedResponseInside'] and meaning[0]['OtherBallResponseOutside']
save('fixed_operator_vs_norm_ball.csv',meaning)

entries=rows(ROOT/'data/prescribed_operators/benchmark_model_entries.csv');models={}
for r in entries:
    key=(int(r['Family']),r['Type']);models.setdefault(key,[]).append(r)
mat={}
for key, rr in models.items():
    x=np.zeros((max(int(r['I']) for r in rr),max(int(r['J']) for r in rr)))
    for r in rr:x[int(r['I'])-1,int(r['J'])-1]=float(r['Value'])
    mat[key]=x
neum=[]
for family,rho,load in itertools.product(range(12),cfg['controlled_benchmark']['rho_values'],cfg['controlled_benchmark']['load_scale_values']):
    E=rho*mat[family,'Ebase'];s=mat[family,'S'];si=mat[family,'Sinv'];F=load*mat[family,'F'];H=mat[family,'H']
    Y=si@F;h=H@si
    exact=h@np.linalg.solve(np.eye(36)+E,Y)
    assembled=H@np.linalg.solve(s@(np.eye(36)+E)@s,F)
    cross=float(np.max(np.abs(exact-assembled)))
    vec=Y.copy();total=vec.copy()
    for order in range(7):
        nxt=-E@vec;center=h@total;rad=np.linalg.norm(h,axis=1)[:,None]*np.linalg.norm(nxt,axis=0)[None,:]/(1-rho)
        error=np.abs(exact-center);exc=np.maximum(error-rad,0)
        tol=1e-20+1e-10*np.maximum.reduce([abs(center-rad),abs(center+rad),abs(exact)])
        neum.append(dict(Family=family,Rho=rho,LoadScale=load,Order=order,Components=16,MaxExcess=float(exc.max()),OutsideTolerance=int(np.sum(exc>tol)),MaxErrorToRadius=float(np.max(error/np.maximum(rad,1e-300))),IndependentSolveDiscrepancy=cross,Passed=bool(np.all(exc<=tol))))
        total=total+nxt;vec=nxt
assert all(r['Passed'] for r in neum)
save('all_order_neumann_checks.csv',neum)

production=ROOT/'code/python/0033_run_fatigue_analysis.py'
spec=importlib.util.spec_from_file_location('run_fatigue_analysis',production)
pipeline=importlib.util.module_from_spec(spec);spec.loader.exec_module(pipeline)
fallback_cfg=json.loads(json.dumps(cfg));fallback_cfg['controlled_benchmark']['maximum_series_order']=0
fixtures=[]
for label,a,r,n,rho,expected in [('valid_direct_after_invalid_box',.1,1.,1.,.9,'pass'),('invalid_direct',1.1,1.,1.,.9,'domain_invalid'),('finite_domain_but_numerical_overflow',.1,1e200,1.,.9,'numerical_invalid'),('valid_box_numerical_overflow',.1,8e110,1e-320,0.,'numerical_invalid')]:
    problem=dict(E=np.array([[rho]]),rho=rho,K=np.array([[1+rho]]),F=np.array([[(1+rho)*a,0.]]),H=np.array([[1.]]),Sinv=np.array([[1.]]))
    specs={'My':fc.spectrum([345.],[r],[n]),'Mz':fc.spectrum([0.],[1.],[1.])}
    z=pipeline.screened(problem,specs,fallback_cfg,True)
    assert z['Fallback'] and z['Decision']==expected
    assert z['IntervalDomainValid']==(rho==0.) and z['DomainValid']==(label!='invalid_direct')
    fixtures.append(dict(Case=label,Decision=z['Decision'],Fallback=z['Fallback'],IntervalDomainValid=z['IntervalDomainValid'],FinalDomainValid=z['DomainValid'],Passed=True))
save('fallback_domain_checks.csv',fixtures)

summary=dict(status='passed; fixed-operator scope explicitly tested',executed_utc=datetime.now(timezone.utc).isoformat(),environment=dict(python=platform.python_version(),numpy=np.__version__,high_precision='Python standard-library decimal, precision 70',platform=platform.platform()),scalar_high_precision_cases=len(scalar),scalar_probe_evaluations=sum(r['ProbeCount'] for r in scalar),scalar_max_relative_discrepancy=max(r['RelativeExtremaDiscrepancy'] for r in scalar),neumann_scenarios=216,neumann_order_nodes=len(neum),coefficient_components_checked=sum(r['Components'] for r in neum),neumann_violations=sum(r['OutsideTolerance'] for r in neum),max_independent_solve_discrepancy=max(r['IndependentSolveDiscrepancy'] for r in neum),fixed_operator_norm_ball_counterexample=meaning[0],production_sources_modified=False,new_FE_or_MATLAB_execution=False,physical_validation=False)
summary.update(random_seed=20261014011,scalar_relative_tolerance=2e-13,domain_and_overflow_cases=len(fixtures),purpose='High-precision scalar, all-order prescribed-operator and fallback-domain checks')
summary['source_sha256']={p.relative_to(ROOT).as_posix():sha(p) for p in [Path(__file__),source,production,ROOT/'config/0009_protocol.json',ROOT/'data/prescribed_operators/benchmark_model_entries.csv']}
(OUT/'independent_bounds_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))

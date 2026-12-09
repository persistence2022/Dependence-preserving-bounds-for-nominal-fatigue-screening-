                                                                                              
from pathlib import Path
import json,csv,hashlib,platform,datetime
import numpy as np
ST=Path(__file__).resolve().parents[1]; ROOT=ST.parent
SOURCE=ROOT/'Submission Materials/Code and Data'
INP=SOURCE/'03_inputs/local_depth/analysis_inputs.json'
OUT=ST/'03_local_only/attribution'; OUT.mkdir(parents=True,exist_ok=True)
def read(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name,rows):
    with (OUT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
x=read(INP); ep={}; bindings={INP:sha(INP)}
for v in x['Endpoints']:
    p=SOURCE/v['EvidencePath']; y=read(p)['Steps']['PROBE'];bindings[p]=sha(p)
    ep[v['CaseID']]={'q':np.array(y['CoordinateState']['q_dimensionless'],float),'p':np.r_[200*np.array(y['Port']['RF']),y['Port']['RM']], 'parent':v['ReferenceEvidenceSHA256']}
mat={}
for fam in ['A24','A20MATCH']:
    for name in ['central_half','positive_half','negative_half','symmetric_central_half']+(['central_full'] if fam=='A24' else []):
        k=np.empty((6,6)); amp='100' if name=='central_full' else '050'
        for j in range(6):
            vp=ep[f'CTJ_{fam}_C{j+1}_p{amp}'];vm=ep[f'CTJ_{fam}_C{j+1}_m{amp}']
            if name in ['positive_half','negative_half']:
                side=vp if name=='positive_half' else vm
                cid=f'CTJ_{fam}_C{j+1}_'+('p' if name=='positive_half' else 'm')+amp
                src=next(v for v in x['Endpoints'] if v['CaseID']==cid)['ReferencePort']
                p0=np.r_[200*np.array(src['RF']),src['RM']]
                k[:,j]=(side['p']-p0)/side['q'][j]
            else:k[:,j]=(vp['p']-vm['p'])/(vp['q'][j]-vm['q'][j])
        if name=='symmetric_central_half':k=(k+k.T)/2
        mat[fam,name]=k
a=4;b=np.array([0,1,2,3,5]); rows=[]; components=[]
for pair in x['Pairs']:
    v,w=ep[pair['CaseID']],ep[pair['MixedID']];assert v['parent']==w['parent']
    e=v['q']-w['q']; delta=v['p']-w['p'];r=delta[b]
    for (fam,name),k in mat.items():
        if fam!=pair['Family']:continue
        z=np.linalg.solve(k[np.ix_(b,b)].T,k[a,b]);ks=k[a,a]-k[a,b]@np.linalg.solve(k[np.ix_(b,b)],k[b,a]);eta=delta-k@e
        P=float(z@r);C=float(ks*e[a]);Ed=float(eta[a]);Ep=float(-z@eta[b]);E=Ed+Ep
        denom=abs(P)+abs(C)+abs(E)
        row=dict(CaseID=pair['CaseID'],MixedID=pair['MixedID'],Mesh=fam,Matrix=name,Mode=pair['Mode'],Role=pair['Role'],Amplitude_urad=float(w['q'][a]*1e6),Observed_Nmm=float(delta[a]),Projection_Nmm=P,Control_Nmm=C,Defect_Nmm=E,DefectDirect_Nmm=Ed,DefectProjected_Nmm=Ep,ResidualNorm_Nmm=float(np.linalg.norm(r)),AdjointNorm=float(np.linalg.norm(z)),Cosine=float(P/(np.linalg.norm(z)*np.linalg.norm(r))) if np.linalg.norm(r)>0 else 0,Cancellation=1-abs(P+C+E)/denom if denom else 0,Closure_Nmm=float(delta[a]-P-C-E))
        assert abs(row['Closure_Nmm'])<1e-8
        rows.append(row)
        for j,label in enumerate(['Fx','Fy','Fz','Mx','Mz']):components.append(dict(CaseID=pair['CaseID'],Mesh=fam,Matrix=name,Mode=pair['Mode'],Component=label,ProjectedContribution_Nmm=float(z[j]*r[j]),ProjectedDefectContribution_Nmm=float(-z[j]*eta[b[j]])))
ratios=[]
for r0 in rows:
    if r0['Mode']!='B0' or r0['Role']!='primary':continue
    r1=next(r for r in rows if r['Mesh']==r0['Mesh'] and r['Matrix']==r0['Matrix'] and r['Mode']=='B1' and abs(r['Amplitude_urad']-r0['Amplitude_urad'])<1e-6 and r['Role']=='primary')
    rn=r1['ResidualNorm_Nmm']/r0['ResidualNorm_Nmm'];ca=abs(r1['Cosine']/r0['Cosine']);pr=abs(r1['Projection_Nmm']/r0['Projection_Nmm'])
    assert abs(pr-rn*ca)<=1e-12+1e-10*pr
    ratios.append(dict(Mesh=r0['Mesh'],Matrix=r0['Matrix'],Amplitude_urad=r0['Amplitude_urad'],ResidualRatio=rn,AbsCosineRatio=ca,AbsProjectionRatio=pr,ProjectionProductClosure=pr-rn*ca,AbsObservedRatio=abs(r1['Observed_Nmm']/r0['Observed_Nmm']),AbsDefectRatio=abs(r1['Defect_Nmm']/r0['Defect_Nmm']),CancellationB0=r0['Cancellation'],CancellationB1=r1['Cancellation'],CosineB0=r0['Cosine'],CosineB1=r1['Cosine']))
write('attribution_summary.csv',rows);write('projection_component_terms.csv',components);write('correction_attribution.csv',ratios)
                                                                                                
with (ST/'03_local_only/results/local_projection_decomposition.csv').open(encoding='utf-8-sig') as f:old=list(csv.DictReader(f))
err=0
for r in rows:
    y=next(v for v in old if v['CaseID']==r['CaseID'] and v['Matrix']==r['Matrix'])
    for new,key in [('Projection_Nmm','ProjectedResidual_Nmm'),('Defect_Nmm','DefectTotal_Nmm'),('Observed_Nmm','ObservedWeakError_Nmm')]:err=max(err,abs(r[new]-float(y[key])))
assert err<1e-10
report=dict(Version='local-attribution',ExecutedUTC=datetime.datetime.now(datetime.timezone.utc).isoformat(),Python=platform.python_version(),NumPy=np.__version__,MATLABExecution=False,NewFESolves=0,IndependentPhysicalSpecimens=0,EndpointCount=len(ep),PairCount=len(x['Pairs']),MatrixCount=len(mat),AttributionRows=len(rows),PairedRatios=len(ratios),MaxClosure_Nmm=max(abs(r['Closure_Nmm']) for r in rows),IndependentEquationCrosscheckMaxError=err,MaximumProjectionRatioClosure=max(abs(r['ProjectionProductClosure']) for r in ratios),SourceBindings=[dict(Path=str(p.relative_to(ROOT)),SHA256=h) for p,h in bindings.items()],CodeSHA256=sha(Path(__file__)),ProtocolSHA256=sha(ST/'03_local_only/attribution_protocol.json'),Outputs={p.name:sha(p) for p in OUT.glob('*.csv')},Limit='Reference-dependent algebraic diagnosis, not predictive physical mechanism validation.')
(OUT/'validation.json').write_text(json.dumps(report,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in report.items() if k!='SourceBindings'},indent=2))

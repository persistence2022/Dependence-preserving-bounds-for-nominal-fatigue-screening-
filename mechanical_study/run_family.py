                                                                             
from pathlib import Path
import argparse,json,datetime,time,sys,platform,os
import numpy as np
from tower_core import Kernels
from tower_family import FamilyTower,FamilyTarget
from tower_core import scaled_solve
from run_mechanical import HERE,sha,dump,csvout,rel,status,kernel_checks

def checks(t):
    rows=[];mxq=mxf=mxaug=mxres=mxport=mxco=0.
    lo=.1;hi=10;target=FamilyTarget(t,Kernels(HERE/'inputs'),1.,False)
                                                                              
    lower,upper=target.coefficient_intervals(lo,hi)
    for th in np.r_[0.,np.logspace(-1,1,17)]:
        q,d,f=t.family_analytic(th);qd,dd,fd=t.family_direct(th);qa,da,fa=t.family_direct(th,True)
        mxq=max(mxq,rel(q,qd));mxf=max(mxf,rel(f,fd));mxaug=max(mxaug,rel(q,qa),rel(f,fa))
        K=t.K-t.Bp@t.Bp.T/(1+th);s=1/np.sqrt(np.diag(K))
        mxres=max(mxres,np.linalg.norm((K@q-t.F)*s[:,None])/np.linalg.norm(t.F*s[:,None]))
        beam=np.array([f[e,r] for e,r,n in t.ports]);spr=t.ds[:,None]*th*d
                                                                                
        ref=np.array([t.f0[e,r] for e,r,n in t.ports]);mxport=max(mxport,np.linalg.norm(beam+spr)/max(np.linalg.norm(ref),1e-30))
        ac=t.coeff(th);ar=to_coeff(t,fd)
        mxco=max(mxco,rel(ac,ar))
        if th>=lo and th<=hi:
            val=ac@target.dirs.T;excess=np.maximum.reduce([lower-val,val-upper,np.zeros_like(val)])
            assert np.max(excess)<=1e-20+1e-9*np.max(np.abs(val))
    for name,v in [('rank56_vs_condensed_displacements',mxq),('rank56_vs_condensed_forces',mxf),('rank56_vs_augmented',mxaug),('scaled_equilibrium',mxres),('spring_action_reaction_normalized',mxport),('coefficient_maps_vs_direct_recovery',mxco)]:rows.append({'name':name,'value':float(v),'tolerance':1e-8,'passed':bool(v<=1e-8)})
    return {'passed':bool(all(r['passed'] for r in rows) and max(t.mu)<1),'checks':rows,'port_count':len(t.ports),'maximum_normalized_port_eigenvalue':float(max(t.mu)),'pole_margin':float(1-max(t.mu)),'port_selection':[{'ElementID':int(e+1),'LocalDOF':int(r+1),'ColumnNodeID':int(n+1),'StiffnessScale_Nmm':float(t.ds[j])} for j,(e,r,n) in enumerate(t.ports)]}

def to_coeff(t,f):
    from tower_family import to_coefficients
    return to_coefficients(t,f)

def timing(t,out):
    grid=np.logspace(-1,1,17);rows=[]
    def solve(theta,method):
        if method=='low_rank_reuse':
            v=t.Q@(t.QB/(1+theta-t.mu[:,None]));return t.u0+t.Z@v,-v/np.sqrt(t.ds)[:,None]
        if method=='dense_condensed_direct':
            q=scaled_solve(t.K-t.Bp@t.Bp.T/(1+theta),t.F);return q,-(t.P.T@q)/(t.ds[:,None]*(1+theta))
        A=np.block([[t.K,t.P],[t.P.T,np.diag(t.ds*(1+theta))]])
        q=scaled_solve(A,np.vstack([t.F,np.zeros((len(t.ports),3))]));return q[:len(t.K)],q[len(t.K):]
    methods=['low_rank_reuse','dense_condensed_direct','dense_augmented_direct']
    for method in methods:
        for theta in grid:
            q,d=solve(theta,method);t.recover_many(q,d)
    for repeat in range(1,6):
        for method in methods:
            st=rt=0.;maximum=0.
            for theta in grid:
                start=time.perf_counter();q,d=solve(theta,method);st+=time.perf_counter()-start
                start=time.perf_counter();f=t.recover_many(q,d);rt+=time.perf_counter()-start
                qr,dr,fr=t.family_analytic(theta);maximum=max(maximum,rel(q,qr),rel(f,fr))
            rows.append({'Method':method,'Repeat':repeat,'Queries':len(grid),'SolveSeconds':st,'RecoverySeconds':rt,'TotalSeconds':st+rt,'MaximumRelativeDiscrepancy':maximum})
    csvout(out/'structural_cost.csv',rows)
    return {'warmup':'one untimed 17-query batch per method','timed_repeats':5,'dense_direct':'NumPy scaled dense solve; separate actual MATLAB sparse Cholesky comparator supplied','common_preparation':'construction_seconds, includes model and signed transfer preparation','timing_excludes':'validation and fatigue; validation computed outside timed blocks','end_to_end_speedup_claim':False}

def run(t,k,out,smoke_only):
    curves=[];rows=[];brief=[];theta=np.logspace(-1,1,17)
    for mean in ([False] if smoke_only else [False,True]):
      for load in ([1.] if smoke_only else [.8,1.,1.2]):
        start=time.perf_counter();g=FamilyTarget(t,k,load,mean);box=g.prune(.1,10);tag='inherited_mean' if mean else 'range_only';samples={}
        for th in theta:
            v,point=g.point(th,True);samples[float(th)]=v
            curves.append({'Kernel':tag,'LoadMultiplier':load,'Theta':th,'J':v,'CriticalElement':point[0],'CriticalEnd':point[1],'CriticalPhi_deg':point[2],'Decision':'pass' if v<=.8 else 'fail'})
        for n in [1,2,4,8,16,32,64]:
            edges=np.linspace(.1,10,n+1);lb=[];ub=[]
            for lo,hi in zip(edges[:-1],edges[1:]):
                l,u=g.bounds(lo,hi);lb.append(l);ub.append(u)
            for th in edges:
                if float(th) not in samples:samples[float(th)]=g.point(th)
            L=min(lb);U=max(ub);m=min(samples.values());M=max(samples.values());gap=max(m-L,U-M)
            row={'Kernel':tag,'LoadMultiplier':load,'Segments':n,'OuterLower':L,'AttainedMinUpper':m,'AttainedMaxLower':M,'OuterUpper':U,'MinEndpointGap':m-L,'MaxEndpointGap':U-M,'UnsegmentedWidth':box[1]-box[0],'SegmentedWidth':U-L,'WidthReductionPercent':100*(1-(U-L)/(box[1]-box[0])),'Decision':status(L,U),'AllRegisteredPoints':box[2],'RetainedPotentialCriticalPoints':box[3]}
            rows.append(row);print(json.dumps(row),flush=True)
            if gap<=max(1e-6,1e-3*max(abs(m),abs(M))) or smoke_only:break
        row=row.copy();row['Seconds']=time.perf_counter()-start;brief.append(row)
    csvout(out/'parameter_curves.csv',curves);csvout(out/'parameter_enclosures.csv',rows);csvout(out/'formal_summary.csv',brief)
    return brief

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['modules','smoke','formal'],default='modules');ap.add_argument('--output',type=Path,required=True);a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter();t=FamilyTower(HERE/'inputs');construction=time.perf_counter()-start;check=checks(t);dump(a.output/'mechanical_checks.json',check);assert check['passed']
    result={'status':'PASS','mode':a.mode,'protocol_sha256':sha(HERE/'protocol_family.json'),'source_sha256':{p.name:sha(p) for p in [HERE/'tower_core.py',HERE/'tower_family.py',HERE/'run_family.py']},'input_sha256':{p.name:sha(p) for p in sorted((HERE/'inputs').iterdir()) if p.is_file()},'python_version':sys.version,'platform':platform.platform(),'numpy':np.__version__,'thread_environment':{name:os.environ.get(name) for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']},'new_linear_beam_solutions':True,'new_contact_solutions':False,'physical_calibration':False,'interpretation':'exploratory source-defined all-56 design scenario after the retained single-connection null result','mechanical':check,'construction_seconds':construction}
    if a.mode!='modules':
        k=Kernels(HERE/'inputs');result['formal']=run(t,k,a.output,a.mode=='smoke');result['cost']=timing(t,a.output)
    result['seconds']=time.perf_counter()-start;dump(a.output/'run_summary.json',result);print(json.dumps({'status':'PASS','seconds':result['seconds'],'output':str(a.output)}))
if __name__=='__main__':main()

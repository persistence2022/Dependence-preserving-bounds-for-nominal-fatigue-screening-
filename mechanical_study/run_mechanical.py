from pathlib import Path
import argparse,csv,hashlib,json,os,platform,time,datetime
import numpy as np
from tower_core import Tower,Kernels,Target,scaled_solve,directional_extrema,axes

HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,d):Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
def csvout(p,rows):
    with Path(p).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def status(lo,hi):return 'all_pass' if hi<=.8 else ('all_fail' if lo>.8 else 'unresolved')

def mechanical_checks(t):
    checks=[]
    def add(name,value,tol):checks.append({'name':name,'value':float(value),'tolerance':tol,'passed':bool(value<=tol)})
    ref=np.loadtxt(HERE/'inputs/baseline_unit_displacements.csv',delimiter=',')
    force=np.loadtxt(HERE/'inputs/baseline_local_forces.csv',delimiter=',',skiprows=1).reshape(t.ne,12,3)
    add('archived_MATLAB_unit_displacements',rel(t.u6,ref),1e-8)
    add('archived_MATLAB_local_forces',rel(t.f0,force),1e-8)
    add('baseline_stiffness_symmetry',rel(t.K,t.K.T),1e-12)
    maxrigid=0.
    for e in t.elements:
        modes=np.zeros((12,6));modes[:6]=np.eye(6);modes[6:9,:3]=np.eye(3);modes[9:,3:]=np.eye(3)
        from tower_core import skew
        modes[6:9,3:]=-skew(np.array([e['L'],0.,0.]))
        maxrigid=max(maxrigid,np.linalg.norm(e['k']@modes)/(np.linalg.norm(e['k'])*np.linalg.norm(modes)))
    add('element_rigid_modes',maxrigid,1e-12)
    s=1/np.sqrt(np.diag(t.K));eigs=np.linalg.eigvalsh(s[:,None]*t.K*s[None,:])
    margin=(t.d-t.c)/t.d
    add('pole_exclusion_failure_indicator',0 if margin>1e-10 else 1,0)
    maxq=maxf=maxaug=maxres=maxinterface=maxbalance=maxmpc=0.
    for th in np.r_[0.,np.logspace(-1,1,17)]:
        q,de,f=t.analytic(th);qd,dd,fd=t.direct(th);qa,da,fa=t.direct(th,True)
        maxq=max(maxq,rel(q,qd));maxf=max(maxf,rel(f,fd));maxaug=max(maxaug,rel(q,qa),rel(f,fa))
        Ke=t.K-np.outer(t.pvec,t.pvec)/(t.d*(1+th))
        maxres=max(maxres,float(np.linalg.norm((Ke@q-t.F)*s[:,None])/np.linalg.norm(t.F*s[:,None])))
                                                                            
        springmoment=t.d*th*de; beam_moment=f[t.selected,t.rot]
        maxinterface=max(maxinterface,np.linalg.norm(beam_moment+springmoment)/max(np.linalg.norm(beam_moment),np.linalg.norm(springmoment),1e-12))
        assembled=np.zeros((t.nd,3))
        for e,el in enumerate(t.elements):assembled[el['ix']]+=el['T'].T@f[e]
        physical_F=t.F6[:,3:6];residual=assembled-physical_F
        maxbalance=max(maxbalance,np.linalg.norm((t.C.T@residual)*s[:,None])/np.linalg.norm(t.F*s[:,None]))
        u=t.C@q
        for n in t.p['TopSlaveNodes']:
            x=t.nodes[n-1]-t.nodes[t.p['MasterNode'][0]-1]
            um=u[t.master_dofs];us=u[6*(n-1):6*n]
            expected=np.vstack([um[:3]-skew(x)@um[3:],um[3:]])
            maxmpc=max(maxmpc,rel(us,expected))
    for name,val,tol in [('rank_one_vs_condensed_displacements',maxq,1e-8),('rank_one_vs_condensed_force',maxf,1e-8),('rank_one_vs_augmented',maxaug,1e-8),('condensed_equilibrium',maxres,1e-8),('spring_action_reaction',maxinterface,1e-8),('assembled_physical_force_equilibrium',maxbalance,1e-8),('rigid_MPC_compatibility',maxmpc,1e-12)]:add(name,val,tol)
    a0,a1,cls,beta,meta=t.coefficients();w0=t.weight(.1);w1=t.weight(10)
    alo=np.minimum(a0+a1*w0,a0+a1*w1);ahi=np.maximum(a0+a1*w0,a0+a1*w1)
    viol=0.
    for th in np.logspace(-1,1,17):
        a=a0+a1*t.weight(th);viol=max(viol,float(np.maximum.reduce([alo-a,a-ahi,np.zeros_like(a)]).max()))
    add('endpoint_coefficient_inclusion_absolute',viol,1e-20)
                                                                              
    take=np.linspace(0,len(a0)-1,501,dtype=int);av=(a0+a1*t.weight(1))[take]
    angles=np.deg2rad(np.arange(0,360,5));brute=np.max(np.abs(-av[:,0,None]*np.sin(angles)+av[:,1,None]*np.cos(angles)),axis=1)
    add('registered_direction_reduction',rel(directional_extrema(av),brute),1e-13)
    return {'checks':checks,'passed':all(x['passed'] for x in checks),'pole_margin_normalized':margin,'beam_diagonal_Nmm_per_rad':t.d,'p_Kinv_p_Nmm_per_rad':t.c,'baseline_scaled_min_eigenvalue':float(eigs[0]),'baseline_scaled_condition2':float(eigs[-1]/eigs[0]),'reduced_dofs':len(t.K),'structural_nodes':len(t.nodes),'members':t.ne,'preparation_seconds':t.preparation_seconds}

def kernel_checks(t,k):
    a0,a1,cls,beta,meta=t.coefficients();ids=np.linspace(0,len(a0)-1,256,dtype=int);a=(a0+a1*t.weight(1))[ids]
    rows=[]
    for channel,col in [('My',1),('Mz',2)]:
        for mean in [True,False]:
            ref=k.dense(a[:,col],cls[ids],beta[ids],channel,mean);new=k.damage(a[:,col],cls[ids],beta[ids],channel,mean)
            error=float(np.max(np.abs(ref-new)/np.maximum(np.abs(ref),1e-30)))
            rows.append({'channel':channel,'mean':mean,'max_relative_error':error,'passed':error<=1e-10})
    return {'checks':rows,'passed':all(x['passed'] for x in rows)}

def smoke(t,k):
    target=Target(t,k,1.,True);wlo=t.weight(10);whi=t.weight(.1)
    start=time.perf_counter();box=target.prune(wlo,whi);value,point,_=target.point(t.weight(1),True)
    rigid=Target(t,k,1.,True).point(0)
    return {'passed':bool(box[0]-1e-10<=value<=box[1]+1e-10 and abs(rigid-0.6112889227530892)<=1e-8),'unsegmented_lower':box[0],'unsegmented_upper':box[1],'registered_points':box[2],'retained_potential_critical_points':box[3],'theta1_index':value,'theta1_critical_point':point,'rigid_index':rigid,'rigid_reference':0.6112889227530892,'seconds':time.perf_counter()-start}

def formal(t,k,out):
    curves=[];bounds=[];points=[];brief=[];wlo=t.weight(10);whi=t.weight(.1)
    theta=np.logspace(-1,1,17)
    for mean in [True,False]:
      for load in [.8,1.,1.2]:
        start=time.perf_counter();target=Target(t,k,load,mean);box=target.prune(wlo,whi);samples={}
        tag='inherited_mean' if mean else 'range_only'
        for th in theta:
            w=t.weight(th);val,point,_=target.point(w,True);samples[w]=val
            curves.append({'Kernel':tag,'LoadMultiplier':load,'Theta':th,'Weight':w,'J':val,'CriticalElement':point[0],'CriticalEnd':point[1],'CriticalPhi_deg':point[2],'Decision':'pass' if val<=.8 else 'fail'})
        minin=min(samples.values());maxin=max(samples.values())
        for segments in [1,2,4,8,16,32,64]:
            edges=np.linspace(wlo,whi,segments+1);ll=[];uu=[]
            for lo,hi in zip(edges[:-1],edges[1:]):
                l,u=target.bounds(lo,hi);ll.append(l);uu.append(u)
            for w in edges:
                if w not in samples:samples[w]=target.point(w)
            L=min(ll);U=max(uu);minin=min(samples.values());maxin=max(samples.values())
            gaplo=minin-L;gaphi=U-maxin
            row={'Kernel':tag,'LoadMultiplier':load,'Segments':segments,'OuterLower':L,'AttainedMinUpper':minin,'AttainedMaxLower':maxin,'OuterUpper':U,'MinEndpointGap':gaplo,'MaxEndpointGap':gaphi,'UnsegmentedWidth':box[1]-box[0],'SegmentedWidth':U-L,'WidthReductionPercent':100*(1-(U-L)/(box[1]-box[0])) if box[1]>box[0] else 0,'Decision':status(L,U),'AllRegisteredPoints':box[2],'RetainedPotentialCriticalPoints':box[3]}
            bounds.append(row)
            if max(gaplo,gaphi)<=max(1e-6,1e-3*max(abs(minin),abs(maxin))):break
        row= row.copy();row['Seconds']=time.perf_counter()-start;brief.append(row)
        coeff=np.column_stack([target.meta,target.a0,target.a1])
        np.savetxt(out/f'coefficients_{tag}_{load:g}.csv',coeff,delimiter=',',header='ElementID,End,Phi_deg,a0_Mx,a0_My,a0_Mz,a1_Mx,a1_My,a1_Mz',comments='',fmt='%.17g')
        print(json.dumps(row),flush=True)
    csvout(out/'parameter_curves.csv',curves);csvout(out/'parameter_enclosures.csv',bounds);csvout(out/'formal_summary.csv',brief)

    cost=[]
    for repeat in range(-1,5):
      for method in ['rank_one','direct_condensed','explicit_augmented']:
        start=time.perf_counter()
        for th in theta:
            res=t.analytic(th) if method=='rank_one' else t.direct(th,method=='explicit_augmented')
        elapsed=time.perf_counter()-start
        if repeat>=0:cost.append({'Repeat':repeat+1,'Method':method,'Queries':len(theta),'StructuralQuerySeconds':elapsed,'CommonPreparationSeconds':t.preparation_seconds,'Scope':'NumPy dense implementation. Fatigue evaluation time is reported separately.'})
    csvout(out/'structural_cost.csv',cost)
    return brief

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['modules','smoke','formal'],default='modules');ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    out=a.output;out.mkdir(parents=True,exist_ok=False)
    started=datetime.datetime.now(datetime.timezone.utc).isoformat();t=Tower(HERE/'inputs');checks=mechanical_checks(t);dump(out/'mechanical_checks.json',checks)
    assert checks['passed'],checks
    result={'mode':a.mode,'started_utc':started,'python':platform.python_version(),'numpy':np.__version__,'platform':platform.platform(),'protocol_sha256':sha(HERE/'protocol_single.json'),'source_files':[{'path':str(p.relative_to(HERE)),'sha256':sha(p)} for p in [HERE/'tower_core.py',HERE/'run_mechanical.py',*sorted((HERE/'inputs').iterdir())]],'mechanical':checks,'MATLAB_executed_by_this_entry':False,'new_linear_beam_solutions':True,'new_contact_solutions':False,'new_physical_observations':False}
    if a.mode!='modules':
        k=Kernels(HERE/'inputs');kc=kernel_checks(t,k);dump(out/'kernel_checks.json',kc);assert kc['passed']
        sm=smoke(t,k);dump(out/'smoke.json',sm);assert sm['passed'],sm
        result['kernel']=kc;result['smoke']=sm
        if a.mode=='formal':result['formal']=formal(t,k,out)
    result['status']='PASS';result['completed_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();dump(out/'run_summary.json',result)
    print(json.dumps({'status':'PASS','mode':a.mode,'output':str(out),'mechanical':checks},indent=2))

if __name__=='__main__':main()

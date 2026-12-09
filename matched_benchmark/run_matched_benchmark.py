import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import numpy as np
import csv,json,time,sys,hashlib,argparse,platform
from tower_core import Kernels
from tower_family import FamilyTower,FamilyTarget
HERE=Path(__file__).resolve().parent
METHODS=['endpoint_estimate','taylor_certified','derivative_endpoint_certified','hybrid']
def savecsv(p,rows):
 with p.open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def interval(g,l,u,method):
 mu=g.t.mu;rl=1/(1+l-mu);ru=1/(1+u-mu)
 al=(g.a0+g.hq@(rl[:,None]*g.QB))@g.dirs.T
 au=(g.a0+g.hq@(ru[:,None]*g.QB))@g.dirs.T
 elo=np.minimum(al,au);ehi=np.maximum(al,au)
 if method=='endpoint_estimate':return elo,ehi,0
 c=(l+u)/2;half=(u-l)/2;rc=1/(1+c-mu)
 ac=(g.a0+g.hq@(rc[:,None]*g.QB))@g.dirs.T
 der=(-g.hq@((rc*rc)[:,None]*g.QB))@g.dirs.T
 M=g.hnorm[:,None]*np.linalg.norm(g.B3@g.dirs.T,axis=0)[None,:]/(1+l-max(mu))**3
 rad=np.abs(der)*half+M*half*half;lo=ac-rad;hi=ac+rad
 if method=='derivative_endpoint_certified':
  q=g.QB@g.dirs.T
  dc=-g.hq@(((rl*rl+ru*ru)/2)[:,None]*q)
  delta2=rl*rl-ru*ru; hv=np.sqrt(np.maximum((g.hq*g.hq)@delta2,0.)); bv=np.sqrt(np.maximum(np.sum(q*q*delta2[:,None],axis=0),0.)); dr=.5*hv[:,None]*bv[None,:]
  mono=(dc-dr>=0)|(dc+dr<=0)
 else:mono=(der-2*M*half>=0)|(der+2*M*half<=0)
 if method=='hybrid':
  diff=rl-ru;center=((g.a0+g.hq@(((rl+ru)/2)[:,None]*g.QB)))@g.dirs.T
  hv=np.sqrt(np.maximum((g.hq*g.hq)@diff,0.))
  q=g.QB@g.dirs.T;bv=np.sqrt(np.maximum(np.sum(q*q*diff[:,None],axis=0),0.))
  radius=.5*hv[:,None]*bv[None,:]
  lo=np.maximum(lo,center-radius);hi=np.minimum(hi,center+radius)
 return np.where(mono,elo,lo),np.where(mono,ehi,hi),int(mono.sum())
def propagate(g,lo,hi):
 near=np.where(lo[:,:36]*hi[:,:36]>0,np.minimum(abs(lo[:,:36]),abs(hi[:,:36])),0)
 far=np.maximum(abs(lo[:,:36]),abs(hi[:,:36]))
 lmy=g.g(near.max(axis=1));umy=g.g(far.max(axis=1))
 l=lo[:,36];u=hi[:,36];n=np.clip(0,l,u)
 lmz=g.kernel.damage(n,g.cls,g.beta,'Mz',g.mean)
 umz=np.maximum(g.kernel.damage(l,g.cls,g.beta,'Mz',g.mean),g.kernel.damage(u,g.cls,g.beta,'Mz',g.mean))
 return (lmy+lmz).max(),(umy+umz).max()
def decide(l,u):return 'all_pass' if u<=.8 else ('all_fail' if l>.8 else 'unresolved')
def run(g,n,method,check=False):
 edges=np.linspace(.1,10,n+1);L=[];U=[];coef=kernel=0.;cert=0;excess=0.;violations=0
 for l,u in zip(edges[:-1],edges[1:]):
  st=time.perf_counter();lo,hi,m=interval(g,l,u,method);coef+=time.perf_counter()-st;cert+=m
  st=time.perf_counter();lb,ub=propagate(g,lo,hi);kernel+=time.perf_counter()-st;L.append(lb);U.append(ub)
  if check:
   for xi in [l+(u-l)*v for v in [.25,.5,.75]]:
    value=(g.a0+g.hq@(g.QB/(1+xi-g.t.mu[:,None])))@g.dirs.T
    e=np.maximum(lo-value,value-hi);tol=1e-20+1e-10*np.maximum.reduce([abs(lo),abs(hi),abs(value)])
    excess=max(excess,float(np.max(e)));violations+=int(np.sum(e>tol))
 return min(L),max(U),coef,kernel,cert/(n*g.a0.shape[0]*37),excess,violations
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);ap.add_argument('--mode',choices=['smoke','formal'],default='formal');a=ap.parse_args();a.output.mkdir(parents=True,exist_ok=False)
 start=time.perf_counter();t=FamilyTower(HERE/'inputs');k=Kernels(HERE/'inputs');build=time.perf_counter()-start
 scenarios=[(False,1.)] if a.mode=='smoke' else [(m,l) for m in [False,True] for l in [1.,1.075,1.08]]
 st=time.perf_counter();keep=np.zeros(len(t.a0),bool);pr=[]
 for mean,load in scenarios:
  g=FamilyTarget(t,k,load,mean);L,U,ll,uu=g.bounds(.1,10,True);local=uu>=L*(1-1e-13);keep|=local;pr.append({'mean':mean,'load':load,'lower':L,'upper':U,'upper_all':uu})
 for p in pr:
  p['omission_margin']=float(p.pop('upper_all')[~keep].max());p['omission_margin']=p['lower']-p['omission_margin'];assert p['omission_margin']>0
 pruning=time.perf_counter()-st
 savecsv(a.output/'retained_points.csv',[{'PointID':int(i+1),'ElementID':int(t.meta[i,0]),'End':int(t.meta[i,1]),'Phi_deg':t.meta[i,2]} for i in np.where(keep)[0]])
 allrows=[];times=[];refs=[];spots=[];budgets=[1,4] if a.mode=='smoke' else [1,2,4,8,16,32,64]
 xis=np.unique(np.round(np.r_[np.logspace(-1,1,17),np.linspace(.1,10,129)],12))
 for mean,load in scenarios:
  g=FamilyTarget(t,k,load,mean)
  for xi in [.1,1,10]:
   full=g.point(xi);spots.append({'Kernel':'inherited_mean' if mean else 'range_only','Load':load,'Xi':xi,'FullTarget':full})
  for name in ['a0','hq','hnorm','cls','beta','meta','ids']:setattr(g,name,getattr(g,name)[keep])
  vals=np.array([g.point(x) for x in xis]);mn,mx=float(vals.min()),float(vals.max())
  for xi,val in zip(xis,vals):refs.append({'Kernel':'inherited_mean' if mean else 'range_only','Load':load,'Xi':xi,'J':val})
  for s in spots[-3:]:s['RetainedTarget']=g.point(s['Xi']);s['Difference']=abs(s['FullTarget']-s['RetainedTarget']);assert s['Difference']<1e-10
  for n in budgets:
   results={}
   for method in METHODS:
    v=run(g,n,method,True);results[method]=v
    if method!='endpoint_estimate':assert v[-1]==0 and v[0]<=mn+1e-10 and v[1]>=mx-1e-10
    if method=='hybrid':
     edges=np.linspace(.1,10,n+1);old=[g.bounds(l,u) for l,u in zip(edges[:-1],edges[1:])];assert max(abs(v[0]-min(x[0] for x in old)),abs(v[1]-max(x[1] for x in old)))<1e-10
   nr=1 if a.mode=='smoke' else 3
   for repeat in range(nr):
    for j in range(4):
     method=METHODS[(j+repeat)%4];v=run(g,n,method)
     times.append({'Kernel':'inherited_mean' if mean else 'range_only','Load':load,'Segments':n,'Method':method,'Repeat':repeat+1,'CoefficientSeconds':v[2],'FatigueSeconds':v[3],'TotalSeconds':v[2]+v[3]})
   for method,v in results.items():
    timing=[z for z in times if z['Kernel']==('inherited_mean' if mean else 'range_only') and z['Load']==load and z['Segments']==n and z['Method']==method]
    totals=[z['TotalSeconds'] for z in timing]
    allrows.append({'Kernel':'inherited_mean' if mean else 'range_only','Load':load,'Segments':n,'Method':method,'Lower':v[0],'Upper':v[1],'Width':v[1]-v[0],'AttainedMin':mn,'AttainedMax':mx,'TargetCoverageExcess':max(v[0]-mn,mx-v[1],0),'SampleCoefficientExcess':v[-2],'CoefficientViolationCount':v[-1],'CertifiedFraction':v[4],'Decision':decide(v[0],v[1]),'BoundStatus':'estimate' if method=='endpoint_estimate' else 'analytic_enclosure','CoefficientSecondsMedian':float(np.median([z['CoefficientSeconds'] for z in timing])),'FatigueSecondsMedian':float(np.median([z['FatigueSeconds'] for z in timing])),'TotalSecondsMedian':float(np.median(totals)),'TotalSecondsMin':min(totals),'TotalSecondsMax':max(totals),'Points':int(sum(keep))})
   print(mean,load,n,'complete',flush=True)
 savecsv(a.output/'comparison.csv',allrows);savecsv(a.output/'timing_repeats.csv',times);savecsv(a.output/'attained_reference.csv',refs);savecsv(a.output/'full_grid_checks.csv',spots)
 hashes={str(p.relative_to(HERE)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [HERE/'run_matched_benchmark.py',HERE/'tower_core.py',HERE/'tower_family.py',HERE/'protocol.json',*sorted((HERE/'inputs').glob('*'))]}
 summary={'status':'PASS','mode':a.mode,'runtime':sys.version,'numpy':np.__version__,'platform':platform.platform(),'build_seconds':build,'pruning_seconds':pruning,'full_points':len(keep),'retained_points':int(sum(keep)),'attained_parameters':len(xis),'rows':len(allrows),'pruning':pr,'hashes':hashes,'total_seconds':time.perf_counter()-start}
 (a.output/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary),flush=True)
if __name__=='__main__':main()

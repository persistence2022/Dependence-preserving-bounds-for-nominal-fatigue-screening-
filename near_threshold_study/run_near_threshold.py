from pathlib import Path
import argparse,csv,json,time,hashlib,sys,platform,datetime
import numpy as np
from tower_core import Kernels,directional_extrema
from tower_family import FamilyTower,FamilyTarget
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,x):p.write_text(json.dumps(x,indent=2),encoding='utf-8')
def csvout(p,rows):
 with p.open('w',newline='',encoding='utf-8')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def decide(L,U):return 'all_pass'if U<=.8 else 'all_fail'if L>.8 else 'unresolved'
def magnitudes(g,l,u):
 lo,hi=g.coefficient_intervals(l,u)
 near=np.where(lo[:,:36]*hi[:,:36]>0,np.minimum(abs(lo[:,:36]),abs(hi[:,:36])),0.)
 far=np.maximum(abs(lo[:,:36]),abs(hi[:,:36]))
 zlo=lo[:,36];zhi=hi[:,36]
 return np.column_stack([np.max(near,axis=1),np.max(far,axis=1),np.where(zlo*zhi>0,np.minimum(abs(zlo),abs(zhi)),0.),np.maximum(abs(zlo),abs(zhi))])
def evaluate(k,mag,cls,beta,load):
 lower=k.damage(load*mag[:,0],cls,beta,'My',False)+k.damage(load*mag[:,2],cls,beta,'Mz',False)
 upper=k.damage(load*mag[:,1],cls,beta,'My',False)+k.damage(load*mag[:,3],cls,beta,'Mz',False)
 return lower,upper
def direct_mag(g,xi):
 a=g.a0+g.hq@(g.QB/(1+xi-g.t.mu[:,None]))
 return np.column_stack([directional_extrema(a),abs(a[:,2])])
def direct_eval(k,m,cls,beta,load):return k.damage(m[:,0]*load,cls,beta,'My',False)+k.damage(m[:,1]*load,cls,beta,'Mz',False)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--mode',choices=['smoke','formal'],default='formal');ap.add_argument('--output',type=Path,required=True);args=ap.parse_args()
 out=args.output;out.mkdir(parents=True,exist_ok=False);started=time.perf_counter();started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()
 protocol=json.loads((HERE/'protocol.json').read_text());assert protocol['load_grid']['count']==41
 stage=time.perf_counter();t=FamilyTower(HERE/'inputs');k=Kernels(HERE/'inputs');g=FamilyTarget(t,k,1.,False);build=time.perf_counter()-stage
                                                                                      
 rows=[];a=np.linspace(0,5e-10,81);cls=np.where(np.arange(81)%2,3,1);beta=np.full(81,1.265)
 specs=list(csv.DictReader((HERE/'inputs/spectra_bins.csv').open(encoding='utf-8-sig')))
 for ch in ['My','Mz']:
  s=[r for r in specs if r['Channel']==ch];rr=np.array([float(r['Range_Nmm'])for r in s]);nn=np.array([float(r['Count'])for r in s]);xx=beta[:,None]*a[:,None]*rr
  a1=np.where(cls==1,10**11.855,10**11.261);a2=np.where(cls==1,10**15.091,10**14.101)
  dense=np.where(xx<np.sqrt(a2/a1)[:,None],xx**5/a2[:,None],xx**3/a1[:,None])@nn
  grouped=k.damage(a,cls,beta,ch,False);err=float(np.max(abs(dense-grouped)));assert np.allclose(dense,grouped,atol=1e-12,rtol=1e-10)
  rows.append({'check':'range_only_grouped_vs_raw_bins_'+ch,'max_abs_error':err,'passed':True})
 dump(out/'module_checks.json',{'passed':True,'checks':rows,'all_registered_points':len(g.a0),'ports':len(t.ports),'maximum_port_eigenvalue':float(max(t.mu))})
                                                                                 
 stage=time.perf_counter();m1=magnitudes(g,.1,10);coeff1=time.perf_counter()-stage
 loads=1+np.arange(41)/200.;union=np.zeros(len(m1),dtype=bool);one=[];allbounds=[];prunerows=[]
 stage=time.perf_counter()
 for load in loads:
  lower,upper=evaluate(k,m1,g.cls,g.beta,load);L=float(max(lower));U=float(max(upper));keep=upper>=L*(1-1e-13);union|=keep;one.append((L,U));allbounds.append((lower,upper))
  prunerows.append({'LoadMultiplier':float(load),'FullPointCount':len(m1),'FullOneBoxLower':L,'FullOneBoxUpper':U,'RequiredAtThisLoad':int(keep.sum())})
 pruning=time.perf_counter()-stage
 for i,load in enumerate(loads):
  gap=one[i][0]-float(max(allbounds[i][1][~union]));assert gap>0
  prunerows[i].update({'UnionRetained':int(union.sum()),'MaximumOmittedPointUpper':float(max(allbounds[i][1][~union])),'StrictOmissionMargin':gap})
 csvout(out/'pruning_audit.csv',prunerows)
 meta=g.meta[union];csvout(out/'retained_union_points.csv',[{'PointID':int(i+1),'ElementID':int(mm[0]),'End':int(mm[1]),'Phi_deg':float(mm[2])}for i,mm in zip(np.flatnonzero(union),meta)])
 full=g
                                                                                           
 fullspot={}
 for xi in [.1,1.,10.]:
  dm=direct_mag(full,xi)
  for load in [1.,1.1,1.2]:fullspot[(xi,load)]=float(max(direct_eval(k,dm,full.cls,full.beta,load)))
 g=FamilyTarget(t,k,1.,False)
 for name in ['a0','hq','hnorm','cls','beta','meta','ids']:setattr(g,name,getattr(g,name)[union])
 stage=time.perf_counter();edges=np.linspace(.1,10,65);mb=[magnitudes(g,lo,hi)for lo,hi in zip(edges[:-1],edges[1:])];coeff64=time.perf_counter()-stage
                                                                                                            
 xis=np.unique(np.round(np.r_[np.logspace(-1,1,17),edges],12));assert len(xis)==80
 stage=time.perf_counter();dmag=[direct_mag(g,xi)for xi in xis];directprep=time.perf_counter()-stage
 spot=[]
 for (xi,load),ref in fullspot.items():
  val=float(max(direct_eval(k,direct_mag(g,xi),g.cls,g.beta,load)));err=abs(val-ref);assert err<=1e-10
  spot.append({'Xi':xi,'LoadMultiplier':load,'FullGridTarget':ref,'UnionTarget':val,'AbsoluteDifference':err})
 csvout(out/'full_grid_spot_checks.csv',spot)
 def analysis(load):
  st=time.perf_counter();ll,uu=evaluate(k,m1[union],g.cls,g.beta,load);L1=float(max(ll));U1=float(max(uu));sec1=time.perf_counter()-st
  st=time.perf_counter();lb=[];ub=[]
  for mag in mb:
   ll,uu=evaluate(k,mag,g.cls,g.beta,load);lb.append(float(max(ll)));ub.append(float(max(uu)))
  L64=min(lb);U64=max(ub);sec64=time.perf_counter()-st
  st=time.perf_counter();vals=[float(max(direct_eval(k,m,g.cls,g.beta,load)))for m in dmag];sd=time.perf_counter()-st
  mn=min(vals);mx=max(vals);assert L1<=mn+1e-10 and L64<=mn+1e-10 and U1>=mx-1e-10 and U64>=mx-1e-10
  return {'LoadMultiplier':float(load),'OneBoxLower':L1,'OneBoxUpper':U1,'SixtyFourBoxLower':L64,'SixtyFourBoxUpper':U64,'AttainedMinimum':mn,'AttainedMaximum':mx,'OneBoxDecision':decide(L1,U1),'SixtyFourBoxDecision':decide(L64,U64),'OneBoxWidth':U1-L1,'SixtyFourBoxWidth':U64-L64,'WidthReductionPercent':100*(1-(U64-L64)/(U1-L1)),'LowerGap64':mn-L64,'UpperGap64':U64-mx,'OneBoxLowerMinusThreshold':L1-.8,'OneBoxUpperMinusThreshold':U1-.8,'SixtyFourLowerMinusThreshold':L64-.8,'SixtyFourUpperMinusThreshold':U64-.8,'AttainedMinimumMinusThreshold':mn-.8,'AttainedMaximumMinusThreshold':mx-.8,'AttainedMixedWitness':bool(mn<=.8<mx),'NearNumericalBoundary':min(abs(np.array([L1,U1,L64,U64,mn,mx])-.8))<=1e-10,'OneBoxKernelSeconds':sec1,'SixtyFourKernelSeconds':sec64,'AttainedKernelSeconds':sd,'RetainedPoints':int(union.sum()),'AttainedXiCount':len(xis)},vals
 anchors=list(csv.DictReader((HERE/'baseline_parameter_enclosures.csv').open(encoding='utf-8-sig')));smoke=[]
 for load in [1.,1.2]:
  rr,_=analysis(load)
  for n,keyL,keyU in [(1,'OneBoxLower','OneBoxUpper'),(64,'SixtyFourBoxLower','SixtyFourBoxUpper')]:
   ref=next(v for v in anchors if v['Kernel']=='range_only'and float(v['LoadMultiplier'])==load and int(v['Segments'])==n)
   err=max(abs(rr[keyL]-float(ref['OuterLower'])),abs(rr[keyU]-float(ref['OuterUpper'])));assert err<=1e-10
   smoke.append({'LoadMultiplier':load,'Segments':n,'MaximumAbsoluteRegressionError':err,'passed':True})
 csvout(out/'smoke_regression.csv',smoke)
 results=[];curves=[]
 if args.mode=='formal':
  for i,load in enumerate(loads):
   row,vals=analysis(float(load));row['NearNumericalBoundary']=bool(row['NearNumericalBoundary']);results.append(row)
   assert max(abs(row['OneBoxLower']-one[i][0]),abs(row['OneBoxUpper']-one[i][1]))<=1e-10
   for xi,val in zip(xis,vals):curves.append({'LoadMultiplier':float(load),'Xi':float(xi),'AttainedJ':val})
   print(f"load={load:.3f} 1box={row['OneBoxDecision']} 64box={row['SixtyFourBoxDecision']}",flush=True)
  csvout(out/'load_grid_results.csv',results);csvout(out/'attained_parameter_curves.csv',curves)
 transitions=[r['LoadMultiplier']for r in results if r['OneBoxDecision']=='unresolved'and r['SixtyFourBoxDecision']!='unresolved']
 result={'status':'PASS','mode':args.mode,'python_version':sys.version,'numpy':np.__version__,'platform':platform.platform(),'started_utc':started_utc,'protocol_sha256':sha(HERE/'protocol.json'),'source_sha256':{f:sha(HERE/f)for f in ['run_near_threshold.py','tower_core.py','tower_family.py']},'input_sha256':{p.name:sha(p)for p in sorted((HERE/'inputs').iterdir())if p.is_file()},'load_count':len(results),'xi_count':len(xis),'all_points':len(m1),'union_points':int(union.sum()),'decision_improvement_loads':transitions,'mixed_witness_loads':[r['LoadMultiplier']for r in results if r['AttainedMixedWitness']],'NT1':'supported_on_registered_grid'if transitions else'not_supported_on_registered_grid','NT2':'within_language_checks_pass; pending_independent_cross_language_audit','numerical_boundary_count':sum(r['NearNumericalBoundary']for r in results),'construction_seconds':build,'one_box_coefficient_preparation_seconds':coeff1,'full_grid_union_pruning_seconds':pruning,'sixty_four_coefficient_preparation_seconds':coeff64,'attained_coefficient_preparation_seconds':directprep,'total_wall_seconds':time.perf_counter()-started,'timing_scope':'Single execution with shared preparation and pruning reported separately.','physical_calibration':False,'independent_unused_test':False}
 if args.mode=='smoke':result['NT1']='not_evaluated_in_smoke_mode'
 dump(out/'run_summary.json',result);print(json.dumps(result),flush=True)
if __name__=='__main__':main()

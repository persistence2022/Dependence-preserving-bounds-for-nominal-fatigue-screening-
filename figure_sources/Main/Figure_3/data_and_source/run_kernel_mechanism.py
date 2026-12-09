                                                                                       
from pathlib import Path
import csv,hashlib,importlib.util,json,time
from datetime import datetime,timezone
import numpy as np
HERE=Path(__file__).resolve().parent;STAGE=HERE.parents[1];ROOT=STAGE.parent
import sys
sys.path.insert(0,str(STAGE/'04_code/python'))
import fatigue_core as fc
CFG=json.loads((STAGE/'02_protocol/protocol.json').read_text(encoding='utf-8'))
class Core:
    DATA=ROOT/'Submission Materials/Code and Data'
    @staticmethod
    def damage(a,sp,cl=2,beta=1.265):return fc.damage(a,sp,CFG,cl,beta)
    @staticmethod
    def interval(lo,hi,sp,cl=2,beta=1.265):return fc.interval(lo,hi,sp,CFG,cl,beta)[:2]
core=Core()

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rr):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
def main():
    start=time.perf_counter();protocol={'version':'KERNEL-EXPLORATORY','frozen_utc':datetime.now(timezone.utc).isoformat(),'classification':'Post-formal exploratory mechanism of the inherited nominal functional; no change to formal benchmark','selection':'Largest archived signed index in D17 legacy/original (data selected, not independent)','analyses':['signed normalized kernel response','shared coefficient versus per-bin sign relaxation','coefficient interval lower/upper at the fixed archived critical point','cycle and damage weighted cumulative corrected ranges']}
    (HERE/'protocol.json').write_text(json.dumps(protocol,indent=2),encoding='utf-8')
    bp=STAGE/'05_results/formal/spectra_bins.csv';ap=core.DATA/'expected_target/global_coverage/all_four_step_decomposition.csv';br=read(bp);sp={ch:tuple(np.array([float(r[key]) for r in br if r['Channel']==ch]) for key in ['Mean_Nmm','Range_Nmm','Count']) for ch in ['My','Mz']}
    aa=read(ap);rep=max([r for r in aa if r['CaseID']=='D17_section_legacy' and r['Spectrum']=='original'],key=lambda r:float(r['J4CommonSigned']))
    member=int(rep['ElementID']);cl=int(rep['MemberClass']);src=list((core.DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal/D17_section_legacy').rglob('member_summary.csv'));assert len(src)==1
    t=float(next(r['T_mm'] for r in read(src[0]) if int(r['ElementID'])==member));beta=float(fc.beta_for_thickness(t,CFG))
    response=[];bounds=[];relax=[];weighted=[]
    for ch in ['My','Mz']:
        c=float(rep['EnvelopeTransfer'+ch]);den=core.damage(np.array([c]),sp[ch],cl,beta)[0]
        for mult in np.linspace(-1.2,1.2,121):response.append(dict(Channel=ch,ElementID=member,Multiplier=mult,Coefficient=mult*c,Damage=float(core.damage(np.array([mult*c]),sp[ch],cl,beta)[0]),NormalizedDamage=float(core.damage(np.array([mult*c]),sp[ch],cl,beta)[0]/den)))
    for eps in np.linspace(0,.25,51):
        L=U=0.
        for ch in ['My','Mz']:
            a=float(rep['SignedTransfer'+ch]);c=float(rep['EnvelopeTransfer'+ch]);low,high=core.interval(np.array([a-eps*c]),np.array([a+eps*c]),sp[ch],cl,beta);L+=float(low[0]);U+=float(high[0])
        bounds.append(dict(ElementID=member,Epsilon=eps,Lower=L,Upper=U,Reference=float(rep['J4CommonSigned'])))
        assert L<=float(rep['J4CommonSigned'])+1e-12<=U+2e-12
    for rr in aa:
        x=float(rr['JPlusMinus']);y=float(rr['JBin']);assert y>=x-1e-12
        relax.append(dict(CaseID=rr['CaseID'],Spectrum=rr['Spectrum'],ElementID=int(rr['ElementID']),SharedUpper=x,BinwiseUpper=y,BinwiseExtraPercent=100*(y/x-1) if x>0 else 0.))
    m,r,n=sp['Mz'];a=float(rep['SignedTransferMz']);scorr=CFG['fatigue_parameters']['S_corr_MPa'];sn=CFG['fatigue_parameters']['sn_classes']['1' if cl==1 else 'other'];x=beta*abs(a)*r/(1-np.maximum(a*m/scorr,0));a1=10**sn['log10_a1'];a2=10**sn['log10_a2'];d=n*np.where(x<np.sqrt(a2/a1),x**5/a2,x**3/a1);order=np.argsort(x);nc=np.cumsum(n[order])/sum(n);dc=np.cumsum(d[order])/sum(d)
    for k,i in enumerate(order):weighted.append(dict(ElementID=member,Channel='Mz',CorrectedRange_MPa=x[i],CycleCount=n[i],DamageContribution=d[i],CumulativeCycleFraction=nc[k],CumulativeDamageFraction=dc[k]))
    for name,rr in [('signed_response.csv',response),('fixed_point_intervals.csv',bounds),('binwise_relaxation.csv',relax),('weighted_range.csv',weighted)]:write(name,rr)
    files=[bp,ap,src[0],Path(__file__),STAGE/'04_code/python/fatigue_core.py',STAGE/'02_protocol/protocol.json',HERE/'protocol.json']
    result={'status':'executed_and_checked_exploratory','elapsed_seconds':time.perf_counter()-start,'selected_member':member,'class':cl,'T_mm':t,'beta':beta,'FAT45_knee_MPa':float(np.sqrt(a2/a1)),'max_binwise_extra_percent':max(q['BinwiseExtraPercent'] for q in relax),'domain_min_denominator':float(np.min(1-np.maximum(a*m/scorr,0))),'bin_damage_sum':float(sum(d)),'kernel_damage':float(core.damage(np.array([a]),sp['Mz'],cl,beta)[0]),'new_FE_solves':0,'bindings':[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
    assert abs(result['bin_damage_sum']-result['kernel_damage'])<1e-12
    (HERE/'results.json').write_text(json.dumps(result,indent=2),encoding='utf-8');print(json.dumps({k:v for k,v in result.items() if k!='bindings'},indent=2))
if __name__=='__main__':main()

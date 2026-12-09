from pathlib import Path
import csv, hashlib, json, platform, time
from datetime import datetime, timezone
import numpy as np

HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[1]
STAGE2=ROOT/'scalar_analysis'
DATA=ROOT/'Submission Materials/Code and Data'

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def write(name,rows):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)

def evaluate(a,scorr,m,r,n,beta,a1,a2):
    h=np.maximum(a*m/scorr,0.);den=1-h
    if not np.all(den>0):raise ValueError('Outside declared finite domain')
    x=beta*abs(a)*r/den;knee=np.sqrt(a2/a1);power=np.where(x<knee,5.,3.)
    d=n*np.where(x<knee,x**5/a2,x**3/a1);D=float(np.sum(d))
    if not D>0:raise ValueError('Log elasticity undefined for D=0')
    weights=d/D;sn=float(weights@power);amplification=float(weights@(power*h/den))
    ea=float(weights@(power/den));es=-amplification
    return dict(Damage=D,SNElasticity=sn,MeanAmplification=amplification,ElasticityA=ea,
                ElasticityS=es,MinimumDenominator=float(np.min(den)),
                TensileMeanDamageFraction=float(np.sum(weights[h>0])),
                AboveKneeDamageFraction=float(np.sum(weights[x>=knee])),
                KneeRelativeDistance=float(np.min(abs(x-knee)/knee))),x>=knee

def numerical_derivative(a,s,m,r,n,beta,a1,a2,basebranch):

    step=1e-5
    for _ in range(8):
        vals=[]; branches=[]
        for aa,ss in [(a*np.exp(step),s),(a*np.exp(-step),s),(a,s*np.exp(step)),(a,s*np.exp(-step))]:
            val,br=evaluate(aa,ss,m,r,n,beta,a1,a2);vals.append(val['Damage']);branches.append(br)
        if all(np.array_equal(br,basebranch) for br in branches):
            da=(np.log(vals[0])-np.log(vals[1]))/(2*step)
            ds=(np.log(vals[2])-np.log(vals[3]))/(2*step)
            return float(da),float(ds),step
        step*=.1
    raise ValueError('A differentiability boundary cannot be separated at the tested precision')

def main():
    started=time.perf_counter()
    protocol={'Version':'KERNEL-ELASTICITY','FrozenUTC':datetime.now(timezone.utc).isoformat(),
              'Classification':'Exploratory, after review of scalar analysis and original data; not an unused test set',
              'Point':'D17_section_legacy / original / ElementID 148 / archived signed critical point',
              'CoefficientFactors':[float(x) for x in np.linspace(.25,1.5,101)],
              'Variants':['original','zero_mean'],'CorrectionScale_MPa':345.0,
              'Validation':'Analytic identity; independent log-coordinate central differences with smooth-branch verification',
              'DerivativeToleranceAbsolute':2e-5,'ClosureToleranceAbsolute':2e-12,
              'Interpretation':'Fixed point/channel inherited functional; no control-point reselection or physical calibration'}
    (HERE/'elasticity_protocol.json').write_text(json.dumps(protocol,indent=2),encoding='utf-8')
    bp=STAGE2/'05_results/spectra_bins.csv'; ap=DATA/'expected_target/global_coverage/all_four_step_decomposition.csv'
    rows=read(ap);select=[r for r in rows if r['CaseID']=='D17_section_legacy' and r['Spectrum']=='original' and int(r['ElementID'])==148]
    assert len(select)==1;ref=select[0];cl=int(ref['MemberClass'])
    pp=list((DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal/D17_section_legacy').rglob('member_summary.csv'))
    assert len(pp)==1;sec=next(r for r in read(pp[0]) if int(r['ElementID'])==148)
    thickness=float(sec['T_mm']);beta=1.265*max(1,(thickness/25)**.25)
    a1,a2=(10**11.855,10**15.091) if cl==1 else (10**11.261,10**14.101)
    bins=read(bp);out=[];baseline=[]
    for ch in ['My','Mz']:
        arr=[r for r in bins if r['Channel']==ch]
        m,rr,n=(np.array([float(r[k]) for r in arr]) for k in ['Mean_Nmm','Range_Nmm','Count'])
        assert np.all(n>0) and np.all(rr>=0);coef=float(ref['SignedTransfer'+ch]);assert coef!=0
        for variant in protocol['Variants']:
            mm=m if variant=='original' else np.zeros_like(m)
            for factor in protocol['CoefficientFactors']:
                a=coef*factor;stats,branch=evaluate(a,345.,mm,rr,n,beta,a1,a2)
                da,ds,h=numerical_derivative(a,345.,mm,rr,n,beta,a1,a2,branch)
                row={'Channel':ch,'Variant':variant,'ElementID':148,'MemberClass':cl,'CoefficientFactor':factor,
                     'SignedCoefficient_MPa_per_Nmm':a,'BaselineCoefficient_MPa_per_Nmm':coef,'CorrectionScale_MPa':345.,
                     'Thickness_mm':thickness,'Beta':beta,**stats,'FiniteDifferenceA':da,'FiniteDifferenceS':ds,
                     'FiniteDifferenceStep':h,'DerivativeAbsoluteErrorA':abs(da-stats['ElasticityA']),
                     'DerivativeAbsoluteErrorS':abs(ds-stats['ElasticityS']),
                     'IdentityAbsoluteError':abs(stats['ElasticityA']+stats['ElasticityS']-stats['SNElasticity'])}
                assert row['DerivativeAbsoluteErrorA']<protocol['DerivativeToleranceAbsolute']
                assert row['DerivativeAbsoluteErrorS']<protocol['DerivativeToleranceAbsolute']
                assert row['IdentityAbsoluteError']<protocol['ClosureToleranceAbsolute']
                assert 3-1e-12<=stats['SNElasticity']<=5+1e-12
                assert stats['MeanAmplification']>=0
                if variant=='zero_mean':assert stats['MeanAmplification']==0 and stats['ElasticityS']==0
                out.append(row)
                if abs(factor-1)<1e-12:baseline.append(row)
    baseline_sum=sum(r['Damage'] for r in baseline if r['Variant']=='original')
    baseline_error=abs(baseline_sum-float(ref['J4CommonSigned']))
    assert baseline_error<2e-12
    write('elasticity_decomposition.csv',out);write('elasticity_baseline.csv',baseline)
    files=[bp,ap,pp[0],Path(__file__),HERE/'elasticity_protocol.json']
    result={'status':'executed_and_verified','Version':protocol['Version'],'Runtime':platform.python_version(),
            'NumPy':np.__version__,'Rows':len(out),'BaselineRows':len(baseline),'NewStructuralSolves':0,
            'BaselineSumOfChannels':baseline_sum,'BaselineArchivedDifference':baseline_error,
            'MaxDerivativeAbsoluteErrorA':max(r['DerivativeAbsoluteErrorA'] for r in out),
            'MaxDerivativeAbsoluteErrorS':max(r['DerivativeAbsoluteErrorS'] for r in out),
            'MaxIdentityAbsoluteError':max(r['IdentityAbsoluteError'] for r in out),
            'MinimumDomainDenominator':min(r['MinimumDenominator'] for r in out),
            'MaximumMeanAmplification':max(r['MeanAmplification'] for r in out),
            'ElapsedSeconds':time.perf_counter()-started,
            'Bindings':[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]}
    (HERE/'elasticity_validation.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='Bindings'},indent=2))

if __name__=='__main__':main()

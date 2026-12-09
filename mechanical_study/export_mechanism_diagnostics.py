from pathlib import Path
import csv,json,hashlib
import numpy as np
from tower_core import Kernels,directional_extrema
from tower_family import FamilyTower,FamilyTarget
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvout(p,rows):
    with p.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def main():
    out=HERE/'runs'/'exploratory_mechanism_diagnostics';out.mkdir(exist_ok=False)
    t=FamilyTower(HERE/'inputs');k=Kernels(HERE/'inputs');g=FamilyTarget(t,k,1.,False)
    take=(t.meta[:,0]==147)&(t.meta[:,1]==2)&(abs(t.meta[:,2]-330)<1e-10)
    ix=int(np.flatnonzero(take)[0]);a=t.coeff(1.)[ix];angles=np.arange(0,360,5)
    az=-np.sin(np.deg2rad(angles))*a[0]+np.cos(np.deg2rad(angles))*a[1]
                                                                              
    maximum=np.max(abs(az));direction=int(angles[np.flatnonzero(abs(abs(az)-maximum)<=1e-13*maximum)[0]])
    vdir=np.array([-np.sin(np.deg2rad(direction)),np.cos(np.deg2rad(direction)),0.])
    for name in ['a0','hq','hnorm','cls','beta','meta','ids']:setattr(g,name,getattr(g,name)[[ix]])
    g.dirs=np.vstack([vdir,[0,0,1]])
    curves=[];members=[];boxes=[]
    for theta in np.logspace(-1,1,17):
        aa=t.coeff(theta);ap=aa[ix];ay=float(ap@vdir);az=float(ap[2])
        curves.append({'Theta':theta,'ElementID':147,'End':2,'Phi_deg':330,'FixedMyDirection_deg':direction,'CoefficientMy_MPa_per_Nmm':ay,'CoefficientMz_MPa_per_Nmm':az})
        for mean in [False,True]:
            tag='inherited_mean' if mean else 'range_only'
            for e in [142,147]:
                ids=np.flatnonzero(t.meta[:,0]==e);a=aa[ids];cl=t.cls[ids];be=t.beta[ids];v=directional_extrema(a)
                D=np.maximum(k.damage(v,cl,be,'My',mean),k.damage(-v,cl,be,'My',mean))+k.damage(a[:,2],cl,be,'Mz',mean)
                j=int(np.argmax(D));members.append({'Kernel':tag,'Theta':theta,'ElementID':e,'MemberMaximumJ':float(D[j]),'CriticalEnd':t.meta[ids[j],1],'CriticalPhi_deg':t.meta[ids[j],2]})
    for n in [1,4,16,64]:
        edges=np.linspace(.1,10,n+1)
        for j,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
            l,u=g.coefficient_intervals(lo,hi)
            boxes.append({'Segments':n,'Segment':j+1,'ThetaLower':lo,'ThetaUpper':hi,'CoefficientMyLower':float(l[0,0]),'CoefficientMyUpper':float(u[0,0]),'CoefficientMzLower':float(l[0,1]),'CoefficientMzUpper':float(u[0,1])})
    csvout(out/'shared_parameter_coefficient_path.csv',curves);csvout(out/'shared_parameter_coefficient_boxes.csv',boxes);csvout(out/'member_142_147_comparison.csv',members)
    record={'analysis_status':'exploratory coefficient-path diagnostic','selection':'fixed E147/end2/phi330; smallest maximising range-only direction at theta=1 held fixed','direction_deg':direction,'no_new_FE':True,'input_hashes':{str(p.relative_to(HERE)):sha(p) for p in (HERE/'inputs').glob('*')},'script_sha256':sha(Path(__file__)),'coefficient_units':'MPa per N mm','theoretical_boxes':'Loewner and Taylor outer enclosures in real arithmetic, evaluated with round-to-nearest floating-point arithmetic.'}
    (out/'diagnostic_record.json').write_text(json.dumps(record,indent=2),encoding='utf-8')
    print(json.dumps({'output':str(out),'direction':direction}))
if __name__=='__main__':main()

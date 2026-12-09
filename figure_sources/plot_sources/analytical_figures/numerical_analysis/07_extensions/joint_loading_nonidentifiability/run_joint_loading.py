                                                                                
import csv
import hashlib
import json
import math
import platform
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pypdfium2 as pdfium
from reportlab.graphics import renderPDF, renderSVG
from reportlab.graphics.shapes import Drawing, Line, PolyLine, Circle, String
from reportlab.lib.colors import HexColor, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

BASE=Path(__file__).resolve().parent
STAGE=BASE.parents[1]
FIG=STAGE/'06_figures/Figure09_joint_loading'
COLORS=['#0072B2','#D55E00','#009E73']
INK='#20252B';GRID='#D9DEE3'

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def csv_write(path,rows):
    with path.open('w',encoding='utf-8-sig',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def text(d,x,y,s,size=8,color=INK,bold=False,anchor='start'):
    d.add(String(x,y,s,fontName='TNR-Bold' if bold else 'TNR',fontSize=size,fillColor=HexColor(color),textAnchor=anchor))

def line(d,x1,y1,x2,y2,color=GRID,width=.5,dash=None):
    v=Line(x1,y1,x2,y2,strokeColor=HexColor(color),strokeWidth=width)
    if dash:v.strokeDashArray=dash
    d.add(v)

def panel(d,index,title,xlim,ylim,xlabel,ylabel,xticks,yticks,ylog=False):
    ox=15+(index%2)*252;oy=197-(index//2)*180;x=ox+35;y=oy+45;w=193;h=98
    text(d,ox,oy+159,chr(97+index),10,bold=True);text(d,ox+14,oy+159,title,9,bold=True)
    scale=(lambda v:math.log10(v)) if ylog else (lambda v:v)
    px=lambda v:x+(v-xlim[0])/(xlim[1]-xlim[0])*w
    py=lambda v:y+(scale(v)-scale(ylim[0]))/(scale(ylim[1])-scale(ylim[0]))*h
    for v in xticks:
        line(d,px(v),y,px(v),y-3,INK);text(d,px(v),y-13,f'{v:g}',8,anchor='middle')
    for v in yticks:
        line(d,x,py(v),x+w,py(v));text(d,x-5,py(v)-2.5,f'{v:g}',8,anchor='end')
    line(d,x,y,x+w,y,INK,.7);line(d,x,y,x,y+h,INK,.7)
    text(d,x+w/2,y-28,xlabel,8,anchor='middle');text(d,x,y+h+5,ylabel,8)
    return dict(d=d,px=px,py=py,x=x,y=y,w=w,h=h,ox=ox,oy=oy,xlim=xlim,ylim=ylim)

def curve(p,x,y,color,width=1.1,dash=None,markers=False,connect=True):
    x=np.asarray(x);y=np.asarray(y)
    assert np.all(x>=p['xlim'][0]-1e-12) and np.all(x<=p['xlim'][1]+1e-12)
    assert np.all(y>=p['ylim'][0]-1e-12) and np.all(y<=p['ylim'][1]+1e-12)
    coords=[v for a,b in zip(x,y) for v in (p['px'](float(a)),p['py'](float(b)))]
    plot=PolyLine(coords,strokeColor=HexColor(color),strokeWidth=width)
    if dash:plot.strokeDashArray=dash
    plot.__dict__['_publication_role']='data'
    if connect:p['d'].add(plot)
    if markers:
        for a,b in zip(x,y):
            o=Circle(p['px'](float(a)),p['py'](float(b)),1.8,fillColor=white,strokeColor=HexColor(color),strokeWidth=.6);o.__dict__['_publication_role']='marker';p['d'].add(o)

def key(d,x,y,label,color,dash=None,markers=False,connect=True):
    if connect:line(d,x,y+2,x+16,y+2,color,1.1,dash)
    if markers:
        o=Circle(x+8,y+2,1.8,fillColor=white,strokeColor=HexColor(color),strokeWidth=.6);o.__dict__['_publication_role']='marker';d.add(o)
    text(d,x+21,y,label,8)

def plot(phase,history):
    pdfmetrics.registerFont(TTFont('TNR',r'C:\Windows\Fonts\times.ttf'))
    pdfmetrics.registerFont(TTFont('TNR-Bold',r'C:\Windows\Fonts\timesbd.ttf'))
    d=Drawing(510.24,403)
    text(d,14,383,'Marginal cycles cannot identify a synchronous stress target',12,bold=True)
    text(d,14,369,'Analytic phase counterexample; dimensionless signals, not tower observations',8,color='#556B7B')
    time_fraction=np.array([r['TimeFraction'] for r in history if r['Phase_deg']==0])
    at0=[r for r in history if r['Phase_deg']==0];at180=[r for r in history if r['Phase_deg']==180]
    p=panel(d,0,'Identical marginal cycle descriptors',(0,1),(-1.1,1.1),'Time / period','Channel signal (dimensionless)',[0,.25,.5,.75,1],[-1,0,1])
    curve(p,time_fraction,[r['M1'] for r in at0],COLORS[0],1.1)
    curve(p,time_fraction,[r['M2'] for r in at0],COLORS[1],1.1,[4,2])
    curve(p,time_fraction,[r['M2'] for r in at180],COLORS[1],1.1,[4,1.5,1,1.5])
    key(d,p['ox']+35,p['oy']+7,'M1',COLORS[0]);key(d,p['ox']+94,p['oy']+7,'M2, phase 0°',COLORS[1],[4,2])
    key(d,p['ox']+35,p['oy']-5,'M2, phase 180°',COLORS[1],[4,1.5,1,1.5])
    p=panel(d,1,'The synchronous sum is different',(0,1),(-1.65,1.65),'Time / period','Stress σ = M1 + 0.5 M2',[0,.25,.5,.75,1],[-1.5,0,1.5])
    curve(p,time_fraction,[r['Stress'] for r in at0],COLORS[0],1.1)
    curve(p,time_fraction,[r['Stress'] for r in at180],COLORS[1],1.1,[4,2])
    key(d,p['ox']+35,p['oy']+7,'Phase 0° (range 3)',COLORS[0]);key(d,p['ox']+35,p['oy']-5,'Phase 180° (range 1)',COLORS[1],[4,2])
    angles=np.array([r['Phase_deg'] for r in phase]);ranges=np.array([r['AnalyticStressRange'] for r in phase])
    dense=np.linspace(0,180,361);analytic=2*np.sqrt(1.25+np.cos(np.deg2rad(dense)))
    p=panel(d,2,'Combined range depends on phase',(0,180),(.8,3.2),'Relative channel phase (degrees)','Combined stress range',[0,45,90,135,180],[1,1.5,2,2.5,3])
    curve(p,dense,analytic,COLORS[0],1.1)
    curve(p,angles,[r['NumericalStressRange'] for r in phase],COLORS[1],1.1,markers=True,connect=False)
    key(d,p['ox']+35,p['oy']+3,'Analytic',COLORS[0]);key(d,p['ox']+118,p['oy']+3,'Dense grid',COLORS[1],markers=True,connect=False)
    p=panel(d,3,'Pure-power fatigue amplifies the gap',(0,180),(.9,350),'Relative channel phase (degrees)','Dp / Dp at phase 180°',[0,45,90,135,180],[1,3,10,30,100,300],ylog=True)
    curve(p,dense,analytic**3,COLORS[0],1.1)
    curve(p,dense,analytic**5,COLORS[1],1.1,[4,2])
    text(d,p['px'](8),p['py'](27)+6,'27',8,COLORS[0]);text(d,p['px'](8),p['py'](243)+5,'243',8,COLORS[1])
    key(d,p['ox']+35,p['oy']+3,'p = 3',COLORS[0]);key(d,p['ox']+118,p['oy']+3,'p = 5',COLORS[1],[4,2])
    FIG.mkdir(parents=True,exist_ok=True);name='Figure09_joint_loading'
    renderPDF.drawToFile(d,str(FIG/(name+'.pdf')));renderSVG.drawToFile(d,str(FIG/(name+'.svg')))
    pdf=pdfium.PdfDocument(str(FIG/(name+'.pdf')));bitmap=pdf[0].render(scale=2.2);bitmap.to_pil().save(FIG/(name+'.png'));pdf.close()

def main():
    started=time.perf_counter();cfg=json.loads((BASE/'protocol.json').read_text(encoding='utf8'))
    angles=np.array(cfg['Construction']['JointPhases_deg']);phi=np.deg2rad(angles)
    analytic_range=2*np.sqrt(1.25+np.cos(phi));convergence=[];all_phase=[]
    max_bound_excess=0.;max_mean=0.;previous=float('inf')
    for n in cfg['GridSizes']:
        t=2*np.pi*np.arange(n)/n
        m1=np.sin(t);m2=np.sin(t[None,:]+phi[:,None]);stress=m1[None,:]+.5*m2
        r1=np.ptp(m1);r2=np.ptp(m2,axis=1);rs=np.ptp(stress,axis=1)
        e1=abs(r1-2);e2=np.abs(r2-2);es=np.abs(rs-analytic_range)
        one_minus_cos=2*np.sin(np.pi/(2*n))**2
        marginal_bound=2*one_minus_cos;stress_bound=analytic_range*one_minus_cos
        excess=max(float(e1-marginal_bound),float(np.max(e2-marginal_bound)),float(np.max(es-stress_bound)),0.)
        means=max(float(abs(np.mean(m1))),float(np.max(abs(np.mean(m2,axis=1)))),float(np.max(abs(np.mean(stress,axis=1)))))
        assert excess<=1e-12 and means<=1e-12 and float(np.max(es))<=previous+1e-12
        previous=float(np.max(es));max_bound_excess=max(max_bound_excess,excess);max_mean=max(max_mean,means)
        convergence.append(dict(GridSize=n,MaxStressRangeError=float(np.max(es)),MaxM1RangeError=float(e1),MaxM2RangeError=float(np.max(e2)),MaxStressRangeBound=float(np.max(stress_bound)),MarginalRangeBound=float(marginal_bound),MaxMeanError=means,RangeErrorBoundExcess=excess))
        if n==max(cfg['GridSizes']):
            for j,angle in enumerate(angles):
                all_phase.append(dict(Phase_deg=int(angle),Synthetic=True,GridSize=n,AnalyticMarginalRange=2,AnalyticMarginalMean=0,AnalyticCountPerPeriod=1,
                    NumericalM1Range=float(r1),NumericalM2Range=float(r2[j]),NumericalM1Mean=float(np.mean(m1)),NumericalM2Mean=float(np.mean(m2[j])),
                    AnalyticStressRange=float(analytic_range[j]),NumericalStressRange=float(rs[j]),StressRangeAbsoluteError=float(es[j]),
                    NormalizedPurePowerDamage_p3=float(analytic_range[j]**3),NormalizedPurePowerDamage_p5=float(analytic_range[j]**5)))
    assert previous<cfg['Verification']['FinestGridMaximumRangeError']
    assert abs(analytic_range[0]/analytic_range[-1]-3)<1e-12
    assert abs((analytic_range[0]/analytic_range[-1])**3-27)<1e-12
    assert abs((analytic_range[0]/analytic_range[-1])**5-243)<1e-12
    history=[]
    for angle in (0,180):
        for fraction in np.linspace(0,1,513):
            t=2*np.pi*fraction;m1=np.sin(t);m2=np.sin(t+np.deg2rad(angle))
            history.append(dict(Phase_deg=angle,TimeFraction=float(fraction),M1=float(m1),M2=float(m2),Stress=float(m1+.5*m2),Synthetic=True))
    csv_write(BASE/'phase_analysis.csv',all_phase);csv_write(BASE/'grid_convergence.csv',convergence);csv_write(BASE/'history_extremes.csv',history)
    validation=dict(Version=cfg['Version'],ExecutedUTC=datetime.now(timezone.utc).isoformat(),Python=platform.python_version(),NumPy=np.__version__,MATLABExecuted=False,
        ProtocolSHA256=sha(BASE/'protocol.json'),ProgramSHA256=sha(__file__),PhaseCount=len(angles),GridSizes=cfg['GridSizes'],
        FinestGridMaximumStressRangeError=previous,MaximumBoundExcess=max_bound_excess,MaximumMeanError=max_mean,
        StressRangeRatio=3.,PurePowerDamageRatio_p3=27.,PurePowerDamageRatio_p5=243.,AllChecksPassed=True,
        NewPhysicalObservations=0,RainflowSoftwareValidation=False,FreshIndependentPhysicalValidation=False,
        Meaning='Explicit mathematical non-identifiability counterexample. Same single-channel sinusoidal cycle descriptors can coexist with distinct synchronous stress targets.',ElapsedAnalysisSeconds=time.perf_counter()-started)
    (BASE/'validation.json').write_text(json.dumps(validation,indent=2),encoding='utf8')
    plot(all_phase,history)
    caption=(
        "Figure S4. Phase dependence with identical marginal cycle descriptors. (a) M_1 = sin(t) and M_2 = sin(t + φ) at φ = 0° and 180°. Each marginal has mean zero and range two. (b) Synchronous stress σ = M_1 + 0.5M_2, with ranges three and one at the two phases. (c) Analytical combined range R_σ(φ) = 2sqrt(1.25 + cos φ) and numerical values from a 16,384-point periodic grid at 37 phases. (d) Range-power ratios [R_σ(φ)/R_σ(180°)]^(p) for p = 3 and 5, with maxima 27 and 243. All signals are dimensionless analytical constructions. The power ratios isolate phase effects on the synchronous target."
    )
    (FIG/'caption.md').write_text('# Figure09_joint_loading\n\n'+caption+'\n\nHypothesis: information sufficiency for the proposed fatigue target. Proposed allocation: Supplementary Information or main-text boundary-of-inference figure.\n\nNative editable sources: SVG and the actual ReportLab program at ../../07_extensions/joint_loading_nonidentifiability/run_joint_loading.py. PNG is only a QA render.\n',encoding='utf8')
    inputs=[BASE/n for n in ('protocol.json','phase_analysis.csv','grid_convergence.csv','history_extremes.csv','validation.json')]
    for path in inputs:shutil.copyfile(path,FIG/path.name)
    bindings=[{'Path':str(path.relative_to(STAGE)).replace('\\','/'),'SHA256':sha(path)} for path in inputs+[Path(__file__)]]
    (FIG/'provenance.json').write_text(json.dumps(bindings,indent=2),encoding='utf8')
    print(json.dumps(validation,indent=2))

if __name__=='__main__':main()

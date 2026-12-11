from pathlib import Path
import csv, json, math, hashlib, shutil
import numpy as np
from reportlab.graphics.shapes import Drawing, Rect, Line, Circle, String, Polygon, PolyLine
from reportlab.graphics import renderPDF, renderSVG
from reportlab.lib.colors import HexColor, Color, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pypdfium2 as pdfium

FINAL=Path(__file__).resolve().parents[2];ROOT=FINAL.parent;ST=ROOT/'analytical_figures/numerical_analysis';RES=ST/'05_results/formal';LOC=ST/'03_local_only/results';FIG=FINAL/'03_figures/regenerated'
pdfmetrics.registerFont(TTFont('TNR',r'C:\Windows\Fonts\times.ttf'))
pdfmetrics.registerFont(TTFont('TNR-Bold',r'C:\Windows\Fonts\timesbd.ttf'))
C=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00'];INK='#20252B';GRID='#D9DEE3';LIGHT='#EEF0F2'
SERIES_DASH=[None,[4,2],[4,1.5,1,1.5],[1,1.8],None]
SERIES_MARKER=['circle','square','triangle','diamond','x']
ORDER_COLOURS=['#00224E','#35456C','#666970','#948E77','#C8B866']
names={'D17_section_legacy':'Legacy','D17_section_plate_all_conditional':'Plate all','D17_section_plate_to_leg':'Plate leg','D17_section_rigid':'Rigid'}

def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))

def txt(d,x,y,s,size=8,color=INK,anchor='start',bold=False):
    d.add(String(x,y,str(s),fontName='TNR-Bold' if bold else 'TNR',fontSize=size,fillColor=HexColor(color),textAnchor=anchor))

def line(d,x1,y1,x2,y2,col=GRID,width=.30,dash=None):
    a=Line(x1,y1,x2,y2,strokeColor=HexColor(col),strokeWidth=width)
    if dash:a.strokeDashArray=dash
    if col==GRID:a.__dict__['_publication_role']='grid'
    elif col==INK and dash:a.__dict__['_publication_role']='reference'
    d.add(a)
    return a

def cividis(t):
    if not hasattr(cividis,'lut'):
        lut_path=Path(__file__).resolve().parents[4]/'style/cividis_256.csv'
        cividis.lut=np.loadtxt(lut_path,delimiter=',',skiprows=1)
        assert cividis.lut.shape==(256,3)
    return Color(*cividis.lut[int(round(min(1,max(0,float(t)))*255))])

def new(title,note='',rows=2):
    shift=180*(rows-2);d=Drawing(510.24,403+shift);txt(d,14,383+shift,title,12,bold=True)
    if note:txt(d,14,369+shift,note,8,color='#556B7B')
    return d

def panel(d,index,title,xlim,ylim,xlabel,ylabel,xticks=None,yticks=None,xlog=False,ylog=False):
    col=index%2;row=index//2;ox=15+col*252;oy=d.height-206-row*180
    txt(d,ox,oy+159,chr(97+index),10,bold=True);txt(d,ox+14,oy+159,title,9,bold=True)
    x=ox+35;y=oy+45;w=193;h=98
    fx=(lambda v:math.log10(max(v,1e-300))) if xlog else (lambda v:v)
    fy=(lambda v:math.log10(max(v,1e-300))) if ylog else (lambda v:v)
    def px(v):return x+(fx(v)-fx(xlim[0]))/(fx(xlim[1])-fx(xlim[0]))*w
    def py(v):return y+(fy(v)-fy(ylim[0]))/(fy(ylim[1])-fy(ylim[0]))*h
    if xticks is None:xticks=np.linspace(*xlim,5)
    if yticks is None:yticks=np.linspace(*ylim,5)
    def lab(v):
        if abs(v)>=1000:return f'{v:g}'
        if 0<abs(v)<.001:return f'{v:.0e}'
        return f'{v:.3g}'
    for v in yticks:
        line(d,x,py(v),x+w,py(v));txt(d,x-5,py(v)-2.5,lab(v),7.5,anchor='end')
    for v in xticks:
        line(d,px(v),y,px(v),y-3,INK);txt(d,px(v),y-13,lab(v),7.5,anchor='middle')
    line(d,x,y,x+w,y,INK,.65);line(d,x,y,x,y+h,INK,.65)
    txt(d,x+w/2,y-28,xlabel,8,anchor='middle');txt(d,x,y+h+5,ylabel,8)
    return dict(d=d,px=px,py=py,x=x,y=y,w=w,h=h,ox=ox,oy=oy,xlim=xlim,ylim=ylim)

def draw_marker(d,x,y,col,marker='circle',r=1.8,open=False):
    kw=dict(fillColor=white if open else HexColor(col),strokeColor=HexColor(col),strokeWidth=.6)
    if marker=='square':obj=Rect(x-r,y-r,2*r,2*r,**kw)
    elif marker=='triangle':obj=Polygon([x,y+r*1.15,x-r,y-r,x+r,y-r],**kw)
    elif marker=='diamond':obj=Polygon([x,y+r*1.15,x+r*1.15,y,x,y-r*1.15,x-r*1.15,y],**kw)
    elif marker=='x':
        for xy in [(x-r,y-r,x+r,y+r),(x-r,y+r,x+r,y-r)]:line(d,*xy,col,.6).__dict__['_publication_role']='marker'
        return
    else:obj=Circle(x,y,r,**kw)
    obj.__dict__['_publication_role']='marker'
    d.add(obj)

def points(p,xx,yy,col=C[0],r=1.8,connect=False,dash=None,open=False,marker='circle',linewidth=1.10,every=1):
    pairs=[(float(a),float(b)) for a,b in zip(xx,yy)]
    assert all(math.isfinite(a) and math.isfinite(b) for a,b in pairs),'Non-finite plotted data must be handled explicitly'
    assert all(p['xlim'][0]-1e-12<=a<=p['xlim'][1]+1e-12 and p['ylim'][0]-1e-12<=b<=p['ylim'][1]+1e-12 for a,b in pairs),'Plot limits would exclude data'
    if connect and len(pairs)>1:
        curve=PolyLine([v for x,y in pairs for v in (p['px'](x),p['py'](y))],strokeColor=HexColor(col),strokeWidth=linewidth,fillColor=None)
        if dash:curve.strokeDashArray=dash
        curve.__dict__['_publication_role']='data'
        p['d'].add(curve)
    if r:
        for i,(x,y) in enumerate(pairs):
            if i%max(1,int(every))==0 or i==len(pairs)-1:draw_marker(p['d'],p['px'](x),p['py'](y),col,marker,r,open)

def legend(d,x,y,items,spacing=65):
    for k,item in enumerate(items):
        label,col=item[:2];style=item[2] if len(item)>2 else {};xx=x+k*spacing;yy=y+2
        key=12
        if style.get('kind')=='patch':d.add(Rect(xx,yy-2.5,key,5,fillColor=HexColor(col),strokeColor=None))
        else:
            if style.get('connect',True):line(d,xx,yy,xx+key,yy,col,style.get('linewidth',1.10),style.get('dash')).__dict__['_publication_role']='legend'
            if style.get('marker'):draw_marker(d,xx+key/2,yy,col,style['marker'],style.get('r',1.8),style.get('open',False))
        txt(d,xx+key+4,y,label,7.5)

def bars(p,values,labels,cols=None,width=.65,base=0):
    if cols is None:cols=C
    for k,(v,lab) in enumerate(zip(values,labels)):
        left=p['px'](k-width/2);bottom=p['py'](base);hh=p['py'](v)-bottom
        p['d'].add(Rect(left,bottom,p['px'](k+width/2)-left,hh,fillColor=HexColor(cols[k%len(cols)]),strokeColor=None))
        txt(p['d'],p['px'](k),p['y']-13,lab,7.3,anchor='middle')

REG=[]
def save(d,num,slug,paths,caption,findings,hyp,allocation='Main'):
    name=f'Figure{num:02d}_{slug}';folder=FIG/name;folder.mkdir(parents=True,exist_ok=True)
    renderPDF.drawToFile(d,str(folder/(name+'.pdf')))
    renderSVG.drawToFile(d,str(folder/(name+'.svg')))
    pdf=pdfium.PdfDocument(str(folder/(name+'.pdf')));page=pdf[0];im=page.render(scale=2.2).to_pil();im.save(folder/(name+'.png'));pdf.close()
    binds=[]
    for p in paths:
        p=Path(p);target=folder/p.name;shutil.copyfile(p,target)
        binds.append({'path':str(p.relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'plot_data_copy':p.name})
    binds.append({'path':str(Path(__file__).relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
    review_source=Path(__file__).with_name('make_scientific_figures.py')
    binds.append({'path':str(review_source.relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(review_source.read_bytes()).hexdigest()})
    (folder/'provenance.json').write_text(json.dumps(binds,ensure_ascii=False,indent=2),encoding='utf-8')
    (folder/'caption.md').write_text(f'# {name}\n\n{caption}\n\nKey findings: {findings}\n\nHypothesis: {hyp}. Proposed allocation: {allocation}.\n\nSources: ../../04_code/python/make_scientific_figures.py and make_figures.py. SVG objects remain editable; PDF has embedded Times New Roman. PNG is a QA render only.\n',encoding='utf-8')
    REG.append(dict(Figure=name,Hypothesis=hyp,Allocation=allocation,Panels=4,Native='SVG + ReportLab Python source',Exports='PDF; PNG for QA',KeyFinding=findings))

def f2():
    bs=read(RES/'spectra_bins.csv');rr=[r for r in read(RES/'archive_member_analysis.csv') if r['Spectrum']=='original'];ss=[r for r in read(RES/'archive_summary.csv') if r['Spectrum']=='original']
    d=new('Input spectra and the nominal tower response','Marginal spectra and signed transfer coefficients of the D17 model')
    common_color_max=max(math.log10(float(r['Count'])+1) for r in bs)
    for idx,ch in enumerate(('My','Mz')):
        ar=[r for r in bs if r['Channel']==ch]; xx=np.array([float(r['Mean_Nmm'])/1e9 for r in ar]);yy=np.array([float(r['Range_Nmm'])/1e9 for r in ar]);cc=np.log10(np.array([float(r['Count']) for r in ar])+1)
        xl=(-80,90) if ch=='My' else (-11,9);yl=(0,170) if ch=='My' else (0,16)
        p=panel(d,idx,ch+' marginal cycle spectrum',xl,yl,'Mean moment (MN m)','Range (MN m)')
        for x,y,v in zip(xx,yy,cc):
            t=v/common_color_max;color=cividis(t)
            obj=Rect(p['px'](x)-.65,p['py'](y)-.65,1.3,1.3,fillColor=color,strokeColor=None);obj.__dict__['_publication_role']='density';d.add(obj)
                                                                             
        txt(d,p['x'],p['oy']+3,'log10(n + 1)',8)
        for kk in range(256):
            t=kk/255;obj=Rect(p['x']+65+kk*70/256,p['oy']+3,70/256+.02,5,fillColor=cividis(t),strokeColor=None);obj.__dict__['_publication_role']='density';d.add(obj)
        txt(d,p['x']+60,p['oy']+3,'0',8,anchor='end');txt(d,p['x']+140,p['oy']+3,f'{common_color_max:.1f}',8)
    p=panel(d,2,'Positive-envelope comparison',(0,.65),(0,.65),'Positive-envelope nominal index','Common-point signed index')
    line(d,p['px'](0),p['py'](0),p['px'](.65),p['py'](.65),INK,.7,[4,2])
    for cls,col in zip(('1','2','3'),(C[2],C[0],C[1])):
        a=[r for r in rr if r['MemberClass']==cls];points(p,[float(r['PositiveEnvelope']) for r in a],[float(r['Signed']) for r in a],col,1.2)
    legend(d,p['ox']+38,p['oy']+3,[('Leg',C[2]),('Diagonal',C[0]),('Crossbar',C[1])],58)
    p=panel(d,3,'Memberwise upper-bound tightness',(1,1.17),(0,1),'Upper / signed nominal index','Empirical fraction',xticks=[1,1.05,1.1,1.15])
    for k,case in enumerate(sorted(set(r['CaseID'] for r in rr))):
        vals=np.sort([float(r['BoundRatio']) for r in rr if r['CaseID']==case]);points(p,vals,np.arange(1,len(vals)+1)/len(vals),C[k],0,True,SERIES_DASH[k])
    keys=[(names[case],C[k],{'dash':SERIES_DASH[k]}) for k,case in enumerate(sorted(set(r['CaseID'] for r in rr)))]
    legend(d,p['ox']+36,p['oy']+3,keys[:2],100);legend(d,p['ox']+36,p['oy']-10,keys[2:],100)
    save(d,2,'spectra_and_tower',[RES/'spectra_bins.csv',RES/'archive_member_analysis.csv',RES/'archive_summary.csv'],
         "Figure 2. Marginal spectra and nominal envelope ordering. (a) M_y spectrum, with 1,437 positive-count bins. (b) M_z spectrum, with 2,570 bins. Both panels use log_10(n + 1) for cycle count n. Moments are in MN m. (c) Underprediction, 100(J_signed - J_positive)/J_signed, in 232 of 912 related member–release rows from one tower geometry. Blue circles denote diagonals and vermillion squares crossbars. The maximum is 2.6129 %. The range-only control has no violations. The largest signed index, 0.6113, is below τ = 0.8. (d) Empirical distributions of shared-sign upper-bound-to-signed-index ratios under four release assumptions, with 228 members per curve. The archived angular grid and cycle exposure are retained.",
         'The positive envelope is not a universal upper bound; the sign-complete construction covers all archived comparisons.','P1')

def f3():
    rr=[r for r in read(LOC/'local_case_metrics.csv') if r['Role']=='primary'];norm=read(LOC/'normalization_sensitivity.csv');cmp=read(LOC/'b0_b1_comparison.csv')
    d=new('Local accuracy depends on the quantity being checked','Archived CTJ endpoints; physical forces, scaled residuals and goal errors are distinct')
    for idx,field,title,ylim,ylab in [(0,'ResidualPercentOfKsAlpha','Complement residual',(1e-4,20),'Scaled residual (%)'),(1,'WeakError_Nmm','Weak-direction action error',(1e-3,30),'Absolute action error (N mm)')]:
        p=panel(d,idx,title,(-210,210),ylim,'Prescribed rotation (μrad)',ylab,xticks=[-200,-100,0,100,200],yticks=[1e-4,1e-3,.01,.1,1,10] if idx==0 else [.001,.01,.1,1,10],ylog=True)
        for mesh in ('A24','A20MATCH'):
            for mode,col in [('B0',C[0]),('B1',C[1])]:
                ar=sorted([r for r in rr if r['Mesh']==mesh and r['Mode']==mode],key=lambda r:float(r['Amplitude_urad']))
                if ar:points(p,[float(r['Amplitude_urad']) for r in ar],[abs(float(r[field])) for r in ar],col,2,mesh=='A24',open=mesh!='A24')
        legend(d,p['ox']+36,p['oy']+3,[('B0 frozen',C[0]),('B1 corrected',C[1])],88)
    ar=sorted([r for r in norm if r['CaseID']=='CTJ_A24_B0_m200'],key=lambda r:float(r['ScaleLength_mm']))
    p=panel(d,2,'Representation-length sensitivity',(20,2000),(.07,15),'Representation length L (mm)','Ratio to value at L = 200 mm',xticks=[20,100,200,1000,2000],yticks=[.1,1,10],xlog=True,ylog=True)
    if ar:
        ref=next(r for r in ar if float(r['ScaleLength_mm'])==200)
        for field,col in [('ResidualPercentOfKsAlpha',C[1]),('ProjectedResidual_Nmm',C[2])]:points(p,[float(r['ScaleLength_mm']) for r in ar],[float(r[field])/float(ref[field]) for r in ar],col,2,True)
    legend(d,p['ox']+36,p['oy']+3,[('Euclidean norm',C[1]),('Goal projection',C[2])],100)
    p=panel(d,3,'Correction can worsen the output',(4e-5,.001),(.0005,5),'B1 / B0 residual norm','B1 / B0 absolute weak error',xticks=[1e-4,1e-3],yticks=[.001,.01,.1,1],xlog=True,ylog=True)
    line(d,p['px'](4e-5),p['py'](1),p['px'](.001),p['py'](1),INK,.7,[4,2])
    for mesh,col in [('A24',C[0]),('A20MATCH',C[1])]:
        ar=[r for r in cmp if r['Mesh']==mesh];points(p,[float(r['ResidualRatioB1ToB0']) for r in ar],[float(r['WeakAbsoluteErrorRatioB1ToB0']) for r in ar],col,2.5)
    txt(d,p['x']+80,p['py'](1)+5,'Output worsens above 1',7.5)
    legend(d,p['ox']+36,p['oy']+3,[('A24',C[0]),('A20 + assembly',C[1])],72)
    save(d,3,'local_goal_accuracy',[LOC/'local_case_metrics.csv',LOC/'normalization_sensitivity.csv',LOC/'b0_b1_comparison.csv'],
         "Figure S2. Complementary residuals and local output accuracy. (a) Residual norm normalized by the magnitude of Schur stiffness times prescribed rotation. (b) Absolute retained weak-action error relative to MIX. Panels (a) and (b) use the 20 comparisons in Fig. S1. Blue and vermillion identify B0/B1 frozen/once-corrected responses. In (a), (b) and (d), circles/squares identify A24/A20 and filled/open markers denote positive/negative rotations. Panel (d) uses neutral markers for the B1-to-B0 ratios. (c) Euclidean residual norm and consistently transformed goal projection for A24 B0 at −200 μrad versus representation length L, normalized at L = 200 mm. (d) B1-to-B0 residual-norm and absolute weak-error ratios for ten matched amplitude pairs. The dashed line marks unchanged output error. The two A20 output errors increase by factors 2.3881 and 2.7734 despite smaller residuals.",
         'Residual reduction and weak-output improvement are not interchangeable; scaling alone changes the reported residual percentage.','H2')

def f4():
    de=[r for r in read(LOC/'local_projection_decomposition.csv') if r['Role']=='primary' and r['Matrix']=='central_half'];syn=read(LOC/'synthetic_alignment.csv');comp=read(LOC/'local_component_errors.csv');mat=read(LOC/'matrix_diagnostics.csv')
    d=new('Projection, matrix defect and competing explanations','Observed endpoint identity and a separately labelled linear construction')
    p=panel(d,0,'Projected versus observed output error',(-20,20),(-20,20),'Adjoint projection (N mm)','Observed weak error (N mm)',xticks=[-20,-10,0,10,20],yticks=[-20,-10,0,10,20])
    line(d,p['px'](-20),p['py'](-20),p['px'](20),p['py'](20),INK,.7,[4,2])
    for mode,col in [('B0',C[0]),('B1',C[1])]:
        ar=[r for r in de if r['Mode']==mode];points(p,[float(r['ProjectedResidual_Nmm']) for r in ar],[float(r['ObservedWeakError_Nmm']) for r in ar],col,2)
    legend(d,p['ox']+36,p['oy']+3,[('B0',C[0]),('B1',C[1])],60)
    p=panel(d,1,'Remainder is explicitly retained',(-210,210),(-1,1),'Prescribed rotation (μrad)','Matrix-defect contribution (N mm)',xticks=[-200,-100,0,100,200])
    for mode,col in [('B0',C[0]),('B1',C[1])]:
        ar=sorted([r for r in de if r['Mesh']=='A24' and r['Mode']==mode],key=lambda r:float(r['Amplitude_urad']));points(p,[float(r['Amplitude_urad']) for r in ar],[float(r['DefectTotal_Nmm']) for r in ar],col,2,True)
    legend(d,p['ox']+36,p['oy']+3,[('B0 defect',C[0]),('B1 defect',C[1])],90)
    p=panel(d,2,'Equal norm, unequal target error',(0,180),(-300,300),'Angle to goal direction (degrees)','Action measure (N mm)',xticks=[0,45,90,135,180],yticks=[-300,-150,0,150,300])
    ar=sorted([r for r in syn if r['Mesh']=='A24'],key=lambda r:float(r['Angle_deg']))
    points(p,[float(r['Angle_deg']) for r in ar],[float(r['TargetError_Nmm']) for r in ar],C[0],2,True)
    points(p,[float(r['Angle_deg']) for r in ar],[float(r['ResidualNorm_Nmm']) for r in ar],C[1],0,True,[4,2])
    txt(d,p['x']+p['w']-4,p['y']+p['h']-12,'Synthetic fixed-chord construction',7.5,color=C[1],anchor='end')
    legend(d,p['ox']+36,p['oy']+3,[('Goal error',C[0]),('Residual norm',C[1])],85)
    p=panel(d,3,'Boundary choice changes stiffness',(-.7,1.7),(0,800),'Mesh / assembly variant','Rotational stiffness (MN mm)',xticks=[],yticks=[0,200,400,600,800])
    ar=[r for r in mat if r['Matrix']=='central_half']
    for k,r in enumerate(ar):
        for shift,key,col in [(-.18,'Clamped_Nmm',C[3]),(.18,'Schur_Nmm',C[2])]:
            x=k+shift;v=float(r[key])/1e6;left=p['px'](x-.14);d.add(Rect(left,p['y'],p['px'](x+.14)-left,p['py'](v)-p['y'],fillColor=HexColor(col),strokeColor=None))
        txt(d,p['px'](k),p['y']-13,r['Mesh'],8,anchor='middle')
    legend(d,p['ox']+36,p['oy']+3,[('Clamped',C[3]),('Schur',C[2])],82)
    save(d,4,'projection_and_mechanism',[LOC/'local_projection_decomposition.csv',LOC/'synthetic_alignment.csv',LOC/'local_component_errors.csv',LOC/'matrix_diagnostics.csv'],
         "Figure S3. Goal projection, matrix defect and boundary conditions. (a) Projected residual versus observed weak-action error for the 20 primary comparisons using the central chord. The dashed diagonal marks equality. (b) Matrix-defect contributions for 16 A24 states, with B0/B1 denoting frozen/once-corrected responses. (c) Synthetic residuals of fixed norm 100 N mm rotated through 0–180° relative to the A24 goal direction. The projection varies from +264.9020 to −264.9020 N mm at fixed chord. (d) Clamped and complementary-action-relaxed Schur rotational stiffnesses for A24 and A20MATCH, in MN mm. A20MATCH differs in mesh and assembly preload. In (a,b), blue/vermillion identify B0/B1, circles/squares identify A24/A20, and filled/open markers denote positive/negative rotations. Defect terms use matched reference endpoints (Fig. S1).",
         'Projection has a mathematical role, but reference-dependent defects and boundary changes prevent an unconditional local-to-fatigue error certificate.','H2')

def f6():
    pp=ROOT/'error_budget_analysis/03_pilot';cur=read(pp/'margin_pilot_curves.csv');s=json.loads((pp/'margin_pilot_results.json').read_text(encoding='utf-8'));su=read(RES/'archive_summary.csv');ar=read(RES/'archive_member_analysis.csv')
    cases=sorted(set(r['CaseID'] for r in cur));d=new('Conditional transfer-error budgets and representation checks','Inherited threshold 0.8; the assumed envelope-relative error is not a measured CTJ error')
    p=panel(d,0,'Upper-index response to assumed error',(0,.2),(.5,1.4),'Assumed relative coefficient error ε','Sign-complete upper index',xticks=[0,.05,.1,.15,.2],yticks=[.6,.8,1,1.2,1.4])
    for k,case in enumerate(cases):
        aa=[r for r in cur if r['CaseID']==case];points(p,[float(r['epsilon']) for r in aa],[float(r['nominal_upper_bound']) for r in aa],C[k],0,True)
    line(d,p['px'](0),p['py'](.8),p['px'](.2),p['py'](.8),INK,.7,[4,2]);txt(d,p['x']+4,p['py'](.8)+4,'Nominal threshold',7.5)
    p=panel(d,1,'Sufficient-screen error allowance',(-.7,3.7),(0,.12),'Release scheme','Conditional ε limit',xticks=[],yticks=[0,.04,.08,.12]);vals=[next(x['conditional_epsilon_limit'] for x in s['cases'] if x['CaseID']==case) for case in cases]
    bars(p,vals,[names[c] for c in cases])
    for k,v in enumerate(vals):txt(d,p['px'](k),p['py'](v)+4,f'{100*v:.4f}%',8,anchor='middle')
    p=panel(d,2,'Positive envelope changes under relabelling',(-.3,3.3),(.53,.63),'Release scheme','Maximum nominal index',xticks=[],yticks=[.54,.56,.58,.6,.62])
    oo=[next(r for r in su if r['CaseID']==case and r['Spectrum']=='original') for case in cases]
    for field,col in [('PositiveEnvelopeMax',C[1]),('RelabelledPositiveEnvelopeMax',C[3]),('SignedMax',C[0])]:points(p,range(4),[float(r[field]) for r in oo],col,2,True)
    for k,c in enumerate(cases):txt(d,p['px'](k),p['y']-13,names[c],7.5,anchor='middle')
    legend(d,p['ox']+32,p['oy']+3,[('Positive',C[1]),('Relabelled',C[3]),('Signed',C[0])],65)
    p=panel(d,3,'Spectrum transformations are different inputs',(-.2,3.2),(.3,.7),'Controlled spectrum transformation','Maximum signed nominal index',xticks=[],yticks=[.3,.4,.5,.6,.7])
    transforms=['original','paired_symmetric','zero_mean','mean_reversed']
    for k,case in enumerate(cases):points(p,range(4),[float(next(r['SignedMax'] for r in su if r['CaseID']==case and r['Spectrum']==t)) for t in transforms],C[k],2,True)
    for k,lab in enumerate(['Original','Symmetric','Zero mean','Reversed']):txt(d,p['px'](k),p['y']-13,lab,7,anchor='middle')
    legend(d,306,20,[(names[c],C[k]) for k,c in enumerate(cases)],45)
    save(d,6,'conditional_budget',[pp/'margin_pilot_curves.csv',pp/'margin_pilot_results.json',RES/'archive_summary.csv'],
         "Figure 5. Conditional transfer-error budgets and polarity transformations. (a) Shared-sign upper indices U(ε) for |â_c| ≤ C_c and |Δa_c| ≤ εC_c, giving |a_c| ≤ (1 + ε)C_c. The dashed line marks τ = 0.8. (b) Sufficient-pass limits defined by U(ε) = 0.8. (c) Maximum nominal indices before and after consistent reversal of coefficient and mean-moment signs. The signed result is invariant, whereas the positive-envelope result changes. (d) Maximum signed indices for the original, symmetrized, zero-mean and mean-reversed spectra. Colours in (a), (b) and (d) identify the four release assumptions. All panels use archived transfers and the inherited mean-sensitive kernel. Coefficient budgets are relative to the member envelopes.",
         'Conditional allowances are about 7.00–9.65%; they cannot be compared numerically with the differently normalized 8.75% local residual.','P1; H3')

def main():
    FIG.mkdir(parents=True,exist_ok=True)
    for fn in (f2,f3,f4,f6,f7,f8):fn()
    with (FIG/'figure_registry_quantitative.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(REG[0]));w.writeheader();w.writerows(REG)
    print(json.dumps({'figures':len(REG),'actual_software':'ReportLab Graphics 4.4; SVG/PDF; PDFium QA','all_vector':True},indent=2))

def f7():
    rr=[r for r in read(LOC/'local_component_errors.csv') if r['Role']=='primary']
    d=new('Physical force and moment errors at the connection port','Signed candidate-minus-reference quantities; force and moment axes keep their physical units',rows=3)
    for idx,component in enumerate(('Fx','Fy','Fz','Mx','My','Mz')):
        ar=[r for r in rr if r['Component']==component];maximum=max(abs(float(r['SignedError'])) for r in ar)*1.15
        exp=10**math.floor(math.log10(maximum));lim=math.ceil(maximum/exp)*exp
        unit=ar[0]['Unit'];p=panel(d,idx,component+' component',(-210,210),(-lim,lim),'Prescribed rotation (μrad)' if idx>=4 else '',f'Signed error ({unit})',xticks=[-200,-100,0,100,200],yticks=[-lim,-lim/2,0,lim/2,lim])
        for mesh in ('A24','A20MATCH'):
            for mode,col in [('B0',C[0]),('B1',C[1])]:
                ss=sorted([r for r in ar if r['Mesh']==mesh and r['Mode']==mode],key=lambda r:float(r['Amplitude_urad']))
                points(p,[float(r['Amplitude_urad']) for r in ss],[float(r['SignedError']) for r in ss],col,2,mesh=='A24',open=mesh!='A24')
        legend(d,p['ox']+36,p['oy']+3,[('B0 frozen',C[0]),('B1 corrected',C[1])],90)
    save(d,7,'physical_components',[LOC/'local_component_errors.csv'],
         "Figure S1. Signed physical port-action errors relative to matched MIX endpoints. (a) Axial force F_x. (b) Force F_y. (c) Force F_z. (d) Torsional moment M_x. (e) Retained weak-bending moment M_y. (f) Moment M_z. Errors are candidate minus reference, in N for forces and N mm for moments. B0 denotes frozen reconstruction and B1 one fixed-chord correction. The 20 comparisons comprise 16 A24 states at ±25, ±50, ±100 and ±200 μrad and four A20 states at ±100 μrad. Blue and vermillion identify B0 and B1. Circles and squares identify A24 and A20. Filled and open markers denote positive and negative rotations. Solid and dashed lines join A24 amplitudes of the corresponding sign. Amplitudes share parent states, and A20 changes mesh and assembly. Local M_y differs from the applied tower M_y channel. Construction sources are given in Section S7 and Table S5.",
         'Physical components expose which actions change; scaling a force by a representation length does not change the physical force.','H2','Supplementary')
    REG[-1]['Panels']=6

def f8():
    ext=ST/'07_extensions/kernel_mechanism';re=read(ext/'signed_response.csv');bd=read(ext/'fixed_point_intervals.csv');rel=read(ext/'binwise_relaxation.csv');wr=read(ext/'weighted_range.csv')
    d=new('What the fatigue functional preserves and weights','Inherited kernel at the selected point of legacy member 148')
    high=math.ceil(max(float(r['NormalizedDamage']) for r in re)*2)/2
    p=panel(d,0,'Signed branches and nonlinear response',(-1.2,1.2),(0,high),'Signed coefficient / transfer envelope C','D(a) / D(C)',xticks=[-1,0,1])
    for ch,col in [('My',C[0]),('Mz',C[1])]:
        rr=[r for r in re if r['Channel']==ch];points(p,[float(r['Multiplier']) for r in rr],[float(r['NormalizedDamage']) for r in rr],col,0,True,None if ch=='My' else [4,2])
    legend(d,p['ox']+36,p['oy']+3,[('My channel',C[0]),('Mz channel',C[1],{'dash':[4,2]})],90)
    p=panel(d,1,'Added conservatism of per-bin signs',(-.6,3.6),(0,30),'Controlled spectrum transformation','Maximum extra upper bound (%)',xticks=[],yticks=[0,10,20,30])
    transforms=['original','paired_symmetric','zero_mean','mean_reversed'];val=[max(float(r['BinwiseExtraPercent']) for r in rel if r['Spectrum']==s) for s in transforms];bars(p,val,['Original','Symmetric','Zero mean','Reversed'])
    for k,v in enumerate(val):txt(d,p['px'](k),p['py'](v)+4,f'{v:.4f}',8,anchor='middle')
    ymax=math.ceil(max(float(r['Upper']) for r in bd)*5)/5
    p=panel(d,2,'Lower and upper bounds at one fixed point',(0,.25),(0,ymax),'Assumed coefficient uncertainty ε','Fixed-point nominal index',xticks=[0,.05,.1,.15,.2,.25])
    xx=[float(r['Epsilon']) for r in bd];low=[float(r['Lower']) for r in bd];up=[float(r['Upper']) for r in bd]
    polygon=[]
    for a,b in list(zip(xx,low))+list(zip(xx,up))[::-1]:polygon.extend([p['px'](a),p['py'](b)])
    d.add(Polygon(polygon,fillColor=HexColor('#E0EEF6'),strokeColor=None))
    points(p,xx,low,C[0],0,True);points(p,xx,up,C[0],0,True);points(p,xx,[float(r['Reference']) for r in bd],C[1],0,True,[4,2])
    legend(d,p['ox']+36,p['oy']+3,[('Interval',C[0]),('Fixed reference',C[1],{'dash':[4,2]})],85)
    xmax=math.ceil(max(float(r['CorrectedRange_MPa']) for r in wr)/10)*10
    p=panel(d,3,'Cycle counts and damage weight different bins',(0,xmax),(0,1),'Corrected Mz stress range (MPa)','Cumulative fraction',yticks=[0,.25,.5,.75,1])
    for key,col in [('CumulativeCycleFraction',C[2]),('CumulativeDamageFraction',C[1])]:points(p,[float(r['CorrectedRange_MPa']) for r in wr],[float(r[key]) for r in wr],col,0,True,None if key=='CumulativeCycleFraction' else [4,2])
    knee=26.302679918953867;line(d,p['px'](knee),p['py'](0),p['px'](knee),p['py'](1),INK,.85,[4,2]);txt(d,p['px'](knee)+3,p['y']+p['h']*.48,'S–N knee',7.5)
    legend(d,p['ox']+36,p['oy']+3,[('Cycle weight',C[2]),('Damage weight',C[1],{'dash':[4,2]})],92)
    save(d,8,'kernel_dependencies',[ext/'signed_response.csv',ext/'fixed_point_intervals.csv',ext/'binwise_relaxation.csv',ext/'weighted_range.csv',ext/'results.json',ext/'protocol.json',ext/'run_kernel_mechanism.py'],
         "Figure 3. Shared coefficient dependence and fatigue weighting. (a) Signed channel responses normalized by D(C), with C the channel transfer envelope. (b) Maximum increase in the upper bound when signs vary independently across bins, relative to one shared sign, over 912 related member–release rows for each spectrum construction. (c) Nominal-index bounds for a_selected,c ± εC_c, with evaluation point and channel directions fixed. (d) Cumulative cycle and damage weights versus corrected M_z stress range. The vertical dashed line marks the S–N knee. Panels (a), (c) and (d) use the selected point of legacy member 148 and the inherited mean-sensitive kernel. The coefficient intervals in (c) are prescribed sensitivity sets.",
         'Preserving a shared sign across bins avoids an unnecessary relaxation; high cycle count and high fatigue contribution need not identify the same bins.','P1; exploratory functional mechanism','Main manuscript')

if __name__=='__main__':
    raise SystemExit('Use the supplied reproduce_figures.py entry.')


                                                                                     
from pathlib import Path
import csv,json,math,hashlib,importlib.util,sys,re
import numpy as np
from reportlab.graphics.shapes import Drawing,Rect,Line,Circle,String,Polygon,PolyLine
from reportlab.graphics import renderPDF,renderSVG
from reportlab.lib.colors import HexColor,white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
import pypdfium2 as pdfium
HERE=Path(__file__).resolve().parent
PACKAGE=HERE.parent.parent
MECH=PACKAGE/'mechanical_study'
DATA=HERE/'data'
OUT=HERE/'exports'
_overlay_spec=importlib.util.spec_from_file_location('mechanical_publication_overlay',HERE.parent/'publication_overlay.py')
_overlay=importlib.util.module_from_spec(_overlay_spec);_overlay_spec.loader.exec_module(_overlay)
_overlay.TOKEN=re.compile(r'(?<=4)E(?=I/)|(?<=4E)I(?=/)|\b(?:E_def|S_corr|log10|My|Mz|Mx|Fx|Fy|Fz|M1|M2|n|t|p|k|D|C|P|L|U|R|J|E|I|ε|ρ|τ|ψ|σ|θ|φ|ξ|λ)\b')
for n,f in [('TNR','times.ttf'),('TNR-Bold','timesbd.ttf'),('TNR-Italic','timesi.ttf')]:pdfmetrics.registerFont(TTFont(n,'C:/Windows/Fonts/'+f))
INK='#20252B';BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73';PURPLE='#CC79A7';GRID='#D9DEE3';LIGHT='#EEF0F2'
def read(p):return list(csv.DictReader(Path(p).open(encoding='utf-8-sig')))
def txt(d,x,y,s,size=9,col=INK,bold=False,anchor='start'):
    d.add(String(x,y,str(s),fontName='TNR-Bold' if bold else 'TNR',fontSize=size,fillColor=HexColor(col),textAnchor=anchor))
def line(d,x,y,xx,yy,col=INK,w=.8,dash=None):
    n=Line(x,y,xx,yy,strokeColor=HexColor(col),strokeWidth=w)
    if dash:n.strokeDashArray=dash
    d.add(n)
def arrow(d,x,y,xx,yy,col=INK,w=1):
    line(d,x,y,xx,yy,col,w);a=math.atan2(yy-y,xx-x);v=5
    d.add(Polygon([xx,yy,xx-v*math.cos(a-.45),yy-v*math.sin(a-.45),xx-v*math.cos(a+.45),yy-v*math.sin(a+.45)],fillColor=HexColor(col),strokeColor=None))
def box(d,x,y,w,h,title,lines,col=BLUE):
    d.add(Rect(x,y,w,h,rx=5,ry=5,fillColor=HexColor(LIGHT),strokeColor=HexColor(GRID),strokeWidth=.7))
    d.add(Rect(x,y+h-4,w,4,fillColor=HexColor(col),strokeColor=None))
    txt(d,x+9,y+h-20,title,10,bold=True,col=col)
    for i,t in enumerate(lines):txt(d,x+9,y+h-37-i*13,t,8.8)
def tower(d,x,y,w,h):
    ns=read(MECH/'inputs/nodes.csv');es=read(MECH/'inputs/members.csv')
    coords={int(r['NodeID']):np.array([float(r['X_mm'])+.36*float(r['Y_mm']),float(r['Z_mm'])]) for r in ns}
    arr=np.array(list(coords.values()));lo=arr.min(0);span=arr.max(0)-lo
    def xy(v):return x+(v[0]-lo[0])/span[0]*w,y+(v[1]-lo[1])/span[1]*h
    for r in es:
        a=xy(coords[int(r['NodeI'])]);b=xy(coords[int(r['NodeJ'])]);col=ORANGE if int(r['MemberClass'])==3 and float(r['IZ_mm'])<max(float(t['Z_mm']) for t in ns)-1 else '#7C8C96'
        line(d,*a,*b,col,.6 if col==ORANGE else .4)
    for k in [1,2,3,4]:
        a,b=xy(coords[k]);d.add(Polygon([a,b,a-3,b-5,a+3,b-5],fillColor=HexColor(INK),strokeColor=None))
    return coords
def export(d,n,caption):
    p=OUT/('Figure_'+str(n));p.mkdir(exist_ok=True)
    pdf=p/('Figure_'+str(n)+'.pdf');svg=p/('Figure_'+str(n)+'.svg')
    overlay_changes=_overlay.apply(d,str(n))
    renderPDF.drawToFile(d,str(pdf));renderSVG.drawToFile(d,str(svg))
    s=svg.read_text(encoding='utf-8').replace('font-family: TNR-Bold','font-family: Times New Roman; font-weight: bold').replace('font-family: TNR-Italic','font-family: Times New Roman; font-style: italic').replace('font-family: TNR','font-family: Times New Roman')
    s=_overlay.normalize_svg_fonts(s)
    svg.write_text(s,encoding='utf-8');(p/'caption.txt').write_text(caption,encoding='utf-8')
    (p/'layout_parameters.json').write_text(json.dumps(overlay_changes,indent=2),encoding='utf-8')
    doc=pdfium.PdfDocument(str(pdf));doc[0].render(scale=2).to_pil().save(p/'preview.png');doc.close()
    (p/'source_record.json').write_text(json.dumps({'source':Path(__file__).name,'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'canvas_points':[d.width,d.height],'images_in_svg':s.count('<image'),'scope':'vector diagrams and measured numerical output; preview PNG is compatibility/QA only'},indent=2),encoding='utf-8')
def workflow():
                                                                                  
    import shutil
    source = Path(__file__).resolve().parents[1]/'methodology_figure_source'
    destination = OUT/'Figure_1'
    destination.mkdir(parents=True, exist_ok=True)
    for extension in ('svg','pdf'):
        shutil.copy2(source/('Figure_1_Methodology.'+extension),destination/('Figure_1.'+extension))
    return

def envelope_effect():
    src=PACKAGE/'figure_sources/plot_sources/publication_figures/07_code/figure_native/make_figures.py'
    spec=importlib.util.spec_from_file_location('native_helpers',src);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    data=PACKAGE/'figure_sources/Main/Figure_2/data_and_source'
    m.read=lambda p:read(data/Path(p).name)
    saved={};m.save=lambda d,*a,**kw:saved.update(d=d)
                                                                      
    m.f2();d=saved['d']
    keep=[]
    for obj in d.contents:
                                                                            
        if hasattr(obj,'getBounds'):
            b=obj.getBounds()
            if b and b[0]<265 and b[2]<267 and b[1]<190:continue
        keep.append(obj)
    d.contents=keep
    rr=[r for r in read(data/'archive_member_analysis.csv') if r['Spectrum']=='original']
    affected=[r for r in rr if float(r['Signed'])>float(r['PositiveEnvelope'])+1e-12]
    p=m.panel(d,2,'Magnitude of positive-envelope underprediction',(0,.65),(0,3.0),'Signed nominal index','Underprediction (%)',yticks=[0,1,2,3])
    for cls,col in zip(('1','2','3'),(GREEN,BLUE,ORANGE)):
        ar=[r for r in affected if r['MemberClass']==cls]
        m.points(p,[float(r['Signed']) for r in ar],[100*(float(r['Signed'])-float(r['PositiveEnvelope']))/float(r['Signed']) for r in ar],col,1.8,marker={'1':'triangle','2':'circle','3':'square'}[cls])
    m.txt(d,p['x']+30,p['y']+42,'232 affected / 912 related rows',8)
    m.txt(d,p['x']+30,p['y']+30,'Range-only violations: 0',8)
    m.txt(d,p['ox']+35,p['oy']+3,'Max J = 0.6113 < 0.8; no original false pass',7.7)
    errors=np.array([100*(float(r['Signed'])-float(r['PositiveEnvelope']))/float(r['Signed']) for r in affected])
    metrics={'affected':len(affected),'rows':len(rr),'maximum_relative_underprediction_percent':float(errors.max()),'median_relative_underprediction_percent':float(np.median(errors)),'p95_relative_underprediction_percent':float(np.percentile(errors,95)),'maximum_signed_index':max(float(r['Signed']) for r in rr),'original_false_passes_at_0_8':sum(float(r['Signed'])>.8 and float(r['PositiveEnvelope'])<=.8 for r in rr)}
    (OUT/'envelope_effect_statistics.json').write_text(json.dumps(metrics,indent=2),encoding='utf-8')
    export(d,2,"Figure 2. Marginal spectra and nominal envelope ordering. (a) M_y spectrum, with 1,437 positive-count bins. (b) M_z spectrum, with 2,570 bins. Both panels use log_10(n + 1) for cycle count n. Moments are in MN m. (c) Underprediction, 100(J_signed - J_positive)/J_signed, in 232 of 912 related member–release rows from one tower geometry. Blue circles denote diagonals and vermillion squares crossbars. The maximum is 2.6129 %. The range-only control has no violations. The largest signed index, 0.6113, is below τ = 0.8. (d) Empirical distributions of shared-sign upper-bound-to-signed-index ratios under four release assumptions, with 228 members per curve. The archived angular grid and cycle exposure are retained.")
def mechanical_results():
    src=PACKAGE/'figure_sources/plot_sources/publication_figures/07_code/figure_native/make_figures.py'
    spec=importlib.util.spec_from_file_location('mech_helpers',src);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    single_data=read(DATA/'single_parameter_curves.csv');family_data=read(DATA/'family_parameter_curves.csv')
    bounds=read(DATA/'family_parameter_enclosures.csv');summary=read(DATA/'family_formal_summary.csv')
    diag=DATA;path=read(diag/'shared_parameter_coefficient_path.csv');boxes=read(diag/'shared_parameter_coefficient_boxes.csv')
    d=m.new('Mechanical dependence, enclosure width and the decision margin','Source D17 geometry; prescribed spring parameter ξ from 0.1 to 10',rows=3)
    p=m.panel(d,0,'Single connection versus all 56 CTJs',(.1,10),(.592,.600),'Dimensionless stiffness ξ','Range-only index, load multiplier 1',xticks=[.1,1,10],yticks=[.592,.594,.596,.598,.600],xlog=True)
    for rr,col,label in [(single_data,BLUE,'One fixed CTJ'),(family_data,ORANGE,'All 56 CTJs')]:
        ar=[r for r in rr if r['Kernel']=='range_only' and float(r['LoadMultiplier'])==1]
        m.points(p,[float(r['Theta']) for r in ar],[float(r['J']) for r in ar],col,1.8,True,dash=[4,2] if col==ORANGE else None,marker='square' if col==ORANGE else 'circle')
    m.legend(d,p['ox']+36,p['oy']+3,[('One fixed CTJ',BLUE,{'marker':'circle'}),('All 56 CTJs',ORANGE,{'marker':'square','dash':[4,2]})],95)
    p=m.panel(d,1,'A shared parameter defines a coupled path',(1.220,1.243),(3.433,3.487),'My coefficient (scaled)','Mz coefficient (scaled)',xticks=[1.22,1.23,1.24],yticks=[3.44,3.46,3.48])
    for n,col in [(1,'#8A949E'),(16,BLUE)]:
        for r in boxes:
            if int(r['Segments'])!=n:continue
            x1,x2=float(r['CoefficientMyLower'])*1e10,float(r['CoefficientMyUpper'])*1e10;y1,y2=float(r['CoefficientMzLower'])*1e9,float(r['CoefficientMzUpper'])*1e9
            obj=Rect(p['px'](x1),p['py'](y1),p['px'](x2)-p['px'](x1),p['py'](y2)-p['py'](y1),fillColor=None,strokeColor=HexColor(col),strokeWidth=1.0);obj.__dict__['_publication_role']='interval_boundary';d.add(obj)
    m.points(p,[float(r['CoefficientMy_MPa_per_Nmm'])*1e10 for r in path],[float(r['CoefficientMz_MPa_per_Nmm'])*1e9 for r in path],ORANGE,1.8,True,dash=[4,2],open=True,every=4)
    txt(d,p['ox']+36,p['oy']+3,'My × 10¹⁰, Mz × 10⁹ (MPa/(N mm))',7.4)
    p=m.panel(d,2,'Outer and attained range endpoints',(1,64),(.576,.616),'Common-parameter subintervals','Range-only index, load multiplier 1',xticks=[1,4,16,64],yticks=[.58,.59,.60,.61],xlog=True)
    ar=[r for r in bounds if r['Kernel']=='range_only' and float(r['LoadMultiplier'])==1]
    xx=[int(r['Segments']) for r in ar]
    for key,col,dash in [('OuterLower',BLUE,None),('OuterUpper',ORANGE,None),('AttainedMinUpper',BLUE,[4,2]),('AttainedMaxLower',ORANGE,[4,2])]:m.points(p,xx,[float(r[key]) for r in ar],col,1.8 if dash is None else 0,True,dash,marker='circle' if col==BLUE else 'square')
    txt(d,p['ox']+36,p['oy']+3,'Solid outer bounds, dashed attained inner values',7.3)
    p=m.panel(d,3,'Remaining upper-endpoint uncertainty',(1,64),(.01,3.0),'Common-parameter subintervals','Gap / attained maximum (%)',xticks=[1,4,16,64],yticks=[.01,.1,1,3],xlog=True,ylog=True)
    for kern,col in [('range_only',BLUE),('inherited_mean',ORANGE)]:
        ar=[r for r in bounds if r['Kernel']==kern and float(r['LoadMultiplier'])==1]
        m.points(p,[int(r['Segments']) for r in ar],[100*float(r['MaxEndpointGap'])/float(r['AttainedMaxLower']) for r in ar],col,1.8,True,[4,2] if kern=='inherited_mean' else None,open=kern=='inherited_mean',marker='square' if kern=='inherited_mean' else 'circle')
    line(d,p['px'](1),p['py'](.1),p['px'](64),p['py'](.1),INK,.8,[3,2]);txt(d,p['x']+4,p['py'](.1)+5,'0.1% stopping tolerance',7.3)
    m.legend(d,p['ox']+36,p['oy']+3,[('Range only',BLUE,{'marker':'circle'}),('Mean sensitive',ORANGE,{'marker':'square','dash':[4,2],'open':True})],90)
                                                                                                            
    txt(d,15,182,'e',10,bold=True);txt(d,29,182,'All-parameter decisions retain the original threshold margin',9,bold=True)
    x0=115;y0=53;ww=365;hh=111
    def px(v):return x0+(v-.15)/1.2*ww
    for val in [.2,.4,.6,.8,1.,1.2]:
        line(d,px(val),y0,px(val),y0+hh,GRID,.5);txt(d,px(val),y0-13,f'{val:g}',8,anchor='middle')
    line(d,px(.8),y0,px(.8),y0+hh,INK,1,[3,2]);txt(d,px(.8)+5,y0+hh+2,'τ = 0.8',8)
    for i,r in enumerate(summary):
        yy=y0+hh-8-i*18;k=r['Kernel'];load=float(r['LoadMultiplier']);col=BLUE if k=='range_only' else ORANGE
        full=next(x for x in bounds if x['Kernel']==k and float(x['LoadMultiplier'])==load and int(x['Segments'])==1)
        d.add(Rect(px(float(full['OuterLower'])),yy-1.8,px(float(full['OuterUpper']))-px(float(full['OuterLower'])),3.6,fillColor=HexColor('#D9DEE3'),strokeColor=None))
        line(d,px(float(r['OuterLower'])),yy,px(float(r['OuterUpper'])),yy,col,1.10)
        for fld in ['AttainedMinUpper','AttainedMaxLower']:d.add(Circle(px(float(r[fld])),yy,1.8,fillColor=white,strokeColor=HexColor(col),strokeWidth=.6))
        txt(d,105,yy-3,('Range' if k=='range_only' else 'Mean')+f', λ = {load:g}',8,anchor='end')
        txt(d,px(float(r['OuterUpper']))+6,yy-2,'all pass' if r['Decision']=='all_pass' else 'all fail',7.3,col=col)
    txt(d,300,22,'Nominal target interval: grey, 1 box; colour, 64 boxes; open markers, inner values',7.8,anchor='middle')
    export(d,6,"Figure 6. Mechanical dependence and nominal-index enclosures over ξ ∈ [0.1, 10]. (a) Range-only maxima for the preselected Element 5 connection and the exploratory 56-connection family at 17 logarithmic stiffness values. (b) Coupled coefficient path at Element 147, end 2, circumference 330° and M_y direction 120°, enclosed by one box (grey) and 16 subinterval boxes (blue). Coefficients are in MPa/(N mm), scaled as labelled. (c) Range-only outer bounds (solid) and attained inner extrema (dashed) at unit load. (d) Relative upper-endpoint gaps for range-only and inherited mean-sensitive kernels. The dashed horizontal line marks 0.1 %. (e) Outer intervals for one box (grey) and 64 boxes (coloured), with attained inner endpoints (open circles), for both kernels at load multipliers 0.8, 1 and 1.2. The vertical line marks τ = 0.8. Full point/direction grids are used throughout.")
def decision_resolution():
    from types import SimpleNamespace
    spec=importlib.util.spec_from_file_location('near_threshold_figure',HERE/'near_threshold_figure.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    module.build(SimpleNamespace(**globals()))

if __name__=='__main__':
    OUT.mkdir(parents=True,exist_ok=True)
    workflow();envelope_effect();mechanical_results();decision_resolution()

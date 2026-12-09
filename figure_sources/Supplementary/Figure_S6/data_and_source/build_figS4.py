from pathlib import Path
import csv, hashlib, json, math, platform, shutil
import numpy as np
from reportlab.graphics.shapes import Drawing, Line, Circle, String, Polygon, PolyLine
from reportlab.graphics import renderPDF, renderSVG
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor, white
from pypdf import PdfReader
from pypdf.generic import ContentStream
import pypdfium2 as pdfium

OUT=Path(__file__).resolve().parent
ROOT=next(p for p in OUT.parents if (p/'scientific_sources').is_dir())
SRC=ROOT/'scientific_sources/03_code_trace'
WIDTH=180*72/25.4;HEIGHT=403
INK='#20252B';GRID='#D9DEE3';BLUE='#0072B2';ORANGE='#D55E00';GREEN='#009E73';MAGENTA='#CC79A7'
COLORS=[BLUE,ORANGE,GREEN,MAGENTA]
CASES=['D17_section_legacy','D17_section_plate_all_conditional','D17_section_plate_to_leg','D17_section_rigid']
LABELS=['Legacy','Plate all','Plate leg','Rigid']
pdfmetrics.registerFont(TTFont('TNR',r'C:\Windows\Fonts\times.ttf'))
pdfmetrics.registerFont(TTFont('TNR-Bold',r'C:\Windows\Fonts\timesbd.ttf'))
TEXT=[]

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def writecsv(p,rows):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def txt(d,x,y,s,size=8,color=INK,anchor='start',bold=False):
    font='TNR-Bold' if bold else 'TNR'
    d.add(String(x,y,str(s),fontName=font,fontSize=size,fillColor=HexColor(color),textAnchor=anchor))
    w=pdfmetrics.stringWidth(str(s),font,size);left=x if anchor=='start' else x-w if anchor=='end' else x-w/2
    TEXT.append(dict(text=str(s),x=left,y=y,width=w,font_size=size))
def line(d,x1,y1,x2,y2,col=GRID,width=.5,dash=None):
    o=Line(x1,y1,x2,y2,strokeColor=HexColor(col),strokeWidth=width)
    if dash:o.strokeDashArray=dash
    d.add(o)
def panel(d,idx,title,xlim,ylim,xlabel,ylabel,xticks,yticks):
    ox=15+(idx%2)*252;oy=HEIGHT-206-(idx//2)*180;x=ox+35;y=oy+45;w=193;h=98
    txt(d,ox,oy+159,chr(97+idx),10,bold=True);txt(d,ox+14,oy+159,title,9,bold=True)
    px=lambda v:x+(v-xlim[0])/(xlim[1]-xlim[0])*w
    py=lambda v:y+(v-ylim[0])/(ylim[1]-ylim[0])*h
    for t in yticks:line(d,x,py(t),x+w,py(t));txt(d,x-5,py(t)-2.5,f'{t:g}',7.5,anchor='end')
    for t in xticks:line(d,px(t),y,px(t),y-3,INK);txt(d,px(t),y-13,f'{t:g}',7.5,anchor='middle')
    line(d,x,y,x+w,y,INK,.7);line(d,x,y,x,y+h,INK,.7)
    txt(d,x+w/2,y-28,xlabel,8,anchor='middle');txt(d,x,y+h+5,ylabel,8)
    return dict(d=d,ox=ox,oy=oy,x=x,y=y,w=w,h=h,px=px,py=py,xlim=xlim,ylim=ylim)
def dots(p,xs,ys,col,r=1.5,connect=False,dash=None,marker='circle'):
    pairs=list(zip(xs,ys));assert all(p['xlim'][0]-1e-9<=x<=p['xlim'][1]+1e-9 and p['ylim'][0]-1e-9<=y<=p['ylim'][1]+1e-9 for x,y in pairs)
    if connect and len(pairs)>1:
        z=PolyLine([v for x,y in pairs for v in (p['px'](x),p['py'](y))],strokeColor=HexColor(col),strokeWidth=1.1,fillColor=None)
        if dash:z.strokeDashArray=dash
        z.__dict__['_publication_role']='data';p['d'].add(z)
    if r:
        for a,b in pairs:
            x,y=p['px'](a),p['py'](b)
            if marker=='diamond':o=Polygon([x,y+r,x+r,y,x,y-r,x-r,y],fillColor=white,strokeColor=HexColor(col),strokeWidth=.6)
            elif marker=='square':o=Polygon([x-r,y-r,x+r,y-r,x+r,y+r,x-r,y+r],fillColor=HexColor(col),strokeColor=HexColor(col),strokeWidth=.6)
            elif marker=='triangle':o=Polygon([x,y+1.2*r,x-r*1.1,y-r,x+r*1.1,y-r],fillColor=HexColor(col),strokeColor=HexColor(col),strokeWidth=.6)
            else:o=Circle(x,y,r,fillColor=HexColor(col),strokeColor=HexColor(col),strokeWidth=.6)
            o.__dict__['_publication_role']='marker';p['d'].add(o)
def legend(d,x,y,items,spacing=88,columns=None,markers=False,connect=True):
    for i,item in enumerate(items):
        label,col,dash=item[:3];shape=item[3] if len(item)>3 else ('diamond' if dash else 'circle')
        xx=x+(i if columns is None else i%columns)*spacing;yy=y-(0 if columns is None else i//columns)*14
        if connect:line(d,xx,yy+2,xx+16,yy+2,col,1.1,dash)
        if markers:
            fake=dict(d=d,px=lambda v:v,py=lambda v:v,xlim=(-1e4,1e4),ylim=(-1e4,1e4))
            dots(fake,[xx+8],[yy+2],col,1.8,marker=shape)
        txt(d,xx+21,yy,label,8)

def main():
    dest=OUT/'data';dest.mkdir(exist_ok=True)
    for name in ['yield_semantics_sensitivity.csv','case_summary.csv']:shutil.copyfile(SRC/name,dest/name)
    rr=read(dest/'yield_semantics_sensitivity.csv');ss=read(dest/'case_summary.csv')
    assert len(rr)==912 and len({(r['CaseID'],r['ElementID']) for r in rr})==912
    sdict={r['CaseID']:r for r in ss};derived=[];checks=[]
    for r in rr:
        base=float(r['InheritedSamePoint']);fy=float(r['YieldScenarioSamePoint']);fu=float(r['Tensile470SamePoint'])
        positive=float(r['InheritedPositiveEnvelope']);positive470=float(r['Tensile470PositiveEnvelope'])
        assert base>0 and all(math.isfinite(x) for x in [base,fy,fu,positive,positive470])
        derived.append({'CaseID':r['CaseID'],'ElementID':int(r['ElementID']),'Thickness_mm':float(r['Thickness_mm']),
          'InheritedSamePoint':base,'FyReduction_pct':100*(1-fy/base),'Tensile470Reduction_pct':100*(1-fu/base),
          'Gap345_pct':100*(positive/base-1),'Gap470_pct':100*(positive470/fu-1),
          'Below345':positive+1e-12<base,'Below470':positive470+1e-12<fu})
    aggregates=[]
    for case,label in zip(CASES,LABELS):
        r=[x for x in rr if x['CaseID']==case];a=[x for x in derived if x['CaseID']==case];s=sdict[case]
        maxima=[max(float(x[k]) for x in r) for k in ['InheritedSamePoint','YieldScenarioSamePoint','Tensile470SamePoint']]
        for key,val in zip(['InheritedMax','YieldScenarioMax','Tensile470Max'],maxima):
            err=abs(val-float(s[key]));checks.append({'check':case+' '+key,'absolute_error':err,'passed':err<1e-12})
        for key,val in [('InheritedPositiveEnvelopeBelowSigned',sum(x['Below345'] for x in a)),('Tensile470PositiveEnvelopeBelowSigned',sum(x['Below470'] for x in a))]:
            checks.append({'check':case+' '+key,'absolute_error':abs(val-int(s[key])),'passed':val==int(s[key])})
        aggregates.append({'CaseID':case,'Label':label,'BaselineMax':maxima[0], 'FyMaxReduction_pct':100*(1-maxima[1]/maxima[0]),
          'Tensile470MaxReduction_pct':100*(1-maxima[2]/maxima[0]),'Below345':sum(x['Below345'] for x in a),'Below470':sum(x['Below470'] for x in a),
          'CounterexampleIdentityChanges':sum(x['Below345']!=x['Below470'] for x in a),
          'PointThresholdChanges':sum((float(x['InheritedSamePoint'])<=.8)!=(float(x['Tensile470SamePoint'])<=.8) for x in r)})
    assert all(x['passed'] for x in checks)
    assert sum(x['Below345'] for x in derived)==sum(x['Below470'] for x in derived)==232
    assert sum(x['Below345']!=x['Below470'] for x in derived)==0
    writecsv(dest/'plotted_member_data.csv',derived);writecsv(dest/'plotted_case_summary.csv',aggregates)
    d=Drawing(WIDTH,HEIGHT)
    txt(d,14,383,'Strength-scale scenarios at fixed archived points',12,bold=True)
    txt(d,14,369,'345 MPa reference; thickness-dependent yield and 470 MPa tensile-strength scenarios',8,color='#556B7B')
    p=panel(d,0,'Small changes in the sampled maximum',(-.45,3.45),(0,1),'Release model','Reduction in maximum index (%)',[],[0,.25,.5,.75,1])
    line(d,p['x'],p['py'](0),p['x']+p['w'],p['py'](0),INK,.7)
    for i,a in enumerate(aggregates):
        dots(p,[i-.06],[a['FyMaxReduction_pct']],BLUE,1.8,marker='diamond')
        dots(p,[i+.06],[a['Tensile470MaxReduction_pct']],ORANGE,1.8)
        txt(d,p['px'](i),p['y']-13,a['Label'],7.5,anchor='middle')
    legend(d,p['ox']+30,p['oy']+3,[('Fy(t)',BLUE,[4,2]),('470 MPa',ORANGE,None)],99,markers=True,connect=False)
    p=panel(d,1,'Pointwise sensitivity is heterogeneous',(0,13.2),(0,1.02),'Reduction from the 345 MPa index (%)','Empirical fraction of 912 rows',[0,3,6,9,12],[0,.25,.5,.75,1])
    for key,col,dash in [('FyReduction_pct',BLUE,[4,2]),('Tensile470Reduction_pct',ORANGE,None)]:
        vals,counts=np.unique([r[key] for r in derived],return_counts=True)

        xx=[0.];yy=[0.];cumulative=0
        for val,count in zip(vals,counts):
            xx.extend([float(val),float(val)]);yy.extend([cumulative/912,(cumulative+int(count))/912]);cumulative+=int(count)
        xx.append(13.2);yy.append(1.)
        dots(p,xx,yy,col,0,True,dash)
    legend(d,p['ox']+30,p['oy']+3,[('Fy(t)',BLUE,[4,2]),('470 MPa',ORANGE,None)],99)
    p=panel(d,2,'Local changes exceed maximum changes',(0,.65),(0,14),'Inherited same-point nominal index','Pointwise reduction at 470 MPa (%)',[0,.15,.3,.45,.6],[0,3,6,9,12])
    for case,col,shape in zip(CASES,COLORS,['circle','square','triangle','diamond']):
        ar=[r for r in derived if r['CaseID']==case];dots(p,[r['InheritedSamePoint'] for r in ar],[r['Tensile470Reduction_pct'] for r in ar],col,1.8,marker=shape)
    txt(d,p['x']+6,p['py'](13.1),'Largest local reduction: 12.89%',7.5)
    legend(d,p['ox']+21,p['oy']+3,[(s,c,None,m) for s,c,m in zip(LABELS,COLORS,['circle','square','triangle','diamond'])],104,columns=2,markers=True,connect=False)
    p=panel(d,3,'The same 232 ordering violations persist',(-3,16),(-3,16),'Envelope gap at 345 MPa (%)','Envelope gap at 470 MPa (%)',[-3,0,5,10,15],[-3,0,5,10,15])
    line(d,p['px'](-3),p['py'](-3),p['px'](16),p['py'](16),INK,.6,[3,2])
    line(d,p['px'](0),p['py'](-3),p['px'](0),p['py'](16),INK,.55)
    line(d,p['px'](-3),p['py'](0),p['px'](16),p['py'](0),INK,.55)
    for flag,col in [(False,BLUE),(True,ORANGE)]:
        ar=[r for r in derived if r['Below345']==flag];dots(p,[r['Gap345_pct'] for r in ar],[r['Gap470_pct'] for r in ar],col,1.8,marker='square' if flag else 'circle')
    txt(d,p['x']+6,p['py'](13.9),'Gap = 100 (positive envelope / signed − 1)',7)
    legend(d,p['ox']+20,p['oy']+3,[('Envelope ≥ signed',BLUE,None,'circle'),('Envelope < signed',ORANGE,None,'square')],112,markers=True,connect=False)
    name='FigS4_strength_semantics';renderPDF.drawToFile(d,str(OUT/(name+'.pdf')));renderSVG.drawToFile(d,str(OUT/(name+'.svg')))
    svg=(OUT/(name+'.svg')).read_text(encoding='utf8').replace('font-family: TNR-Bold','font-family: Times New Roman; font-weight: bold').replace('font-family: TNR','font-family: Times New Roman')
    import re
    svg=re.sub(r'<svg width="[^"]+" height="[^"]+"',f'<svg width="180mm" height="{HEIGHT*25.4/72:.9g}mm"',svg,count=1)
    (OUT/(name+'.svg')).write_text(svg,encoding='utf8')
    doc=pdfium.PdfDocument(str(OUT/(name+'.pdf')));im=doc[0].render(scale=3).to_pil();im.save(OUT/(name+'_QA.png'));doc.close()
    pdf=PdfReader(OUT/(name+'.pdf'));page=pdf.pages[0]
    images=len(list(page.images));assert images==0 and '<image' not in svg

    current=None;used=set()
    for operands,operator in ContentStream(page.get_contents(),pdf).operations:
        if operator==b'Tf':current=str(operands[0])
        elif operator in [b'Tj',b'TJ',b"'",b'"'] and current:used.add(current)
    font_checks=[]
    for key in sorted(used):
        f=page['/Resources']['/Font'][key].get_object();desc=f.get('/FontDescriptor').get_object()
        embedded=any(k in desc for k in ['/FontFile','/FontFile2','/FontFile3'])
        font_checks.append({'resource':key,'base_font':str(f['/BaseFont']),'embedded':embedded})
    assert len(font_checks)==2 and all(f['embedded'] and 'TimesNewRoman' in f['base_font'] for f in font_checks)
    text_overflows=[r for r in TEXT if r['x']<-.5 or r['x']+r['width']>WIDTH+.5 or r['y']<0 or r['y']>HEIGHT]
                                                                                            
    assert not text_overflows,text_overflows
    maxpoint=max(derived,key=lambda r:r['Tensile470Reduction_pct'])
    result={'figure':'Fig. S4','stable_id':'strength_sensitivity','date':'2026-10-13','runtime':{'python':platform.python_version(),'numpy':np.__version__},'width_mm':float(page.mediabox.width)*25.4/72,
      'height_mm':float(page.mediabox.height)*25.4/72,'PDF_images':images,'SVG_images':svg.count('<image'),'SVG_text_nodes':svg.count('<text'),
      'minimum_font_pt':min(r['font_size'] for r in TEXT),'text_page_overflows':text_overflows,'data_rows':len(rr),'case_summary_checks':checks,'actual_used_fonts':font_checks,
      'same_counterexample_identities':True,'counterexamples':232,'threshold_changes_0_8':sum(r['PointThresholdChanges'] for r in aggregates),'largest_original_index':max(r['BaselineMax'] for r in aggregates),
      'maximum_point_reduction_pct':maxpoint['Tensile470Reduction_pct'],'maximum_point':{'CaseID':maxpoint['CaseID'],'ElementID':maxpoint['ElementID']},
      'Fy_median_reduction_pct':float(np.median([r['FyReduction_pct'] for r in derived])),'Tensile470_median_reduction_pct':float(np.median([r['Tensile470Reduction_pct'] for r in derived])),
      'bounds_scope':'fixed prior points and load directions; no new spatial/directional search; formal core retains 345 MPa',
      'statistical_scope':'912 correlated model rows, not independent specimens; ECDFs are descriptive',
      'source_bindings':[{'path':str((SRC/x).relative_to(ROOT)).replace('\\','/'),'sha256':sha(SRC/x),'copied_sha256':sha(dest/x)} for x in ['yield_semantics_sensitivity.csv','case_summary.csv']],
      'plot_source_sha256':sha(Path(__file__)),'PDF_sha256':sha(OUT/(name+'.pdf')),'SVG_sha256':sha(OUT/(name+'.svg'))}
    (OUT/'QA_and_provenance.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf8')
    print(json.dumps({k:result[k] for k in ['figure','data_rows','counterexamples','same_counterexample_identities','maximum_point_reduction_pct','width_mm','PDF_images','SVG_images']},ensure_ascii=False))
if __name__=='__main__':main()

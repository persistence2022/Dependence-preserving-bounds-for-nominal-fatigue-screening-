                                                                                 
import re
from reportlab.graphics.shapes import String,Group,Line,Circle,PolyLine,Rect,Polygon
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics

PRINT_SCALE=180.0/163.0
INK='#20252B'
REFERENCE='#30343B'
GRID='#D9DEE3'

def style_objects(objects,labels):
                                                                               
    counts={}
    palette={'#0072b2','#d55e00','#009e73','#cc79a7','#e69f00','#56b4e9','#00224e','#35456c','#666970','#948e77','#c8b866'}
    def hx(c):return '#'+c.hexval().lower()[2:] if c else None
    def walk(o):
        if isinstance(o,Group):
            for q in o.contents:walk(q)
            return
        role=o.__dict__.get('_publication_role','')
        for attr in ['strokeColor','fillColor']:
            if hasattr(o,attr):
                c=hx(getattr(o,attr))
                change={'#203446':INK,'#d7e1e8':GRID,'#f5f8fb':'#EEF0F2'}.get(c)
                if change:setattr(o,attr,HexColor(change))
        col=hx(getattr(o,'strokeColor',None));w=getattr(o,'strokeWidth',None)
        if isinstance(o,Line):
            isaxis=any((abs(o.x1-(p.x+35))<.3 and abs(o.x2-(p.x+35))<.3 and abs(o.y1-(p.y-114))<.3) or (abs(o.y1-(p.y-114))<.3 and abs(o.y2-(p.y-114))<.3 and abs(o.x1-(p.x+35))<.3) for p in labels)
            if col=='#d9dee3':role='grid';w=.30
            elif role=='error_bar':w=.80
            elif role in ('data','legend'):w=1.10
            elif col in palette:w=1.10;role=role or 'data'
            elif col in ('#20252b','#30343b'):
                if isaxis:w=.65;role='axes'
                elif getattr(o,'strokeDashArray',None):w=.85;role='reference'
                elif max(abs(o.x2-o.x1),abs(o.y2-o.y1))<=6:w=.65;role='tick_or_cap'
                else:w=.8;role='error_or_reference'
            elif col=='#8a949e':w=1.0;role='interval_boundary'
        elif isinstance(o,PolyLine) and col:
            w=1.0 if role=='interval_boundary' or (w is not None and abs(w-1)<1e-8 and col in ['#8a949e','#0072b2','#d55e00']) else 1.10
            role=role or 'data'
        elif isinstance(o,Circle) and col:
            if role!='density':
                o.r*=PRINT_SCALE;w=.6;role='marker'
        elif isinstance(o,Rect) and col:
            if role=='marker':
                cx=o.x+o.width/2;cy=o.y+o.height/2;o.width*=PRINT_SCALE;o.height*=PRINT_SCALE;o.x=cx-o.width/2;o.y=cy-o.height/2;w=.6
            elif role=='interval_boundary' or o.fillColor is None:w=1.0;role='interval_boundary'
            elif col=='#ffffff':w=.5;role='cell_separator'
        elif isinstance(o,Polygon) and role=='marker':
            xx=o.points[::2];yy=o.points[1::2];cx=(min(xx)+max(xx))/2;cy=(min(yy)+max(yy))/2
            o.points=[v for x,y in zip(xx,yy) for v in [cx+(x-cx)*PRINT_SCALE,cy+(y-cy)*PRINT_SCALE]];w=.6
        if col and w is not None:o.strokeWidth=w*PRINT_SCALE
        dash=getattr(o,'strokeDashArray',None)
        if dash:
            if len(dash)==2:
                dash=[1,1.8] if list(dash)==[2,2] or list(dash)==[1,1.8] else [4,2]
            o.strokeDashArray=[float(v)*PRINT_SCALE for v in dash]
        if role:counts[role]=counts.get(role,0)+1
    for o in objects:walk(o)
    return counts

def vertical_axis_labels(objects,labels):
                                                                               
    records=[];result=[]
    for obj in objects:
        ss=strings(obj)
        hit=next((lab for lab in labels if ss and abs(max(s.y for s in ss)-(lab.y-11))<.25 and abs(min(s.x for s in ss)-(lab.x+35))<.25),None)
        if hit is None:result.append(obj);continue
        baseline=max(s.y for s in ss);chars=[]
        for s in ss:
            for c in s.text:
                chars.append((c,s.fontName,s.fontSize,s.y-baseline,s.fillColor,pdfmetrics.stringWidth(c,s.fontName,s.fontSize)))
                                                                            
        lines=[];remaining=chars
        preferred={'Matrix-defect contribution (N mm)':'Matrix-defect contribution','Pointwise reduction at 470 MPa (%)':'Pointwise reduction at'}
        phrase=''.join(c[0] for c in chars)
        if phrase in preferred:
            cut=len(preferred[phrase]);lines=[chars[:cut],chars[cut+1:]];remaining=[]
        while remaining:
            width=sum(c[5] for c in remaining)
            if width<=108:lines.append(remaining);break
            total=0;breaks=[]
            for i,c in enumerate(remaining):
                total+=c[5]
                prefix=''.join(v[0] for v in remaining[:i])
                                                                 
                if c[0]==' ' and total<=108 and prefix.count('(')==prefix.count(')'):breaks.append(i)
            if not breaks:lines.append(remaining);break
            cut=breaks[-1];lines.append(remaining[:cut]);remaining=remaining[cut+1:]
                                                                              
        gx=hit.x+(1 if len(lines)==1 else -5);gy=hit.y-65
        g=Group();g.transform=(0,1,-1,0,gx,gy)
        for j,line in enumerate(lines):
            cursor=-sum(c[5] for c in line)/2
            for char,font,size,offset,color,width in line:
                g.add(String(cursor,-j*10.8+offset,char,fontName=font,fontSize=size,fillColor=color));cursor+=width
        result.append(g);records.append({'panel':hit.text,'text':''.join(s.text for s in ss),'angle_degrees':90,'line_count':len(lines),'centre_y':gy})
    return result,records

def strings(obj):
    if isinstance(obj,String):return [obj]
    return [s for c in getattr(obj,'contents',[]) for s in strings(c)]

def apply(d,figure):
    if figure=='1':return []
    labels=[o for o in d.contents if isinstance(o,String) and o.text in 'abcdef' and len(o.text)==1 and abs(o.x-15)<1 or isinstance(o,String) and o.text in 'abcdef' and len(o.text)==1 and abs(o.x-267)<1]
    if not labels:raise ValueError('No panel labels found: '+figure)
    ys=sorted(set(round(o.y,2) for o in labels),reverse=True);top=max(ys);n=len(ys);removed=[];keep=[]
    redundant={
      '2':['occupied bins','232 affected / 912 related rows','Range-only violations: 0','no original false pass'],
      '4':['Zero-mean control: increment = 0','S–N base =','S-N base ='],
      '6':['all pass','all fail'],
      '7':['false passes at'],
      '8':['Bars: median; whiskers: observed range','Maximum relative discrepancy:'],
      '9':['P: all pass','64 boxes: 16 P'],
      'S2':['Output worsens above 1'],
      'S3':['Synthetic fixed-chord construction'],
      'S6':['Largest local reduction:','Gap = 100'],
    }.get(figure,[])
    for o in d.contents:
      ss=strings(o);txt=''.join(x.text for x in ss);box=o.getBounds()
      islabel=o in labels
      title=bool(ss) and all(s.y>top+5 for s in ss)
      paneltitle=bool(ss) and any(abs(max(s.y for s in ss)-y)<.2 and min(s.x for s in ss)>x+11 and min(s.x for s in ss)<x+40 for y in ys for x in [15,267])
      redundant_note=any(t in txt for t in redundant)
      if not islabel and (title or paneltitle or redundant_note):removed.append(txt);continue
      if islabel:o.text='('+o.text+')';o.fontName='TNR-Bold';o.fontSize=11*PRINT_SCALE;o.fillColor=HexColor(INK)
      if figure=='6' and isinstance(o,String) and o.text.startswith('Nominal target interval:'):
        label='Nominal target ';size=o.fontSize
        w1=pdfmetrics.stringWidth(label,o.fontName,size);w2=pdfmetrics.stringWidth('J','TNR-Italic',size)
        start=o.x-(w1+w2)/2 if o.textAnchor=='middle' else o.x
        g=Group(String(start,o.y,label,fontName=o.fontName,fontSize=size,fillColor=o.fillColor),String(start+w1,o.y,'J',fontName='TNR-Italic',fontSize=size,fillColor=o.fillColor));o=g
      if figure=='9' and isinstance(o,String) and o.text.startswith('Nominal target interval:'):o.text='Nominal target J'
      keep.append(o)
    if figure=='S7':
      for o in keep:
       for q in strings(o):
        if q.text=='Multiplicative factors':q.text='B1 / B0 magnitude ratio'
        elif q.text=='B1 / B0 magnitude ratio' and q.y<top-80:q.text='Quantity'
    role_counts=style_objects(keep,labels)
                                                                             
                                                                            
    compact=[];band_moves=0
    for o in keep:
        ss=strings(o);b=o.getBounds();dy=0
        if b:
            cy=(b[1]+b[3])/2
            row=next((y for j,y in enumerate(ys) if cy> (ys[j+1]+8 if j+1<len(ys) else -1e9)),ys[-1])
            if ss and abs(max(s.y for s in ss)-(row-142))<.3:dy=3
            elif cy<row-148:dy=4
        if dy:
            g=Group(o);g.translate(0,dy);compact.append(g);band_moves+=1
        else:compact.append(o)
    keep=compact
    keep,axis_records=vertical_axis_labels(keep,labels)
    expected=2 if figure=='9' else 4 if figure=='6' else len(labels)
    assert len(axis_records)==expected,(figure,axis_records,expected)
                                                              
    for lab in labels:lab.y-=8
    buckets=[Group() for _ in ys]
    for o in keep:
      b=o.getBounds();cy=(b[1]+b[3])/2 if b else 0;idx=next((j for j in range(n-1) if cy>ys[j+1]+8),n-1)
      buckets[idx].add(o)
                                                                               
                                                                               
    offsets=[]
    for j in range(n-2,-1,-1):
      upper=buckets[j].getBounds();lower=buckets[j+1].getBounds();shift=lower[3]+5.7*PRINT_SCALE-upper[1]
      buckets[j].translate(0,shift);offsets.append({'row':j,'shift_y':shift})
    bounds=[g.getBounds() for g in buckets if g.contents];lo=min(b[1] for b in bounds);hi=max(b[3] for b in bounds)
    container=Group(*buckets);container.translate(0,5.7-lo);d.contents=[container];d.height=hi-lo+11.4
    return [{'action':'compact_panels','figure':figure,'removed':removed,'labels':[o.text for o in labels],'canvas':[d.width,d.height],'row_clearance_pt':5.7*PRINT_SCALE,'row_offsets':offsets,'vertical_y_axes':axis_records,'styled_roles':role_counts,'final_insert_width_mm':163,'style_scale':PRINT_SCALE,'axis_legend_band_objects_compacted':band_moves}]

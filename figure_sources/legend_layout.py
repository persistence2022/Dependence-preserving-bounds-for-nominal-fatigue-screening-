"""Place the existing legend objects in panel whitespace or above their panel."""
from reportlab.graphics.shapes import Group, String

IDENTITY=(1,0,0,1,0,0)
def multiply(a,b):
    return (a[0]*b[0]+a[2]*b[1],a[1]*b[0]+a[3]*b[1],a[0]*b[2]+a[2]*b[3],a[1]*b[2]+a[3]*b[3],a[0]*b[4]+a[2]*b[5]+a[4],a[1]*b[4]+a[3]*b[5]+a[5])
def point(m,x,y):return m[0]*x+m[2]*y+m[4],m[1]*x+m[3]*y+m[5]
def bounds(o,m=IDENTITY):
    b=o.getBounds()
    if b is None:return None
    p=[point(m,x,y) for x,y in [(b[0],b[1]),(b[0],b[3]),(b[2],b[1]),(b[2],b[3])]]
    return min(x for x,y in p),min(y for x,y in p),max(x for x,y in p),max(y for x,y in p)
def text(o):
    if isinstance(o,String):return o.text
    return ''.join(text(q) for q in getattr(o,'contents',[]))
def labels(o,m=IDENTITY):
    if isinstance(o,String) and o.text in ['('+c+')' for c in 'abcdef']:
        yield o.text[1],point(m,o.x,o.y)
    if isinstance(o,Group):
        mm=multiply(m,o.transform)
        for q in o.contents:yield from labels(q,mm)

# Legend placements are chosen against the plotted scientific data.
# Internal fractional coordinates specify the lower left of the complete key.
SPECS={
 '2':{'a':('above',1),'b':('above',1),'d':('se',2)},
 '3':{'a':('nc',2),'c':('nw',1),'d':('se',1)},
 '4':{'a':('sw',2),'c':('nw',1),'d':('nw',1)},
 '5':{'c':('above',3),'d':('se',2)},
 '6':{'a':('ne',1),'b':((.08,.06),1),'c':('above',1),'d':('sw',1)},
 '7':{'c':('above',5)},
 '8':{'c':('above',4)},
 '9':{'a':('nw',1),'b':('nw',1)},
 'S1':{'a':('sw',3)},
 'S2':{'a':((.04,.42),3),'c':('nw',1),'d':((.77,.35),1)},
 'S3':{'a':((.025,.60),2),'c':('ne',1),'d':('above',2)},
 'S4':{'a':('above',2),'b':('ne',1),'c':('ne',1),'d':('ne',1)},
 'S5':{'a':('sw',2)},
 'S6':{'a':((.20,.40),2),'b':('se',1),'c':('ne',2),'d':((.20,.72),1)},
 'S7':{'a':('ne',1),'b':('nc',2),'c':('nc',2),'d':('ne',1),'e':('nw',1),'f':((.15,.43),2)},
}

def apply(d,figure):
    if figure not in SPECS:return []
    records=[]
    container=d.contents[0]
    assert isinstance(container,Group)
    rows=list(container.contents)
    # A two-line phase key fits above the first panel by using the former
    # lower legend band. The plot dimensions and complete canvas stay fixed.
    if figure=='S4':
        rows[0].translate(0,-12)
        records.append({'action':'panel_row_translation','row':0,'dy':-12})
    labs=dict(labels(container))
    panels={k:(x+35,y-106,193,98) for k,(x,y) in labs.items()}
    if figure=='6':panels['e']=(115,labs['e'][1]-121,365,111)
    entries={};raw_blocks={}
    for row in rows:
        rm=multiply(container.transform,row.transform)
        rlabels=dict(labels(row,container.transform))
        regular={k:v for k,v in rlabels.items() if not (figure=='6' and k=='e') and not (figure=='9' and k=='c')}
        if not regular:continue
        plot_bottom=min(panels[k][1] for k in regular)
        selected=[]
        for o in list(row.contents):
            b=bounds(o,rm)
            if b and (b[1]+b[3])/2 < plot_bottom-28:
                selected.append((o,b,text(o)))
        if not selected:continue
        if figure=='2' and 'a' in regular:
            for k in ['a','b']:
                items=[o for o,b,t in selected if (b[0]<256)==(k=='a')]
                for o in items:row.contents.remove(o)
                raw_blocks[k]=Group(*items)
            continue
        text_items=[(o,b,t) for o,b,t in selected if t]
        attached={id(o):[] for o,b,t in text_items}
        for o,b,t in selected:
            if t:continue
            candidates=[]
            for to,tb,tt in text_items:
                gap=tb[0]-b[2];dy=abs((tb[1]+tb[3]-b[1]-b[3])/2)
                if -4<=gap<=28 and dy<=9:candidates.append((gap+3*dy,id(to)))
            assert candidates,('unpaired legend symbol',figure,b)
            attached[min(candidates)[1]].append(o)
        for o,b,t in sorted(text_items,key=lambda v:(-round(v[1][1]/8),v[1][0])):
            k=next((q for q in regular if (labs[q][0]<256)==(b[0]<256)),next(iter(regular)))
            if figure=='S1':k='a'
            if figure in ['S2','S3'] and any(q in regular for q in ['a','b']):k='a'
            g=Group(*(attached[id(o)]+[o]));g.__dict__['_legend_label']=t
            entries.setdefault(k,[]).append(g)
        for o,b,t in selected:row.contents.remove(o)

    for k,objects in entries.items():
        if figure in ['S1','S2'] and k=='a':
            order=['B0','A24','Positive','B1','A20','Negative']
            objects.sort(key=lambda o:order.index(o.__dict__['_legend_label']))
        anchor,ncol=SPECS[figure].get(k,('ne',1))
        boxes=[o.getBounds() for o in objects]
        nrow=(len(objects)+ncol-1)//ncol
        widths=[max((b[2]-b[0] for i,b in enumerate(boxes) if i%ncol==j),default=0) for j in range(ncol)]
        heights=[max((b[3]-b[1] for i,b in enumerate(boxes) if i//ncol==j),default=0) for j in range(nrow)]
        gap=4 if anchor=='above' else 7
        width=sum(widths)+gap*(ncol-1);height=sum(heights)+3.5*(nrow-1)
        x,y,w,h=panels[k]
        if isinstance(anchor,tuple):left=x+anchor[0]*w;bottom=y+anchor[1]*h
        elif anchor=='above':left=x+(w-width)/2;bottom=y+h+2
        else:
            left=x+5 if anchor.endswith('w') else x+(w-width)/2 if anchor.endswith('c') else x+w-5-width
            bottom=y+h-5-height if anchor.startswith('n') else y+5
        assert width<=w+(30 if anchor=='above' else -8),(figure,k,width,w,anchor)
        blocks=Group()
        for i,(o,b) in enumerate(zip(objects,boxes)):
            col=i%ncol;rownum=i//ncol
            xx=left+sum(widths[:col])+gap*col
            yy=bottom+height-sum(heights[:rownum+1])-3.5*rownum
            if figure=='S3' and k=='a' and o.__dict__['_legend_label'] in ['Positive','Negative']:
                yy+=2.8
            o.transform=(1,0,0,1,xx-b[0],yy-b[1]);blocks.add(o)
        d.add(blocks)
        records.append({'action':'legend_placement','panel':k,'labels':[o.__dict__['_legend_label'] for o in objects],'placement':anchor,'columns':ncol,'bounds':list(blocks.getBounds()),'axis_bounds':[x,y,x+w,y+h]})
    for k,g in raw_blocks.items():
        b=g.getBounds();x,y,w,h=panels[k];left=x+(w-(b[2]-b[0]))/2;bottom=y+h+2
        g.transform=(1,0,0,1,left-b[0],bottom-b[1]);d.add(g)
        records.append({'action':'vector_colour_key','panel':k,'placement':'above','bounds':list(g.getBounds())})

    def move_note(needle,panel,fx,fy,anchor='start'):
        for row in rows:
            for o in list(row.contents):
                if ''.join(needle.split()) in ''.join(text(o).split()):
                    row.contents.remove(o);b=o.getBounds();x,y,w,h=panels[panel]
                    xx=x+fx*w;yy=y+fy*h
                    if anchor=='middle':xx-=(b[2]-b[0])/2
                    g=Group(o);g.transform=(1,0,0,1,xx-b[0],yy-b[1]);d.add(g)
                    records.append({'action':'annotation_placement','panel':panel,'text':text(o),'bounds':list(g.getBounds())})
                    return
        raise ValueError(('annotation not found',figure,needle))
    if figure=='3':move_note('S–N knee','d',.40,.12)
    if figure=='6':move_note('τ=0.8','e',.57,.85)
    if figure=='S4':move_note('243','d',.04,.82)
    if figure=='S7':
        for k in ['b','c']:move_note('observed target error',k,.60 if k=='b' else .5,.025,'middle')
    return records

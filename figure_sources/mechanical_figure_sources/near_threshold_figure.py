                                                                        
import importlib.util, math, re
from collections import Counter
import numpy as np
from reportlab.graphics.shapes import Polygon,Rect
from reportlab.lib.colors import HexColor,white

def build(r):
    rows=r.read(r.DATA/'near_threshold_load_grid_results.csv')
    assert len(rows)==41
    xx=np.array([float(v['LoadMultiplier']) for v in rows])
    assert np.allclose(xx,1+np.arange(41)*.005,rtol=0,atol=1e-12)
    src=r.PACKAGE/'figure_sources/plot_sources/publication_figures/07_code/figure_native/make_figures.py'
    spec=importlib.util.spec_from_file_location('near_threshold_helpers',src)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    d=m.new('Mechanical dependence resolves near-threshold nominal decisions',
            'Exploratory grid: 41 load multipliers; fixed threshold 0.8; same 56-connection parameter path')
    gray='#8A949E';lightgray='#EEF0F2';lightblue='#E0EEF6'
    unresolved=[i for i,v in enumerate(rows) if v['OneBoxDecision']=='unresolved']
    assert unresolved, 'A zoom is not generated without unresolved cases'
    il=max(0,min(unresolved)-1);iu=min(40,max(unresolved)+1)
    fields=['OneBoxLower','OneBoxUpper','SixtyFourBoxLower','SixtyFourBoxUpper','AttainedMinimum','AttainedMaximum']
    yy={k:np.array([float(v[k]) for v in rows]) for k in fields}
    for idx,inds,title in [(0,np.arange(41),'Complete prescribed load scan'),(1,np.arange(il,iu+1),'Bounds near the screening threshold')]:
        xvals=xx[inds]
        if idx==0:yl=(.55,1.30);yt=[.6,.8,1.,1.2];xt=[1.,1.05,1.1,1.15,1.2]
        else:
            lo=min(yy['OneBoxLower'][inds]);hi=max(yy['OneBoxUpper'][inds])
            yl=(math.floor(lo/.02)*.02,math.ceil(hi/.02)*.02)
            yt=list(np.arange(yl[0],yl[1]+1e-10,.02));xt=[]
        p=m.panel(d,idx,title,(float(xvals[0]),float(xvals[-1])),yl,'Load multiplier λ','Nominal target J',xticks=xt,yticks=yt)
        for lower,upper,color in [('OneBoxLower','OneBoxUpper',lightgray),('SixtyFourBoxLower','SixtyFourBoxUpper',lightblue)]:
            verts=[]
            for x,y in zip(xvals,yy[lower][inds]):verts += [p['px'](x),p['py'](y)]
            for x,y in zip(xvals[::-1],yy[upper][inds][::-1]):verts += [p['px'](x),p['py'](y)]
            d.add(Polygon(verts,fillColor=HexColor(color),strokeColor=None))
        for fld,col,dash in [('OneBoxLower',gray,None),('OneBoxUpper',gray,None),('SixtyFourBoxLower',r.BLUE,None),('SixtyFourBoxUpper',r.BLUE,None),('AttainedMinimum',r.ORANGE,[4,2]),('AttainedMaximum',r.ORANGE,[4,2])]:
            m.points(p,xvals,yy[fld][inds],col,1.8 if fld.startswith('Attained') else 0,True,dash,open=True,every=2 if idx else 8,linewidth=1.0)
        r.line(d,p['px'](xvals[0]),p['py'](.8),p['px'](xvals[-1]),p['py'](.8),r.INK,.9,[4,3])
        if idx:
            for x in xvals:
                r.line(d,p['px'](x),p['y'],p['px'](x),p['y']-3,r.INK,.6)
                r.txt(d,p['px'](x),p['y']-13,f'{x:.3f}',7.3,anchor='middle')
        for k,(label,color) in enumerate([('1 box',gray),('64 boxes',r.BLUE),('Attained',r.ORANGE)]):
            lx=p['ox']+35+k*65;ly=p['oy']+7
            r.line(d,lx,ly+2,lx+12,ly+2,color,1.0,[4,2] if label=='Attained' else None)
            if label=='Attained':m.draw_marker(d,lx+6,ly+2,color,'circle',1.8,True)
            r.txt(d,lx+16,ly,label,8)
    r.txt(d,15,177,'c',10,bold=True)
    r.txt(d,29,177,'All-parameter decisions at every evaluated load',9,bold=True)
    x0=97.;x1=491.;cell=(x1-x0)/41
    colors={'all_pass':r.BLUE,'all_fail':r.ORANGE,'unresolved':'#D9DEE3'}
    letters={'all_pass':'P','all_fail':'F','unresolved':'?'}
    for rowid,(key,label) in enumerate([('OneBoxDecision','1 box'),('SixtyFourBoxDecision','64 boxes')]):
        y=137-rowid*29;r.txt(d,86,y+5,label,9,anchor='end')
        for i,v in enumerate(rows):
            state=v[key];x=x0+i*cell
            d.add(Rect(x,y,cell,19,fillColor=HexColor(colors[state]),strokeColor=white,strokeWidth=.5))
            r.txt(d,x+cell/2,y+6,letters[state],8,col='#FFFFFF' if state=='all_pass' else r.INK,bold=True,anchor='middle')
    for i in [0,10,20,30,40]:
        x=x0+(i+.5)*cell;r.line(d,x,105,x,101,r.INK,.6);r.txt(d,x,89,f'{xx[i]:.3f}',8,anchor='middle')
    r.txt(d,(x0+x1)/2,73,'Prescribed load multiplier λ',8.5,anchor='middle')
    a=Counter(v['OneBoxDecision'] for v in rows);b=Counter(v['SixtyFourBoxDecision'] for v in rows)
    r.txt(d,29,50,f"P: all pass   F: all fail   ?: unresolved    |    1 box: {a['all_pass']} P / {a['all_fail']} F / {a['unresolved']} ?",8.3)
    r.txt(d,29,34,f"64 boxes: {b['all_pass']} P / {b['all_fail']} F / {b['unresolved']} ?; ξ spans 0.1 to 10 at each tested load",8.3)
    caption=("Figure 9. Exploratory near-threshold decision resolution. (a) One-box and 64-box outer nominal-index ranges at 41 load multipliers from 1.000 to 1.200 in steps of 0.005. (b) Near-threshold detail. Vermillion dashed curves and open circles show attained inner extrema from 80 stiffness parameters. Horizontal dashed lines mark τ = 0.8. (c) All evaluated decisions. P, all-parameter pass. F, all-parameter fail. ?, unresolved. Subdivision resolves four one-box cases at 1.070, 1.075, 1.080 and 1.085 into two passes and two failures. The other 37 classifications agree. Both resolutions use the range-only kernel, identical point/direction grids, the same geometry and spectra, and the common interval ξ ∈ [0.1, 10]. Connecting lines guide the eye between evaluated loads.")
    token=r._overlay.TOKEN
    try:
                                                                               
        r._overlay.TOKEN=re.compile(token.pattern.replace('|P|','|'))
        r.export(d,9,caption)
    finally:r._overlay.TOKEN=token

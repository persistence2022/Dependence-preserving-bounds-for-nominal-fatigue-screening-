                                                                            
import re
import xml.etree.ElementTree as ET
from reportlab.graphics.shapes import String,Group
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

PATTERN=re.compile(r'(E_def|S_corr)')
def replace_drawing_strings(drawing):
    pdfmetrics.registerFont(TTFont('TNR-Overlay-Italic','C:/Windows/Fonts/timesi.ttf'))
    records=[]
    def walk(parent):
        if not hasattr(parent,'contents'):return
        for i,child in enumerate(list(parent.contents)):
            if isinstance(child,String) and PATTERN.search(child.text):
                runs=[]
                for part in PATTERN.split(child.text):
                    if part in ('E_def','S_corr'):
                        symbol,sub=part.split('_');runs.extend([(symbol,'TNR-Overlay-Italic',child.fontSize,0,'italic'),(sub,child.fontName,child.fontSize*.72,-child.fontSize*.24,'normal')])
                    elif part:runs.append((part,child.fontName,child.fontSize,0,'normal'))
                width=sum(pdfmetrics.stringWidth(t,f,s) for t,f,s,y,style in runs)
                anchor=child.textAnchor;start=child.x-width/2 if anchor=='middle' else child.x-width if anchor=='end' else child.x
                group=Group();cursor=start
                for t,f,s,y,style in runs:
                    group.add(String(cursor,child.y+y,t,fontName=f,fontSize=s,fillColor=child.fillColor,textAnchor='start'))
                    cursor+=pdfmetrics.stringWidth(t,f,s)
                parent.contents[i]=group
                records.append(dict(Original=child.text,X=start,Y=child.y,Runs=[dict(Text=t,Size=s,Offset=y,Style=style) for t,f,s,y,style in runs]))
            else:walk(child)
    walk(drawing);return records

def replace_svg_strings(svg_text,records):
    if not records:return svg_text
    ET.register_namespace('','http://www.w3.org/2000/svg');ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
    tree=ET.fromstring(svg_text);ns='{http://www.w3.org/2000/svg}'
    remaining=list(records)
    for node in tree.iter(ns+'text'):
        hit=next((r for r in remaining if node.text==r['Original'] and abs(float(node.attrib['y'])-r['Y'])<1e-8),None)
        if hit is None:continue
        node.attrib['x']=str(hit['X']);node.text=None;last=0
        for run in hit['Runs']:

            t=ET.SubElement(node,ns+'tspan',{'font-family':'Times New Roman','font-style':run['Style'],'font-size':str(run['Size']),'dy':str(last-run['Offset'])})
            t.text=run['Text'];last=run['Offset']
        remaining.remove(hit)
    assert not remaining,remaining
    return ET.tostring(tree,encoding='unicode')

                                                            

                                                                             
                                                                           
   
import re
from reportlab.graphics.shapes import String, Group
from reportlab.pdfbase import pdfmetrics

def apply(drawing):
    changes=[]
    def walk(parent):
        if not hasattr(parent,'contents'):return
        for idx,child in enumerate(list(parent.contents)):
            if not isinstance(child,String):walk(child);continue
            old=child.text
            child.text=re.sub(r'(?<=\d)%','\u202f%',child.text)
            if re.fullmatch(r'=\d+',child.text):child.text=' = '+child.text[1:]
            if re.fullmatch(r'-\d+(?:\.\d+)?',child.text):child.text='−'+child.text[1:]
            hit=re.fullmatch(r'1e([+-]\d+)',child.text)
            if hit:
                exp=str(int(hit.group(1))).replace('-','−');size=child.fontSize;small=max(size*.72,6.4*180/163)
                pieces=[('10',size,0),(exp,small,size*.38)]
                width=sum(pdfmetrics.stringWidth(t,child.fontName,s) for t,s,_ in pieces)
                x=child.x-width if child.textAnchor=='end' else child.x-width/2 if child.textAnchor=='middle' else child.x
                group=Group()
                for t,s,dy in pieces:
                    group.add(String(x,child.y+dy,t,fontName=child.fontName,fontSize=s,fillColor=child.fillColor,textAnchor='start'))
                    x+=pdfmetrics.stringWidth(t,child.fontName,s)
                parent.contents[idx]=group
                changes.append({'from':old,'to':'10^'+exp,'kind':'scientific_tick'})
            elif child.text!=old:changes.append({'from':old,'to':child.text,'kind':'numeric_spacing'})
    walk(drawing)
    return changes

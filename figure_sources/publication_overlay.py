





import re
from reportlab.graphics.shapes import String, Group, Rect
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

TOKEN=re.compile(r'\b(?:E_def|S_corr|log10|My|Mz|Mx|Fx|Fy|Fz|M1|M2|n|t|p|k|D|C|P|L|U|R|ε|ρ|τ|ψ|σ|θ|φ)\b')

def apply(drawing,figure):
    for name,file in [('Publication-TNR','times.ttf'),('Publication-TNR-I','timesi.ttf'),('Publication-TNR-B','timesbd.ttf'),('Publication-TNR-BI','timesbi.ttf')]:
        if name not in pdfmetrics.getRegisteredFontNames():pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file))
    
    
                                                                           
                                                                                 
    minimum_normal = 8.0 * 180.0 / 163.0
    minimum_script = 6.4 * 180.0 / 163.0
    labels=[o for o in drawing.contents if isinstance(o,String) and o.text in 'abcdef' and len(o.text)==1 and any(abs(o.x-x)<1 for x in (15,267))]
    records=[]
    def walk(parent):
        if not hasattr(parent,'contents'):return
        for i,child in enumerate(list(parent.contents)):
            if isinstance(child,Rect) and figure=='2' and abs(child.width-1.6)<1e-8 and abs(child.height-4)<1e-8:
                records.append(dict(Kind='colour_key_move',FromY=child.y,ToY=child.y-128));child.y-=128
            if not isinstance(child,String):walk(child);continue
            old=child.text
            editorial_labels={
                'Remainder is explicitly retained': 'Chord-defect contribution',
                'Observed endpoint identity and a separately labelled linear construction': 'Endpoint error decomposition and a fixed-chord construction',
                'The synchronous sum is different': 'Phase changes the synchronous stress',
                'Inherited threshold 0.8; the assumed envelope-relative error is not a measured CTJ error':
                'Nominal threshold 0.8; prescribed coefficient errors are relative to the member envelope',
                'Marginal cycles cannot identify a synchronous stress target':
                'Phase dependence beyond marginal cycle descriptors',
                'Analytic phase counterexample; dimensionless signals, not tower observations':
                'Analytical phase construction with dimensionless sinusoidal inputs',
            }
            if old in editorial_labels:
                child.text=editorial_labels[old]
                records.append(dict(Kind='final_editorial_label',Before=old,After=child.text))
            if old=='Sign-complete upper index':
                child.text='Shared-sign upper index';records.append(dict(Kind='terminology',Before=old,After=child.text))
            if figure=='2':
                if ('occupied bins' in old or 'Shared colour scale:' in old or (child.fontSize==6.5 and child.y>300)):
                    child.y-=128
                    records.append(dict(Kind='annotation_move',Text=old,ToY=child.y))
                if 'Shared colour scale:' in old:child.text=old.replace('count + 1','n + 1')
            if figure=='S2' and old=='Dp / Dp at phase 180°':
                child.text='Range-power ratio (reference 180°)';records.append(dict(Kind='quantity_label',Before=old,After=child.text))
            if figure=='S3' and old=='Largest pointwise parameter effect':
                child.text='Memberwise response at 276 MPa';records.append(dict(Kind='panel_title',Before=old,After=child.text))
            
            
            old_size=child.fontSize
            if not (figure == '1' and child.fontSize < 7.5):
                child.fontSize=max(child.fontSize,minimum_normal)
                is_axis=any((abs(child.x-(lab.x+35))<.3 and abs(child.y-(lab.y-11))<.3) or (abs(child.y-(lab.y-142))<.3 and child.textAnchor=='middle') for lab in labels)
                if is_axis or old.startswith(('Nominal target interval:','Nominal target J','Prescribed load multiplier')):child.fontSize=9.0*180.0/163.0
            if child.fontSize!=old_size:
                records.append(dict(Kind='normal_font_floor',Text=child.text,BeforePt=old_size,AfterPt=child.fontSize))
            text=child.text
            token_pattern=TOKEN
            if text.startswith('D('):token_pattern=re.compile(TOKEN.pattern[:-3]+'|a)\\b')
            if text.startswith('e ='):token_pattern=re.compile(TOKEN.pattern[:-3]+'|e)\\b')
            if '[l, u]' in text:token_pattern=re.compile(TOKEN.pattern[:-3]+'|l|u)\\b')
            if not token_pattern.search(text):continue
            bold=('Bold' in child.fontName or child.fontName.endswith('-B'))
            roman='Publication-TNR-B' if bold else 'Publication-TNR';italic='Publication-TNR-BI' if bold else 'Publication-TNR-I'
            parts=[];last=0
            for match in token_pattern.finditer(text):
                if match.start()>last:parts.append((text[last:match.start()],child.fontName,child.fontSize,0))
                token=match.group()
                if len(token)==1:
                    parts.append((token,italic,child.fontSize,0))
                elif token=='log10':
                    parts.extend([('log',roman,child.fontSize,0),('10',roman,max(child.fontSize*.72,minimum_script),-child.fontSize*.24)])
                elif '_' in token:
                    main,sub=token.split('_');parts.extend([(main,italic,child.fontSize,0),(sub,roman,max(child.fontSize*.72,minimum_script),-child.fontSize*.24)])
                else:
                    main,sub=token[0],token[1:]
                    subfont=roman if sub.isdigit() or (token=='Fy' and text[match.end():].startswith('(t)')) else italic
                    parts.extend([(main,italic,child.fontSize,0),(sub,subfont,max(child.fontSize*.72,minimum_script),-child.fontSize*.24)])
                last=match.end()
            if last<len(text):parts.append((text[last:],child.fontName,child.fontSize,0))
            width=sum(pdfmetrics.stringWidth(t,f,s) for t,f,s,y in parts)
            start=child.x-width/2 if child.textAnchor=='middle' else child.x-width if child.textAnchor=='end' else child.x
            group=Group();cursor=start
            for t,f,s,y in parts:
                group.add(String(cursor,child.y+y,t,fontName=f,fontSize=s,fillColor=child.fillColor,textAnchor='start'))
                cursor+=pdfmetrics.stringWidth(t,f,s)
            parent.contents[i]=group
            records.append(dict(Kind='editable_math_typography',Before=text,Parts=[dict(Text=t,Font=f,Size=s,Shift=y) for t,f,s,y in parts]))
    walk(drawing)
    return records

def normalize_svg_fonts(text):
    for old,new in [('Publication-TNR-BI','Times New Roman; font-weight: bold; font-style: italic'),('Publication-TNR-B','Times New Roman; font-weight: bold'),('Publication-TNR-I','Times New Roman; font-style: italic'),('Publication-TNR','Times New Roman')]:
        text=text.replace('font-family: '+old,'font-family: '+new)
    return text

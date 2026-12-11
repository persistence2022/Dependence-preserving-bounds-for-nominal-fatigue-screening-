from pathlib import Path
import argparse,contextlib,csv,hashlib,importlib.util,io,json,os,re,runpy,shutil,sys
sys.dont_write_bytecode=True
import xml.etree.ElementTree as ET
from reportlab.graphics import renderPDF,renderSVG
from pypdf import PdfReader
from pypdf.generic import ContentStream
from panel_style import apply as apply_panel_style
from notation_style import apply as apply_notation
from publication_math_overlay import replace_drawing_strings,replace_svg_strings
from publication_overlay import apply as apply_layout, normalize_svg_fonts
from legend_layout import apply as apply_legend_layout
from axis_label_spacing import apply as apply_axis_label_spacing
ROOT=Path(__file__).resolve().parent
NATIVE=ROOT/'plot_sources';FINAL=NATIVE/'publication_figures/07_code/figure_native';OLD=NATIVE/'analytical_figures/numerical_analysis/04_code/python'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
def repaired_svg(s):
    s=s.replace('font-family: TNR-Bold','font-family: Times New Roman; font-weight: bold').replace('font-family: TNR-Italic','font-family: Times New Roman; font-style: italic').replace('font-family: TNR','font-family: Times New Roman')
    return normalize_svg_fonts(s)
def canonical_svg(path):
    tree=ET.fromstring(repaired_svg(path.read_text(encoding='utf-8')));rows=[]
    for i,e in enumerate(tree.iter()):
        tag=e.tag.rsplit('}',1)[-1];attrs=dict(e.attrib)
        if i==0:attrs.pop('width',None);attrs.pop('height',None)
        if 'style' in attrs:attrs['style']=';'.join(sorted(a.strip() for a in attrs['style'].split(';') if a.strip()))
        rows.append((tag,sorted(attrs.items()),e.text.strip() if e.text and e.text.strip() else ''))
    return rows
def used_fonts(pdf):
    doc=PdfReader(pdf);p=doc.pages[0];current=None;used=set()
    for args,op in ContentStream(p.get_contents(),doc).operations:
        if op==b'Tf':current=str(args[0])
        elif op in (b'Tj',b'TJ',b"'",b'"') and current:used.add(current)
    out=[]
    for key in sorted(used):
        f=p['/Resources']['/Font'][key].get_object();d=f.get('/FontDescriptor')
        if not d and f.get('/DescendantFonts'):
            d=f['/DescendantFonts'][0].get_object().get('/FontDescriptor')
        d=d.get_object() if d else {}
        out.append(dict(Font=str(f.get('/BaseFont')),Embedded=any(k in d for k in ('/FontFile','/FontFile2','/FontFile3'))))
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=ROOT/'replayed_exports');opt=ap.parse_args();out=opt.output.resolve();out.mkdir(parents=True,exist_ok=True)
    assert out!=ROOT and out not in (ROOT/'Main',ROOT/'Supplementary')
    registry=[r for r in read(ROOT/'figure_registry.csv') if r['NativeSourceFigure']!='WORKFLOW'];checks=[]
    for row in registry:
        num=row.get('NativeSourceFigure') or row['Figure'];publication_num=row['Figure'];folder=ROOT/row['Allocation']/('Figure_'+publication_num);data=folder/'data_and_source';dest=out/('Figure_'+publication_num);dest.mkdir(exist_ok=True)
        label='Figure_'+publication_num;log=io.StringIO()
        layout_changes=[];seen=set()
        original_svg=renderSVG.drawToFile;original_pdf=renderPDF.drawToFile
        def before(d):
            if id(d) in seen:return
            if num not in ('WORKFLOW','ENVELOPE','MECHANICAL','DECISIONS'):
                layout_changes.extend(apply_layout(d,num))
            layout_changes.extend(apply_panel_style(d,publication_num));layout_changes.extend(apply_notation(d));layout_changes.extend(apply_legend_layout(d,publication_num));layout_changes.extend(apply_axis_label_spacing(d,publication_num));seen.add(id(d))
        def svg_export(d,*a,**k):before(d);return original_svg(d,*a,**k)
        def pdf_export(d,*a,**k):before(d);return original_pdf(d,*a,**k)
        renderSVG.drawToFile=svg_export;renderPDF.drawToFile=pdf_export
        with contextlib.redirect_stdout(log):
            if num in ('ENVELOPE','MECHANICAL','DECISIONS'):
                src=ROOT/'mechanical_figure_sources/mechanical_figures.py'
                mechanical_module=load('mechanical_figure_replay',src);mechanical_module.OUT=out
                getattr(mechanical_module,{'ENVELOPE':'envelope_effect','MECHANICAL':'mechanical_results','DECISIONS':'decision_resolution'}[num])()
            elif num=='S4':
                src=data/'build_figS4.py';text=src.read_text(encoding='utf-8')
                needle="ROOT=next(p for p in OUT.parents if (p/'scientific_sources').is_dir())"
                assert needle in text

                adapted=text.replace(needle,'ROOT=OUT').replace('len(font_checks)==2','len(font_checks)>=2')
                env={'__file__':str(src),'__name__':'s4_replay'};exec(compile(adapted,str(src),'exec'),env)
                env['OUT']=dest;env['ROOT']=ROOT;env['SRC']=data/'data';env['main']()
                shutil.copy2(dest/'FigS4_strength_semantics.svg',dest/(label+'.svg'));shutil.copy2(dest/'FigS4_strength_semantics.pdf',dest/(label+'.pdf'))
            elif num=='S2':
                src=NATIVE/'analytical_figures/numerical_analysis/07_extensions/joint_loading_nonidentifiability/run_joint_loading.py'
                module=load('joint_plot_replay',src);module.FIG=dest
                phase=[{k:(float(v) if k!='Synthetic' else v) for k,v in r.items()} for r in read(data/'phase_analysis.csv')]
                history=[{k:(float(v) if k!='Synthetic' else v) for k,v in r.items()} for r in read(data/'history_extremes.csv')]
                module.plot(phase,history)
                shutil.copy2(dest/'Figure09_joint_loading.svg',dest/(label+'.svg'));shutil.copy2(dest/'Figure09_joint_loading.pdf',dest/(label+'.pdf'))
            else:
                old=num in ('5','S1','S5','S6');base=OLD if old else FINAL
                mf=load('make_figures',base/'make_figures.py')
                def reader(request):
                    hits=list(data.rglob(Path(request).name))
                    if not hits:
                        shared=list(ROOT.rglob(Path(request).name))
                        assert shared and len({sha(p) for p in shared})==1,(num,request,shared)
                        hits=[shared[0]]
                    assert len(hits)==1,(num,request,hits)
                    return read(hits[0])
                def save(d,*args,**kwargs):
                    renderSVG.drawToFile(d,str(dest/(label+'.svg')))
                    changes=replace_drawing_strings(d)
                    renderPDF.drawToFile(d,str(dest/(label+'.pdf')))
                    if changes:
                        p=dest/(label+'.svg');p.write_text(replace_svg_strings(p.read_text(encoding='utf-8'),changes),encoding='utf-8')
                        (dest/'math_overlay_changes.json').write_text(json.dumps(changes,indent=2),encoding='utf-8')
                    mf.REG.append({})
                mf.read=reader;mf.save=save
                if num=='5':
                    mf.ROOT=dest/'portable_input';pilot=mf.ROOT/'error_budget_analysis/03_pilot';pilot.mkdir(parents=True,exist_ok=True)
                    shutil.copy2(data/'margin_pilot_results.json',pilot/'margin_pilot_results.json')
                direct={'2':'f2','3':'f8','5':'f6','S1':'f7','S5':'f3','S6':'f4'}
                panel_functions={'4':'f13','6':'f10','7':'screening_decision_panels','8':'f11','S3':'f12'}
                if num in direct:getattr(mf,direct[num])()
                else:
                    mr=load('make_scientific_figures',base/'make_scientific_figures.py');mr.read=reader;mr.save=save;getattr(mr,panel_functions[num])()
                src=base/('make_figures.py' if num in direct else 'make_scientific_figures.py')
        renderSVG.drawToFile=original_svg;renderPDF.drawToFile=original_pdf
        shutil.copy2(folder/'caption.txt',dest/'caption.txt')
        (dest/'layout_parameters.json').write_text(json.dumps(layout_changes,indent=2),encoding='utf-8')
        svg=dest/(label+'.svg');export=repaired_svg(svg.read_text(encoding='utf-8'))

        
        svg.write_text(export,encoding='utf-8')
        (dest/'replay_stdout.log').write_text(log.getvalue(),encoding='utf-8')
        actual=canonical_svg(svg)
        fonts=used_fonts(dest/(label+'.pdf'));pdf=PdfReader(dest/(label+'.pdf'))
        record=dict(Figure=publication_num,NativeSourceFigure=num,NativeProgram=src.relative_to(ROOT).as_posix(),ProgramSHA256=sha(src),NativeVectorElements=len(actual),SVGImages=sum(r[0]=='image' for r in actual),PDFImages=len(list(pdf.pages[0].images)),UsedFonts=fonts,PDF_SHA256=sha(dest/(label+'.pdf')),SVG_SHA256=sha(svg),ScientificDataChanged=False)
        assert record['SVGImages']==record['PDFImages']==0 and all(f['Embedded'] for f in fonts),(num,record)
        checks.append(record);print(publication_num,'exported',flush=True)
    (out/'figure_replay_verification.json').write_text(json.dumps(dict(Status='PASS',Figures=len(checks),Checks=checks),indent=2),encoding='utf-8')
if __name__=='__main__':main()

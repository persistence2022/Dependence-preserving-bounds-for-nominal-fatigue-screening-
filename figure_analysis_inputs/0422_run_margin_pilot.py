                                                                                           
from pathlib import Path
import csv, hashlib, json, math, sys, time, zipfile, xml.etree.ElementTree as ET
from datetime import datetime, timezone
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DATA=ROOT/'Submission Materials/Code and Data'
NS={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}

def read_rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))

def load_spectra(path):
    result={}
    with zipfile.ZipFile(path) as z:
        book=ET.fromstring(z.read('xl/workbook.xml'))
        rels={a.attrib['Id']:a.attrib['Target'] for a in ET.fromstring(z.read('xl/_rels/workbook.xml.rels'))}
        for sheet in book.find('s:sheets',NS):
            name=sheet.attrib['name']
            if name not in ('My','Mz'): continue
            target=rels[sheet.attrib['{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id']].lstrip('/')
            if not target.startswith('xl/'): target='xl/'+target
            values=np.zeros((130,129))
            for cell in ET.fromstring(z.read(target)).findall('.//s:c',NS):
                ref=cell.attrib['r']; col=0
                for ch in ref:
                    if ch.isalpha(): col=26*col+ord(ch)-64
                row=int(''.join(c for c in ref if c.isdigit()))
                v=cell.find('s:v',NS)
                if row<=130 and col<=129 and v is not None and cell.attrib.get('t') not in ('s','str'):
                    values[row-1,col-1]=float(v.text)
            counts=values[2:,1:]; ii,jj=np.nonzero(counts>0)
            result[name]=(values[2+ii,0]*1e6,values[1,1+jj]*1e6,counts[ii,jj])
    return result

def main():
    start=time.perf_counter(); began=datetime.now(timezone.utc).isoformat()
    xlsx=DATA/'Raw_Data/original_matlab/data/Markov_matrices.xlsx'
    archive=DATA/'expected_target/global_coverage/all_four_step_decomposition.csv'
    source_files=[xlsx,archive,HERE/'pilot_protocol.json',Path(__file__)]
    spectra=load_spectra(xlsx)
    original=[r for r in read_rows(archive) if r['Spectrum']=='original']
    sources={}
    for path in (DATA/'assembled_model/beam_model/reference/formal_continuous/04_results/formal').rglob('member_summary.csv'):
        if path.parents[1].name in {r['CaseID'] for r in original}:
            sources[path.parents[1].name]={int(r['ElementID']):r for r in read_rows(path)}
            source_files.append(path)
    data=[]; summaries=[]; max_reproduction_error=0.
    for case in sorted({r['CaseID'] for r in original}):
        group=[r for r in original if r['CaseID']==case]
        ids=np.array([int(r['ElementID']) for r in group])
        cls=np.array([int(r['MemberClass']) for r in group])
        thick=np.array([float(sources[case][int(r['ElementID'])]['T_mm']) for r in group])
        beta=1.265*np.maximum(1.,(thick/25)**.25)
        a1=np.where(cls==1,10**11.855,10**11.261)
        a2=np.where(cls==1,10**15.091,10**14.101)
        env={ch:np.array([float(r['EnvelopeTransfer'+ch]) for r in group]) for ch in spectra}
        def evaluate(eps):
            total=np.zeros(len(group)); minimum_den=1.
            for ch,(means,ranges,counts) in spectra.items():
                c=(1+eps)*env[ch][:,None]
                pair=[]
                for sign in [-1.,1.]:
                    den=1-np.maximum(sign*c*means[None,:]/345.,0.)
                    minimum_den=min(minimum_den,float(den.min()))
                    invalid=np.any(den<=0,axis=1)
                    with np.errstate(divide='ignore',invalid='ignore',over='ignore'):
                        x=beta[:,None]*c*ranges[None,:]/den
                        terms=np.where(x<np.sqrt(a2/a1)[:,None],x**5/a2[:,None],x**3/a1[:,None])*counts[None,:]
                        d=np.sum(terms,axis=1)
                    d[invalid]=np.inf; pair.append(d)
                total+=np.maximum(*pair)
            k=int(np.argmax(total))
            return float(total[k]),int(ids[k]),float(minimum_den),total
        domain=min(float(np.min(345/(env[ch][:,None]*np.abs(ss[0])[None,:]+1e-300)))-1 for ch,ss in spectra.items())
        baseline=evaluate(0.)
        expected=np.array([float(r['JPlusMinus']) for r in group])
        err=float(np.max(np.abs(baseline[3]-expected)/np.maximum(np.abs(expected),1e-300)))
        max_reproduction_error=max(max_reproduction_error,err)
        assert err<=2e-12
        grid=[]
        for eps in np.linspace(0.,.2,41):
            u,member,den,_=evaluate(float(eps))
            row={'CaseID':case,'epsilon':float(eps),'nominal_upper_bound':u,'controlling_element':member,
                 'minimum_denominator':den,'threshold':0.8,'sufficient_screen_pass':bool(u<=.8)}
            data.append(row);grid.append(u)
        assert np.all(np.diff(grid)>=-1e-12)
        lo=0.;hi=min(.5,.99*domain)
        if baseline[0]>=.8:
            critical=0.; bracket_status='already_above_at_zero'
        elif evaluate(hi)[0]<.8:
            critical=None; bracket_status='no_crossing_in_declared_bracket'
        else:
            for _ in range(40):
                mid=(lo+hi)/2
                if evaluate(mid)[0]<=.8:lo=mid
                else:hi=mid
            critical=(lo+hi)/2; bracket_status='crossing_bracketed'
        summaries.append({'CaseID':case,'archived_signed_max':max(float(r['J4CommonSigned']) for r in group),
             'upper_at_zero':baseline[0],'conditional_epsilon_limit':critical,'root_status':bracket_status,
             'finite_domain_epsilon_limit':domain,'baseline_relative_error':err,
             'root_bracket':[lo,hi],'upper_at_root':evaluate(critical)[0] if critical is not None else None,
             'controlling_member_at_zero':baseline[1],
             'controlling_member_at_root':evaluate(critical)[1] if critical is not None else None})
    with (HERE/'margin_pilot_curves.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
    result={'protocol':'error_budget','started_utc':began,'finished_utc':datetime.now(timezone.utc).isoformat(),
        'elapsed_seconds':time.perf_counter()-start,'actual_python':sys.version,'numpy':np.__version__,
        'matlab_executed':False,'new_structural_solves':0,'source_rows':len(original),'grid_rows':len(data),
        'max_baseline_relative_error':max_reproduction_error,'all_checks_passed':True,'cases':summaries,
        'interpretation':'Exploratory screening-margin sensitivity to hypothetical envelope-relative transfer errors, conditional on archived kernel and envelopes; not an actual CTJ error bound or a physical safety margin.',
        'bindings':[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in source_files]}
    (HERE/'margin_pilot_results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps({k:result[k] for k in ['elapsed_seconds','source_rows','grid_rows','max_baseline_relative_error','all_checks_passed','cases']},ensure_ascii=False,indent=2))

if __name__=='__main__':main()

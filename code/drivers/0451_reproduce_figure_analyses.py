from pathlib import Path
from datetime import datetime,timezone
import argparse,contextlib,csv,hashlib,importlib.util,io,json,math,os,shutil,sys
ROOT=Path(__file__).resolve().parent
if os.name=='nt' and not str(ROOT).startswith('\\\\?\\'):ROOT=Path('\\\\?\\'+str(ROOT))
sys.dont_write_bytecode=True
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def comparison(a,b):
    rr,ss=read(a),read(b);assert len(rr)==len(ss);n=0;mx=0.
    for x,y in zip(rr,ss):
        assert x.keys()==y.keys()
        for col in x:
            n+=1
            if x[col]==y[col]:continue
            u,v=float(x[col]),float(y[col]);d=abs(u-v);mx=max(mx,d)
            assert d<=1e-12*max(1,abs(u),abs(v)),(a,col,u,v)
    return dict(Table=a.name,Rows=len(rr),Fields=n,MaxAbsoluteDifference=mx,Passed=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,default=ROOT/'replayed_analyses');opt=ap.parse_args();out=opt.output.resolve()
    if os.name=='nt' and not str(out).startswith('\\\\?\\'):out=Path('\\\\?\\'+str(out))
    out.mkdir(parents=True,exist_ok=True);checks=[];bindings=[]
    data=ROOT/'Main/Figure_5/data_and_source';source=data/'run_margin_pilot.py'
    spec=importlib.util.spec_from_file_location('budget_replay',source);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    target=out/'Figure_5';target.mkdir(exist_ok=True);shutil.copy2(data/'pilot_protocol.json',target/'pilot_protocol.json')
    m.HERE=target;m.ROOT=ROOT.parent;m.DATA=ROOT.parent/'Data and Code/project_copy/Submission Materials/Code and Data'
    capture=io.StringIO()
    with contextlib.redirect_stdout(capture):m.main()
    (target/'execution_stdout.log').write_text(capture.getvalue(),encoding='utf-8')
    checks.append(comparison(data/'margin_pilot_curves.csv',target/'margin_pilot_curves.csv'))
    old=json.loads((data/'margin_pilot_results.json').read_text(encoding='utf-8'));new=json.loads((target/'margin_pilot_results.json').read_text(encoding='utf-8'))
    assert old['cases']==new['cases'];assert new['all_checks_passed']
    bindings.append(dict(Figure='5',Source=source.relative_to(ROOT).as_posix(),SHA256=sha(source),CaseSummariesEqual=True,GridRows=new['grid_rows'],SourceRows=new['source_rows']))
    data=ROOT/'Supplementary/Figure_S6/data_and_source';source=data/'numerical_audit/audit_parameter_trace.py';target=out/'Figure_S6';target.mkdir(exist_ok=True)
    code=source.read_text(encoding='utf-8')
    assert 'HERE = Path(__file__).resolve().parent' in code and 'ROOT = HERE.parents[1]' in code
    code=code.replace('HERE = Path(__file__).resolve().parent','HERE = injected_output').replace('ROOT = HERE.parents[1]','ROOT = injected_project')
    env=dict(__file__=str(source),__name__='strength_replay',injected_output=target,injected_project=data/'numerical_audit/project_copy')
    capture=io.StringIO()
    with contextlib.redirect_stdout(capture):exec(compile(code,str(source),'exec'),env)
    (target/'execution_stdout.log').write_text(capture.getvalue(),encoding='utf-8')
    for name in ['yield_semantics_sensitivity.csv','case_summary.csv']:checks.append(comparison(data/'data'/name,target/name))
    for name in ['member_parameter_coverage.csv','thickness_FAT_coverage.csv']:checks.append(comparison(data/'numerical_audit'/name,target/name))
    bindings.append(dict(Figure='S6',Source=source.relative_to(ROOT).as_posix(),SHA256=sha(source),SourceRows=912))
    summary=dict(Status='PASS',ExecutedUTC=datetime.now(timezone.utc).isoformat(),CSVTables=len(checks),CSVFields=sum(r['Fields'] for r in checks),MaximumCSVAbsoluteDifference=max(r['MaxAbsoluteDifference'] for r in checks),BudgetCaseSummaries=4,BudgetCaseSummariesEqual=True,Checks=checks,Sources=bindings,ScientificCodeChanged=False,MATLABEngineExecuted=False,NewFESolves=0,Scope='Additional archived budget/normative replay, separate from the 35-table core replay')
    (out/'figure_analysis_replay_verification.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()

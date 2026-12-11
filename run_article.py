from pathlib import Path
import argparse,csv,datetime,hashlib,json,os,subprocess,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def verify_mechanical(folder='mechanical_study'):
    base=ROOT/folder
    entries=list(csv.DictReader((base/'package_manifest.csv').open(encoding='utf-8-sig')))
    for r in entries:
        rel=Path(r['Path']);assert not rel.is_absolute() and '..' not in rel.parts
        p=base/rel;assert p.is_file() and p.stat().st_size==int(r['Bytes']) and sha(p)==r['SHA256'],r['Path']
    return {'status':'PASS','files':len(entries),'manifest_sha256':sha(base/'package_manifest.csv')}

def verify_near_threshold():
    base=ROOT/'near_threshold_study'
    entries=json.loads((base/'file_manifest.json').read_text(encoding='utf-8'))
    for r in entries:
        rel=Path(r['file']);assert not rel.is_absolute() and '..' not in rel.parts
        p=base/rel;assert p.is_file() and p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['file']
    return {'status':'PASS','files':len(entries),'manifest_sha256':sha(base/'file_manifest.json')}
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--mode',choices=['verify','modules','smoke','formal','figures'],default='verify');ap.add_argument('--scope',choices=['all','legacy','mechanical','near_threshold','matched_benchmark','enhancements','spatial','tower_benchmark','connection_mapping'],default='all');ap.add_argument('--output',type=Path)
    a=ap.parse_args()
    if a.mode!='verify' and a.scope in ['all','enhancements','spatial','tower_benchmark','connection_mapping']:
        ap.error('Use run_article in MATLAB for this numerical scope. Python --mode verify checks all supplied files. Existing Python numerical scopes are legacy, mechanical, near_threshold and matched_benchmark.')
    stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out=a.output.resolve() if a.output else ROOT.parent/'calculation_outputs'/('article_'+stamp)
    assert not out.exists(),'Output must be new; retained results are never overwritten.';out.mkdir(parents=True)
    events=[];env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env['PYTHONIOENCODING']='utf-8'
    def call(label,args):
        p=subprocess.run([sys.executable,*map(str,args)],cwd=ROOT,env=env,text=True,encoding='utf-8',errors='replace',capture_output=True)
        (out/(label+'.log')).write_text(p.stdout+'\nSTDERR\n'+p.stderr,encoding='utf-8');events.append({'action':label,'exit_code':p.returncode,'log':label+'.log'})
        assert p.returncode==0,label+' failed; inspect '+str(out/(label+'.log'));print(label,'PASS',flush=True)
    report={'status':'RUNNING','mode':a.mode,'scope':a.scope,'python':sys.version,'matlab_executed_by_this_entry':False,'entry_sha256':sha(Path(__file__)),'events':events}
    distribution=list(csv.DictReader((ROOT/'provenance/distribution_manifest.csv').open(encoding='utf-8-sig')))
    for row in distribution:
        rel=Path(row['Path']);assert not rel.is_absolute() and '..' not in rel.parts
        f=ROOT/rel;assert f.is_file() and f.stat().st_size==int(row['Bytes']) and sha(f)==row['SHA256'],row['Path']
    report['distribution_verification']={'status':'PASS','files':len(distribution)}
    for scope,folder in [('spatial','spatial_study'),('tower_benchmark','tower_solver_benchmark'),('connection_mapping','connection_mapping')]:
        if a.scope in ['all','enhancements',scope]:report[scope+'_input_verification']=verify_mechanical(folder)
    if a.scope in ['all','mechanical']:report['mechanical_input_verification']=verify_mechanical()
    if a.scope in ['all','matched_benchmark']:
        report['matched_benchmark_input_verification']=verify_mechanical('matched_benchmark')
        if a.mode in ['modules','smoke','formal']:
            bm='formal' if a.mode=='formal' else 'smoke'
            call('matched_benchmark_'+bm,[ROOT/'matched_benchmark/run_matched_benchmark.py','--mode',bm,'--output',out/'matched_benchmark'])
    if a.scope in ['all','near_threshold']:
        report['near_threshold_input_verification']=verify_near_threshold()
        if a.mode in ['modules','smoke','formal']:
            ntmode='formal' if a.mode=='formal' else 'smoke'
            call('near_threshold_'+ntmode,[ROOT/'near_threshold_study/run_near_threshold.py','--mode',ntmode,'--output',out/'near_threshold'])
    if a.scope in ['all','legacy']:
        legacy={'verify':'verify','modules':'audit','smoke':'audit','formal':'full','figures':'figures'}[a.mode]
        args=[ROOT/'reproduce.py','--mode',legacy]
        if legacy!='verify':args+=['--output',out/'legacy']
        call('legacy_'+legacy,args);report['legacy_mode_mapping']=legacy
    if a.scope in ['all','mechanical'] and a.mode in ['modules','smoke','formal']:
        for scenario,entry in [('single','run_mechanical.py'),('family','run_family.py')]:call('mechanical_'+scenario,[ROOT/'mechanical_study'/entry,'--mode',a.mode,'--output',out/('mechanical_'+scenario)])
    if a.mode=='figures' and a.scope=='mechanical':raise ValueError('Mechanical figure plotting is handled by the supplied Figures entry; no numeric-figure replay is mapped here.')
    report['status']='PASS';report['output']=str(out);(out/'article_run_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps({'status':'PASS','output':str(out)}))
if __name__=='__main__':main()

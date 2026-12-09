from pathlib import Path
import argparse,csv,datetime,hashlib,json,os,shutil,subprocess,sys
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
if os.name=='nt':ROOT=Path('\\\\?\\'+str(ROOT))

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def manifest_check():
    with (ROOT/'provenance/runtime_manifest.csv').open(encoding='utf-8-sig',newline='') as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        for key in ['Path','RuntimePath']:
            rel=Path(row[key]);assert not rel.is_absolute() and '..' not in rel.parts
        path=ROOT/row['Path']
        assert path.is_file() and path.stat().st_size==int(row['Bytes']) and sha(path)==row['SHA256'],row['Path']
    return rows

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--mode',choices=['verify','audit','full','figures'],default='audit')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--keep-workspace',action='store_true')
    args=parser.parse_args();rows=manifest_check()
    if args.mode=='verify':
        print(json.dumps({'status':'PASS','input_mappings':len(rows)}));return
    stamp=datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out=args.output.resolve() if args.output else ROOT.parent/'calculation_outputs'/stamp
    if os.name=='nt' and not str(out).startswith('\\\\?\\'):out=Path('\\\\?\\'+str(out))
    assert not out.exists(),'Use a new output directory.'
    out.mkdir(parents=True);work=out/'workspace';work.mkdir()
    events=[]
    for row in rows:
        target=work/row['RuntimePath'];target.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/row['Path'],target)
    stage=work/'Data and Code/project_copy/fatigue_analysis'
    env=os.environ.copy();env['PYTHONDONTWRITEBYTECODE']='1';env['PYTHONIOENCODING']='utf-8'
    def command(label,parts):
        result=subprocess.run([sys.executable,*map(str,parts)],cwd=work,env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
        (out/(label+'.log')).write_text(result.stdout+'\n'+result.stderr,encoding='utf-8')
        events.append({'calculation':label,'exit_code':result.returncode})
        assert result.returncode==0,label+' failed. See '+str(out/(label+'.log'))
        print(label,'PASS',flush=True)
    if args.mode in ['audit','full']:
        modes=['modules','smoke']+(['formal'] if args.mode=='full' else [])
        for mode in modes:
            command(mode,[stage/'04_code/python/run_fatigue_analysis.py','--mode',mode,'--force'])
        command('local_actions',[stage/'03_local_only/run_local_analysis.py','--stage-root',stage,'--force'])
        command('local_attribution',[stage/'03_local_only/run_attribution.py'])
        if args.mode=='full':
            command('kernel_mechanism',[stage/'07_extensions/kernel_mechanism/run_kernel_mechanism.py'])
            command('elasticity',[stage/'01_scientific_audit/run_elasticity_mechanism.py'])
            command('phase_identifiability',[stage/'07_extensions/joint_loading_nonidentifiability/run_joint_loading.py'])
        for folder in ['05_results','03_local_only/results','03_local_only/attribution','01_scientific_audit','07_extensions']:
            source=stage/folder
            for path in source.rglob('*.csv'):
                target=out/'results'/path.relative_to(stage);target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,target)
    if args.mode in ['figures','full']:
        command('additional_analyses',[work/'Figures/reproduce_figure_analyses.py','--output',work/'figure_analyses'])
        shutil.copytree(work/'figure_analyses',out/'figure_analyses')
    report={'status':'PASS','mode':args.mode,'python':sys.version,'input_mappings':len(rows),'events':events}
    (out/'run_summary.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    if not args.keep_workspace:
        target=work.resolve();assert target.parent==out.resolve() and target.name=='workspace';shutil.rmtree(target)
    manifest_check()
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()

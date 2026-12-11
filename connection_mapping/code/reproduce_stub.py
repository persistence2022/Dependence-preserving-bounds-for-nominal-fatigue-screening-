"""Recompute the three CHS reference meshes with an installed Abaqus command."""
from pathlib import Path
import argparse,subprocess,json,shutil
import numpy as np
root=Path(__file__).resolve().parents[1]
parser=argparse.ArgumentParser();parser.add_argument('--abaqus',default='abaqus');parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
out=args.output.resolve();out.mkdir(parents=True,exist_ok=False);results=[]
for n in [4,8,16]:
    job=f'stub_{n}';shutil.copy2(root/'inputs'/f'{job}.inp',out/f'{job}.inp')
    subprocess.run([args.abaqus,f'job={job}',f'input={job}.inp','cpus=1','interactive'],cwd=out,check=True)
    subprocess.run([args.abaqus,'python',str(root/'code/extract_stub.py'),str(n)],cwd=out,check=True)
    results.append(json.loads((out/f'stub_compliance_{n}.json').read_text()))
(out/'stub_compliance_recomputed.json').write_text(json.dumps(results,indent=2))
reference=json.loads((root/'inputs/stub_compliance.json').read_text())
error=max(np.linalg.norm(np.array(a['compliance'])-np.array(b['compliance']))/np.linalg.norm(a['compliance']) for a,b in zip(reference,results))
print('Maximum relative compliance difference',error)
assert error<1e-5

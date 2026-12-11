"""Run using Abaqus Python after the CHS reference jobs."""
from odbAccess import openOdb
import json,sys,os
out=[]
for n in [int(sys.argv[1])]:
    odb=openOdb(path='stub_%d.odb'%n,readOnly=True)
    inst=odb.rootAssembly.instances[list(odb.rootAssembly.instances.keys())[0]]
    tip=inst.nodeSets['TIP']
    cols=[]
    for dof in range(1,7):
        fr=odb.steps['DOF%d'%dof].frames[-1]
        uf=fr.fieldOutputs['U'].getSubset(region=tip)
        rf=fr.fieldOutputs['UR'].getSubset(region=tip)
        uv=uf.values[0]; rv=rf.values[0]
        cols.append([float(x) for x in uv.data]+[float(x) for x in rv.data])
    out.append({'elements':n,'compliance':list(map(list,zip(*cols)))})
with open('stub_compliance_%d.json'%n,'w') as f:json.dump(out[0],f,indent=2)
print('Extracted six-component beam compliance for mesh',n)

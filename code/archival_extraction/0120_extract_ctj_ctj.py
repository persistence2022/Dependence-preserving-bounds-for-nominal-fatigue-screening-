import sys,os,json,csv,gzip,math
from odbAccess import openOdb
from port_math import port_state
odb_path,mp,outdir=sys.argv[1:4];meta=json.load(open(mp));os.makedirs(outdir,exist_ok=True)
def raw(v):
    try:a=v.dataDouble
    except:a=v.data
    try:return [float(x) for x in a]
    except TypeError:return [float(a)]
def add(a,b):return [x+y for x,y in zip(a,b)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def norm(a):return math.sqrt(sum(x*x for x in a))
def nodefield(frame,key):
    return {int(v.nodeLabel):raw(v) for v in frame.fieldOutputs[key].values if str(v.position)=='NODAL'}
o=openOdb(odb_path,readOnly=True);m=meta['ModelMetadata'];pn=m['port_node'];cn=m['core_node'];root=m['sets']['FIXED']
report={'Schema':'ctj_ctj_actions','ReadOnly':True,'Steps':{},'Scope':meta['ControlDefinition']}
boundary=[]
for name,step in o.steps.items():
    frame=step.frames[-1];fields={k:nodefield(frame,k) for k in ['U','UR','RF','RM','COORD']}
    prescribed=meta.get('AppliedActionsByStep',{}).get(name,[0.]*6)
    port={k:fields[k][pn] for k in fields};core={k:fields[k][cn] for k in fields}
    port['ConstraintRF']=port['RF'][:];port['ConstraintRM']=port['RM'][:]
    port['AppliedSpatialForce_N']=prescribed[:3];port['AppliedSpatialMoment_Nmm']=prescribed[3:]
    port['RF']=add(port['ConstraintRF'],prescribed[:3]);port['RM']=add(port['ConstraintRM'],prescribed[3:])
    force=[0.]*3;moment=[0.]*3;fs=0.;ms=0.
    for n in root+[pn]:
        f=port['RF'] if n==pn else fields['RF'][n]
        rm=port['RM'] if n==pn else [0.]*3
        mm=add(rm,cross(fields['COORD'][n],f));force=add(force,f);moment=add(moment,mm);fs+=norm(f);ms+=norm(mm)
        boundary.append([name,n]+fields['COORD'][n]+f+rm)
    precision={}
    for k in ['U','UR','RF','RM','COORD']:
        precision[k]=sorted(set(str(v.precision) for v in frame.fieldOutputs[k].values if v.nodeLabel==pn))
    bolts={};sf=frame.fieldOutputs['SF'];idx=list(sf.componentLabels).index('SF1')
    for v in sf.values:
        if v.elementLabel in m['bolt_element_labels']:bolts.setdefault(str(v.elementLabel),[]).append(raw(v)[idx])
    vals=[x for v in bolts.values() for x in v]
    status={};contactfile=name.lower()+'_contact.csv.gz'
    with gzip.open(os.path.join(outdir,contactfile),'wt',newline='') as f:
        w=csv.writer(f);w.writerow(['Field','Node','Element','Position','Precision','Values'])
        for key,field in frame.fieldOutputs.items():
            if not key.startswith(('CSTATUS','CPRESS','CSHEAR','COPEN','CSLIP')):continue
            d={'Count':0,'Undefined':0,'StateCounts':{}}
            for v in field.values:
                values=raw(v);d['Count']+=1;valid=all(math.isfinite(x) and abs(x)<1e30 for x in values)
                d['Undefined']+=not valid
                if key.startswith('CSTATUS') and valid:
                    s=str(values);d['StateCounts'][s]=d['StateCounts'].get(s,0)+1
                w.writerow([key,getattr(v,'nodeLabel',''),getattr(v,'elementLabel',''),str(v.position),str(v.precision),json.dumps(values)])
            status[key]=d
    energy={}
    for region in step.historyRegions.values():
        for k,v in region.historyOutputs.items():
            if k in ['ALLSE','ALLWK','ALLFD','ALLSD']:energy[k]=float(v.data[-1][1])
    ref=meta.get('ReferencePort',port)
    state=port_state(port,ref,meta.get('Lref_mm',200.))
    report['Steps'][name]={'Port':port,'Core':core,'CoordinateState':state,'PortFieldPrecision':precision,
        'FrameCount':len(step.frames),'FinalTime':float(frame.frameValue),'RequestedTime':float(step.timePeriod),
        'Equilibrium':{'Force_N':force,'MomentAboutGlobalOrigin_Nmm':moment,
        'ForceRelative':norm(force)/max(fs,1.),'MomentRelative':norm(moment)/max(ms,1.)},
        'BoltAxialElementValues_N':bolts,'MeanBoltForce_N':sum(vals)/len(vals),
        'ContactSummary':status,'ContactRaw':contactfile,'Energy':energy}
o.close()
with open(os.path.join(outdir,'true_boundary.csv'),'w',newline='') as f:
    w=csv.writer(f);w.writerow(['Step','Node','x','y','z','Fx','Fy','Fz','Mx','My','Mz']);w.writerows(boundary)
report['ExtractionComplete']=True
with open(os.path.join(outdir,'evidence.json'),'w') as f:json.dump(report,f,indent=2)
print('SOURCE extraction complete')

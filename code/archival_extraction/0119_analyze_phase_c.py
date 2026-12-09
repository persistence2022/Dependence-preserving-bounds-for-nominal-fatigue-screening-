                                                                                 
from pathlib import Path
import csv,datetime,json,numpy as np
from run_ctj_pilot import SOURCE,read,save,sha
from prepare_c_branches import parent,response,ownmatrix
from prepare_phase_b import B,A,gates
from analyze_phase_b import vec

def bolts(s,metadata,inp):

    labels=metadata['bolt_element_labels'];assert len(labels)==8;conn={};active=False;nodes=False;coordinates={}
    for line in inp.read_text(encoding='ascii').splitlines():
        if line.startswith('*'):
            active=line.upper().startswith('*ELEMENT,TYPE=B31');nodes=line.upper()=='*NODE'
        elif active:
            r=[int(x)for x in line.split(',')];conn[r[0]]=r[1:]
        elif nodes:
            r=line.split(',');coordinates[int(r[0])]=[float(x)for x in r[1:4]]
    output=[]
    for i in range(4):
        ids=labels[2*i:2*i+2];shared=set(conn[ids[0]])&set(conn[ids[1]]);assert len(shared)==1
        vals=[v for j in ids for v in s['BoltAxialElementValues_N'][str(j)]]
        output.append({'BoltOrdinal':i+1,'Elements':ids,'SharedMidNode':list(shared)[0],'MidNodeOriginalCoordinates_mm':coordinates[list(shared)[0]],'MeanSegmentForce_N':float(np.mean(vals)),
          'SegmentMin_N':float(min(vals)),'SegmentMax_N':float(max(vals))})
    return output

def main():
    root=SOURCE/'03_inputs/local_fe/phase_C';protocol=read(root/'protocol.json');families={};allrows=[];pending=[];failed=[];bindings=[]
    lptr=read(SOURCE/'01_environment/fe_audit/latest_CTJ_A24_LOCK2.json');lr=SOURCE/lptr['Path'];base=read(lr.parent/'derived/evidence.json')['Steps']['LOCK2']
    bm=read(SOURCE/'03_inputs/local_fe/parents/A24_eigen_c0677/A24_eigen_c0677.metadata.json');binp=SOURCE/'03_inputs/local_fe/parents/A24_eigen_c0677/A24_eigen_c0677.inp'
    basebolts=bolts(base,bm,binp)
    for family in ['A20MATCH','A24C0674','A24C0680']:
        try:pp,pm,ref,pf,pbind=parent(family)
        except (FileNotFoundError,AssertionError):pending.append(family+'_PARENT');continue
        bindings.append(pbind);qr,pr,Qr=vec(ref)
        inp=SOURCE/'03_inputs/local_fe/parents/A20_matched_c067588/A20_matched_c067588.inp'if family=='A20MATCH'else binp
        bb=bolts(ref,pm['ModelMetadata'],inp)
        for i,r in enumerate(bb):
            assert r['MidNodeOriginalCoordinates_mm']==basebolts[i]['MidNodeOriginalCoordinates_mm']
            r['RelativeMeanChangeToA24Baseline']=r['MeanSegmentForce_N']/basebolts[i]['MeanSegmentForce_N']-1
        fam={'ParentCase':pp['CaseID'],'Contraction':pm['AssemblyContraction'],'MeanBoltForce_N':ref['MeanBoltForce_N'],
          'MeanBoltForceRelativeChangeToA24Baseline':ref['MeanBoltForce_N']/base['MeanBoltForce_N']-1,
          'IndividualBolts':bb,'ReferencePort':ref['Port'],'ReferenceEquilibrium':ref['Equilibrium'],'Cases':[]}
        states={};derived={}
        for phase in (['initial','candidate','corrected']if family=='A20MATCH'else['initial']):
            cp=root/(family+'_'+phase)/'campaign.json'
            if not cp.exists():pending.append(family+'_'+phase);continue
            cam=read(cp);derived.update({r['CaseID']:r for r in cam.get('Derivations',[])})
            bindings.append({'Campaign':cp.relative_to(SOURCE).as_posix(),'SHA256':sha(cp)})
            for case in cam['Cases']:
                try:ev,rec,r,binding=response(case['CaseID'])
                except(FileNotFoundError,AssertionError):
                    ptr=SOURCE/'01_environment/fe_audit'/('latest_'+case['CaseID']+'.json')
                    (failed if ptr.exists()else pending).append(case['CaseID']);continue
                s=ev['Steps']['PROBE'];q,p,Q=vec(s);bindings.append(binding);req=np.array(case['q'])
                                                                               
                gateq=q.copy()if case['Mode']=='mixed'else req.copy();gateq[A]=req[A]
                try:_,_,inc=gates(s,ref,gateq);ok=bool(rec['Passed']);error=None
                except AssertionError as ex:ok=False;error=str(ex);inc=None
                if not ok:failed.append({'CaseID':case['CaseID'],'Error':error})
                row={'CaseID':case['CaseID'],'Family':family,'Mode':case['Mode'],'NumericalPassed':ok,
                  'IncrementBalanceRelative':inc,'WeakRotation_rad':float(q[A]),'DeltaMweak_Nmm':float(p[A]-pr[A]),
                  'RawComplementaryResidualNorm_Nmm':float(np.linalg.norm((p-pr)[B])),
                  'MeanBoltForce_N':s['MeanBoltForce_N'],'SolverSeconds':rec['Calls'][0]['Elapsed_s']}
                allrows.append(row);fam['Cases'].append(row);states[case['CaseID']]={'State':s,'q':q,'p':p,'Q':Q,'Row':row}
        if family=='A20MATCH':
            try:
                K,sv,mb=ownmatrix(family,ref);bindings+=mb
                fam['OwnCentralHalfMatrix']={'K_P_Nmm':K.tolist(),'Condition2':float(sv[0]/sv[-1]),'SingularValues_Nmm':sv.tolist(),
                  'ClampedCoefficient_MNmm':float(K[A,A]/1e6),'Schur_MNmm':float((K[A,A]-K[A,B]@np.linalg.solve(K[np.ix_(B,B)],K[B,A]))/1e6)}
            except(FileNotFoundError,AssertionError):pass
        for sign in ['p','m']:
            mcid='CTJ_'+family+'_MIX_'+sign+'100';mixed=states.get(mcid)
            if not mixed:continue
            for stem in ['B0','B1','CLAMP']:
                cid='CTJ_'+family+'_'+stem+'_'+sign+'100';e=states.get(cid)
                if not e:continue
                q,p,Q=e['q'],e['p'],e['Q'];qm,pmix,Qm=mixed['q'],mixed['p'],mixed['Q'];row=e['Row']
                row['MixedDeltaMweak_Nmm']=float(pmix[A]-pr[A]);row['MixedToThisWeakRatio']=float((pmix[A]-pr[A])/(p[A]-pr[A]))
                row['ComplementaryStateErrorToMixedRelative']=float(np.linalg.norm((q-qm)[B])/max(np.linalg.norm(qm[B]),1e-15))
                row['RetainedOutputErrorToMixedRelative']=float(abs(p[A]-pmix[A])/max(abs(pmix[A]-pr[A]),1e-9))
                if cid in derived:
                    den=max(abs(derived[cid]['PredictedRetainedIncrement_Nmm']),1e-9);res=row['RawComplementaryResidualNorm_Nmm']/den
                    row.update(ResidualDenominator_Nmm=den,ComplementaryResidualRelative=res,Residual2PercentPassed=res<=.02)
        families[family]=fam
    output=SOURCE/'04_results/local_fe/analysis_C';output.mkdir(parents=True,exist_ok=True)
    result={'CreatedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'CompletedParents':len(families),'CompletedBranches':len(allrows),
      'ExpectedParents':3,'ExpectedBranches':26,'Pending':pending,'NumericalFailed':failed,'NumericalPassed':not pending and not failed and len(allrows)==26,
      'BaselineMeanBoltForce_N':base['MeanBoltForce_N'],'BaselineIndividualBolts':basebolts,'Families':families,'Rows':allrows,'Bindings':bindings,
      'AnalysisCodeSHA256':sha(Path(__file__)),'ProtocolSHA256':sha(root/'protocol.json'),
      'Scope':'A20 changes both the mesh and assembly contraction, with nearly matched mean preload. The two fixed A24 contraction scenarios quantify deterministic numerical sensitivity.',
      'MetricDefinitions':'Same definitions as publication/metric_definitions.md, with each family own reference and A20 own central matrix.'}
    save(output/'summary.json',result)
    if allrows:
        fields=list(dict.fromkeys(k for r in allrows for k in r))
        with(output/'case_comparison.csv').open('w',newline='',encoding='utf-8-sig')as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(allrows)
    print(json.dumps({'Parents':len(families),'Branches':len(allrows),'Pending':len(pending),'Failed':len(failed),'Passed':result['NumericalPassed']},indent=2))
if __name__=='__main__':main()

from pathlib import Path
import csv,gzip,json,datetime,numpy as np
from run_ctj_pilot import SOURCE,read,save,sha
from prepare_phase_b import B,A,done,gates

def vec(s):
    return (np.array(s['CoordinateState']['q_dimensionless']),
            np.r_[200*np.array(s['Port']['RF']),s['Port']['RM']],
            np.array(s['CoordinateState']['Q_work_conjugate_Nmm']))

def loadcase(cid):
    ptr=SOURCE/'01_environment/fe_audit'/('latest_'+cid+'.json')
    if not ptr.is_file():return None
    d=read(ptr);rp=SOURCE/d['Path'];assert sha(rp)==d['SHA256']
    rec=read(rp);ep=rp.parent/'derived/evidence.json'
    if not ep.exists():return {'Failure':'missing evidence','Run':rec}
    ev=read(ep);return {'Run':rec,'State':ev['Steps']['PROBE'],'Evidence':ev,'Dir':ep.parent,
      'Binding':{'Record':rp.relative_to(SOURCE).as_posix(),'RecordSHA256':sha(rp),'Evidence':ep.relative_to(SOURCE).as_posix(),'EvidenceSHA256':sha(ep)}}

def contact(a,b):
    def readrows(path):
        out={}
        with gzip.open(path,'rt',newline='')as f:
            for r in csv.DictReader(f):
                key=tuple(r[k]for k in ['Field','Node','Element','Position']);assert key not in out
                out[key]=np.array(json.loads(r['Values']))
        return out
    x=readrows(a);y=readrows(b);same=x.keys()==y.keys();assert same
    kinds={}
    for key,v in x.items():
        u=y[key];category=key[0].split()[0]
        z=kinds.setdefault(category,{'Keys':0,'BothFinite':0,'UndefinedEither':0,'ChangedFiniteKeys':0,'MaxAbsDifference':0.})
        z['Keys']+=1;finite=np.all(np.isfinite(v))and np.all(abs(v)<1e30)and np.all(np.isfinite(u))and np.all(abs(u)<1e30)
        if finite:
            diff=float(max(abs(v-u)));z['BothFinite']+=1;z['ChangedFiniteKeys']+=int(diff>0);z['MaxAbsDifference']=max(z['MaxAbsDifference'],diff)
        else:z['UndefinedEither']+=1
    return {'ExactKeyMatch':same,'TotalKeys':len(x),'Fields':kinds,
      'Meaning':'Endpoint field comparison; identical status codes do not establish identical slip or internal path.'}

def main():
    lp=read(SOURCE/'01_environment/fe_audit/latest_CTJ_A24_LOCK2.json');lr=SOURCE/lp['Path'];ref=read(lr.parent/'derived/evidence.json')['Steps']['LOCK2']
    qref,pref,Qref=vec(ref);rows=[];bindings=[];pending=[];failures=[];paths=[];allrecords=[]
    central=np.array(read(SOURCE/'03_inputs/local_fe/campaign_B0/matrix_snapshot.json')['A_CentralHalfMatrix']['K_P_Nmm'])
    for family in ['B0','B1','Bdiff']:
        cp=SOURCE/('03_inputs/local_fe/campaign_'+family+'/campaign.json')
        if not cp.exists():pending.append('campaign_'+family);continue
        cam=read(cp);deriv={r['CaseID']:r for r in cam['Derivations']}
        bindings.append({'Campaign':cp.relative_to(SOURCE).as_posix(),'SHA256':sha(cp)})
        for case in cam['Cases']:
            cid=case['CaseID'];e=loadcase(cid)
            if e is None:pending.append(cid);continue
            if 'Failure'in e:failures.append({'CaseID':cid,'Failure':e['Failure']});continue
            bindings.append(e['Binding']);s=e['State'];q,p,Q=vec(s);req=np.array(case['q']);code=cid.rsplit('_',1)[-1]
            mix=loadcase('CTJ_A24_MIX_'+code);assert mix and 'State'in mix;qm,pm,Qm=vec(mix['State'])
            bindings.append(mix['Binding']);d=deriv.get(cid)
            predicted=(d['PredictedRetainedIncrement_Nmm']if d else float(central[A]@q))
            den=max(abs(predicted),1e-9);rb=(p-pref)[B]
            try:gates(s,ref,req);numerical=bool(e['Run']['Passed']);gerr=None
            except AssertionError as ex:numerical=False;gerr=str(ex)
            res=float(np.linalg.norm(rb)/den)
            row={'CaseID':cid,'Family':family,'Mode':case['Mode'],'Amplitude_rad':float(q[A]),
               'NumericalGatesPassed':numerical,'GateError':gerr,'SolverSeconds':e['Run']['Calls'][0]['Elapsed_s'],
               'PredictedRetainedIncrement_Nmm':predicted,'ResidualDenominator_Nmm':den,
               'ComplementaryRawActionResidualRelative':res,'Residual2PercentPassed':res<=.02,
               'AllRegisteredNumericalAndResidualGatesPassed':numerical and res<=.02,
               'ActualRetainedIncrement_Nmm':float(p[A]-pref[A]),'MixedRetainedIncrement_Nmm':float(pm[A]-pref[A]),
               'RetainedOutputErrorToMixedRelative':float(abs(p[A]-pm[A])/max(abs(pm[A]-pref[A]),1e-9)),
               'FullStateErrorToMixedRelative':float(np.linalg.norm(q-qm)/max(np.linalg.norm(qm),1e-15)),
               'ComplementaryStateErrorToMixedRelative':float(np.linalg.norm((q-qm)[B])/max(np.linalg.norm(qm[B]),1e-15)),
               'RawActionErrorToMixedRelative':float(np.linalg.norm(p-pm)/max(np.linalg.norm(pm-pref),1e-9)),
               'WorkConjugateErrorToMixedRelative':float(np.linalg.norm(Q-Qm)/max(np.linalg.norm(Qm-Qref),1e-9)),
               'MeanBoltForce_N':s['MeanBoltForce_N'],'MixedMeanBoltForce_N':mix['State']['MeanBoltForce_N'],
               'MaxCoordinateOverHalfColumn':float(max(abs(q))/5e-5)}
            if not numerical:failures.append({'CaseID':cid,'GateError':gerr})
            rows.append(row);allrecords.append({'CaseID':cid,'q':q.tolist(),'p_Nmm':p.tolist(),'Q_Nmm':Q.tolist(),
                'MixedQcoordinates':qm.tolist(),'MixedP_Nmm':pm.tolist(),'ComplementaryResidual_Nmm':rb.tolist(),
                'Energy':s['Energy'],'MixedEnergy':mix['State']['Energy']})
            if case['Mode']=='same-endpoint-direct-displacement-replay':
                pair={'CaseID':cid,'Comparator':'CTJ_A24_MIX_'+code,'MaximumAbsoluteCoordinateDifference':float(max(abs(q-qm))),
                  'RawActionDifference_Nmm':(p-pm).tolist(),'WorkConjugateDifference_Nmm':(Q-Qm).tolist(),
                  'Contact':contact(e['Dir']/s['ContactRaw'],mix['Dir']/mix['State']['ContactRaw']),
                  'EnergyDifference':{k:s['Energy'][k]-mix['State']['Energy'][k]for k in s['Energy']if k in mix['State']['Energy']}}
                paths.append(pair)
    correction=[];rd={r['CaseID']:r for r in rows}
    for code in ['p025','m025','p050','m050','p100','m100','p200','m200']:
        x=rd.get('CTJ_A24_B0_'+code);y=rd.get('CTJ_A24_B1_'+code)
        if x and y:correction.append({'Code':code,**{k:y[k]/max(x[k],1e-30) for k in ['ComplementaryRawActionResidualRelative','ComplementaryStateErrorToMixedRelative','RetainedOutputErrorToMixedRelative']}})
    out=SOURCE/'04_results/local_fe/analysis_B';out.mkdir(parents=True,exist_ok=True)
    result={'CreatedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'AnalysisCodeSHA256':sha(Path(__file__)),
      'Completed':len(rows),'Pending':pending,'NumericalFailures':failures,'NumericalPassed':not pending and not failures,
      'Rows':rows,'FullVectors':allrecords,'SameEndpointPathComparisons':paths,'CorrectionErrorRatios':correction,'Bindings':bindings,
      'Definitions':{'p':'[200 F; M_PORT], global components, Nmm; actual CLOAD plus remaining reaction',
        'q':'[Delta U/200; Log(R R_LOCK2^T)], dimensionless','Q':'[200 F; J_l(theta)^T M_PORT], Nmm',
        'Residual':'Euclidean norm of five complementary raw-action increments divided by absolute frozen predicted weak increment (floor 1e-9 Nmm).',
        'Comparator':'True mixed fixed-global-PORT-action endpoint; prescribed candidates have a different path.',
        'Correction':'One frozen-matrix chord residual correction on the prescribed straight-path family; not an exact Newton step along mixed history.',
        'Status':'Numerical gates and 2% residual diagnostic are distinct; no failed case is dropped.'},
      'Scope':'Archived A24 geometry with fixed contraction and shared double LOCK2 preload.'}
    save(out/'summary.json',result)
    if rows:
        with (out/'comparison.csv').open('w',newline='',encoding='utf-8-sig')as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps({'Completed':len(rows),'Pending':len(pending),'NumericalFailures':len(failures),'PathComparisons':len(paths)},indent=2))

if __name__=='__main__':main()

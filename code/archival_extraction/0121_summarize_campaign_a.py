from pathlib import Path
import argparse,csv,hashlib,json,datetime,sys
import numpy as np
sys.dont_write_bytecode=True
from run_ctj_pilot import SOURCE,read,save,sha
def norm(x):return float(np.linalg.norm(x))
def skew(v):
    x,y,z=v;return np.array([[0,-z,y],[z,0,-x],[-y,x,0.]])
def evidence(row):
    ptr=SOURCE/'01_environment/fe_audit'/('latest_'+row['CaseID']+'.json')
    if not ptr.exists():return None
    p=read(ptr);rp=SOURCE/p['Path'];assert sha(rp)==p['SHA256'];r=read(rp)
    assert r['PlanSHA256']==row['PlanSHA256']
    ep=rp.parent/'derived/evidence.json'
    if not ep.exists():return {'Run':r,'Path':str(rp),'Failure':'No evidence'}
    return {'Run':r,'Evidence':read(ep),'EvidencePath':ep.relative_to(SOURCE).as_posix(),'EvidenceSHA256':sha(ep),'RecordPath':rp.relative_to(SOURCE).as_posix(),'RecordSHA256':sha(rp)}
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--campaign',default=str(SOURCE/'03_inputs/local_fe/campaign_A/campaign.json'));a=ap.parse_args()
    cp=Path(a.campaign);c=read(cp);rows=[];vectors={};pending=[];failed=[];bindings=[];passmap={};rejected_columns=[]
    for case in c['Cases']:
        e=evidence(case)
        if e is None:pending.append(case['CaseID']);continue
        if 'Failure' in e:failed.append({'CaseID':case['CaseID'],'Reason':e['Failure']});continue
        m=read(SOURCE/read(SOURCE/case['Plan'])['Metadata']);ref=m['ReferencePort'];L=200.
        p0=np.array([L*x for x in ref['RF']]+ref['RM']);origin=np.array(ref['COORD'])
        lockptr=read(SOURCE/'01_environment/fe_audit/latest_CTJ_A24_LOCK2.json');lockrec=SOURCE/lockptr['Path']
        l=read(lockrec.parent/'derived/evidence.json')['Steps']['LOCK2'];eq0=l['Equilibrium']
        eq0v=np.r_[L*np.array(eq0['Force_N']),np.array(eq0['MomentAboutGlobalOrigin_Nmm'])-np.cross(origin,eq0['Force_N'])]
        s=e['Evidence']['Steps']['PROBE'];port=s['Port'];q=np.array(s['CoordinateState']['q_dimensionless']);Q=np.array(s['CoordinateState']['Q_work_conjugate_Nmm'])
        p=np.array([L*x for x in port['RF']]+port['RM']);eq=s['Equilibrium']
        eqv=np.r_[L*np.array(eq['Force_N']),np.array(eq['MomentAboutGlobalOrigin_Nmm'])-np.cross(origin,eq['Force_N'])]
        w=np.r_[L*np.array(port['RF']),np.array(port['RM'])+np.cross(np.array(port['COORD'])-origin,port['RF'])]
        incbal=norm(eqv-eq0v)/max(norm(w-p0),1e-9)
        if case['Mode']=='column':
            err=q-np.array(case['q']);coordpass=max(abs(err[:3]))*L<=1e-8 and max(abs(err[3:]))<=1e-10
        else:coordpass=abs(q[4]-case['q'][4])<=1e-10
        physicalb=norm((p-p0)[[0,1,2,3,5]])
        passed=bool(e['Run']['Passed'] and incbal<=1e-4 and coordpass)
        row={'CaseID':case['CaseID'],'Mode':case['Mode'],'SolverSeconds':e['Run']['Calls'][0]['Elapsed_s'],
             'Passed':passed,'RequestedControlPassed':bool(coordpass),'IncrementBalanceRelative':incbal,
             'ActualWeakRotation_rad':q[4],'DeltaPortWeakMoment_Nmm':p[4]-p0[4],
             'ComplementaryPhysicalActionResidualNorm_Nmm':physicalb,
             'MeanBoltForce_N':s['MeanBoltForce_N'],'NodesDouble':all(v==['DOUBLE_PRECISION']for v in s['PortFieldPrecision'].values())}
        if 'HOLD' in e['Evidence']['Steps']:
            hold=e['Evidence']['Steps']['HOLD'];row['HOLDMaxAbsQ']=max(abs(x)for x in hold['CoordinateState']['q_dimensionless'])
        rows.append(row)
        passmap[case['CaseID']]=passed
        if not passed:failed.append(row)
        vectors[case['CaseID']]={'q':q,'p':p,'Q':Q,'p0':p0}
        bindings.append({k:e[k]for k in ['EvidencePath','EvidenceSHA256','RecordPath','RecordSHA256']})
    matrices={}
    for code,nominalspan in [('050',1e-4),('100',2e-4)]:
        columns=[];qcolumns=[];spans=[]
        for j in range(6):
            plusid='CTJ_A24_C%d_p%s'%(j+1,code);minusid='CTJ_A24_C%d_m%s'%(j+1,code)
            plus=vectors.get(plusid);minus=vectors.get(minusid)
            if plus is None or minus is None:break
            if not passmap[plusid] or not passmap[minusid]:
                rejected_columns.append({'Matrix':code,'ControlDOF':j+1,'Cases':[plusid,minusid]});break
            span=plus['q'][j]-minus['q'][j];assert abs(span-nominalspan)<=1e-10
            columns.append((plus['p']-minus['p'])/span);qcolumns.append((plus['Q']-minus['Q'])/span);spans.append(span)
        if len(columns)==6:
            K=np.column_stack(columns);S=np.column_stack(qcolumns);b=[0,1,2,3,5];Kbb=K[np.ix_(b,b)];sv=np.linalg.svd(Kbb,compute_uv=False)
            d=np.zeros((6,6));d[3:,3:]=.5*skew(plus['p0'][3:])
            matrices[code]={'K_P_Nmm':K.tolist(),'S_Q_Nmm':S.tolist(),'ActualCentralSpans':spans,
                'ComplementarySingularValues_Nmm':sv.tolist(),'ComplementaryCondition2':float(sv[0]/sv[-1]),
                'ComplementaryRegular':bool(sv[-1]/sv[0]>1e-10),
                'K_P_Schur_Nmm':float(K[4,4]-K[4,b]@np.linalg.solve(Kbb,K[b,4])),
                'SminusK_FirstOrderPrestressDifferenceRelative':norm(S-K-d)/max(norm(d),1.),
                'PrestressComparisonMeaning':'Leading differential identity only; finite-step/contact effects retained, not forced to zero.'}
    time_checks=[]
    time_ids=['CTJ_A24_MIX_p100','CTJ_A24_MIX_p100_dt100','CTJ_A24_MIX_p100_dt050']
    for coarse_id,fine_id in zip(time_ids[:-1],time_ids[1:]):
        if coarse_id in vectors and fine_id in vectors:
            x,y=vectors[coarse_id],vectors[fine_id]
            qe=norm(x['q']-y['q'])/max(norm(y['q']),1e-15)
            pe=norm((x['p']-x['p0'])-(y['p']-y['p0']))/max(norm(y['p']-y['p0']),1e-9)
            Qe=norm((x['Q']-x['p0'])-(y['Q']-y['p0']))/max(norm(y['Q']-y['p0']),1e-9)
            time_checks.append({'Coarse':coarse_id,'Fine':fine_id,'RelativeEndpointQcoordinateDifference':qe,
                'RelativePhysicalActionIncrementDifference':pe,'RelativeGeneralizedActionIncrementDifference':Qe,
                'Threshold':.005,'Passed':bool(max(qe,pe,Qe)<=.005 and passmap[coarse_id] and passmap[fine_id]),
                'Scope':'Endpoint comparison under temporal discretization changes.'})
    time_pass=len(time_checks)==2 and all(x['Passed']for x in time_checks)
    out=SOURCE/'04_results/local_fe/analysis_A';out.mkdir(parents=True,exist_ok=True)
    result={'CreatedUTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'CampaignSHA256':sha(cp),
        'CompletedWithEvidence':len(rows),'Pending':pending,'Failed':failed,'Passed':not pending and not failed and time_pass,
        'TimeRefinementChecks':time_checks,'TimeRefinementPassed':time_pass,'AnalysisCodeSHA256':sha(Path(__file__)),
        'Rows':rows,'CentralMatrices':matrices,'RejectedMatrixColumns':rejected_columns,'Bindings':bindings,
        'ControlMetadataPrecedence':'Frozen INP and campaign q, then actual q in extracted evidence. Inherited WeakRotationInput_rad is a stale pilot annotation; see metadata_errata_A.json.',
        'Scope':'Verification of saved responses for the same A24 geometry and shared double LOCK2 preload.'}
    save(out/'summary.json',result)
    if rows:
        fields=list(dict.fromkeys(k for r in rows for k in r))
        with (out/'case_summary.csv').open('w',newline='',encoding='utf-8-sig')as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    print(json.dumps({'Completed':len(rows),'Pending':len(pending),'Failed':len(failed),'Matrices':list(matrices)},indent=2))
if __name__=='__main__':main()

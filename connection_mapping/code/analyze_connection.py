"""Work-conjugate connection mapping and linear stub-reference calculations."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
import numpy as np
import json,csv,argparse
ROOT=Path(__file__).resolve().parents[1]
def skew(v):
    x,y,z=v
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
def rigid_shift(r):
    return np.block([[np.eye(3),-skew(r)],[np.zeros((3,3)),np.eye(3)]])
def relative_map(r):
    return np.block([[-np.eye(3),skew(r),np.eye(3),np.zeros((3,3))],[np.zeros((3,3)),-np.eye(3),np.zeros((3,3)),np.eye(3)]])
def normerr(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-30))
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    p=json.loads((ROOT/'inputs/connection_parameters.json').read_text())
    rows=list(csv.DictReader((ROOT/'inputs/port_matrices.csv').open(encoding='utf-8-sig')))
    matrices={}
    for row in rows:
        key=(row['Family'],row['Matrix']);K=matrices.setdefault(key,np.zeros((6,6)))
        K[int(row['OutputComponent'])-1,int(row['InputComponent'])-1]=float(row['K_Nmm'])
    stub=json.loads((ROOT/'inputs/stub_compliance.json').read_text())
    Cstub=np.array(stub[-1]['compliance']); L=p['length_scale_mm'];S=np.diag([1/L]*3+[1.]*3)
    B=relative_map([p['port_x_mm'],0,0]);T=S@B
    G=np.vstack([np.eye(6),rigid_shift([p['port_x_mm'],0,0])])
    R=np.array([[.36,-.48,.8],[.8,.60,0],[-.48,.64,.60]])
    J=np.kron(np.eye(2),R);J2=np.kron(np.eye(4),R)
    Trot=S@relative_map(R@np.array([p['port_x_mm'],0,0]))
    U=rigid_shift([p['stub_length_mm'],0,0])
    E=p['E_MPa'];D=p['diameter_mm'];t=p['wall_mm'];A=np.pi*t*(D-t);I=np.pi*(D**4-(D-2*t)**4)/64
    schur=lambda K:float(1/np.linalg.inv(K)[4,4])
    tests={};summary=[];matrixrows=[]
    for (fam,tag),K in matrices.items():
        K2=T.T@K@T;Cp=np.linalg.inv(S.T@K@S)
        Ccore=np.linalg.solve(U,Cp-Cstub)@np.linalg.inv(U.T);Kcore=np.linalg.inv(Ccore)
        recon=U@Ccore@U.T+Cstub
        Krot=J@K@J.T;K2rot=Trot.T@Krot@Trot
        z=np.sin(np.arange(1,13));dz=np.cos(np.arange(1,13)*.7);q=T@z;dq=T@dz;f=K2@z
        rigid=np.linalg.norm(K2@G)/max(np.linalg.norm(K2)*np.linalg.norm(G),1e-30)
        work=abs(dz@f-dq@(K@q))/max(abs(dz@f),abs(dq@(K@q)),1e-30)
        balance=np.r_[f[:3]+f[6:9],f[3:6]+f[9:12]+np.cross([p['port_x_mm'],0,0],f[6:9])]
        balanceerr=np.linalg.norm(balance)/max(np.linalg.norm(f),1e-30)
        reference_shift=normerr(recon,Cp)
        covariance=normerr(K2rot,J2@K2@J2.T)
        key=fam+'_'+tag
        tests[key]={'rigid_motion_residual':float(rigid),'virtual_work_relative_error':float(work),'force_moment_balance_relative_error':float(balanceerr),'coordinate_rotation_relative_error':covariance,'reference_reconstruction_relative_error':reference_shift,'positive_symmetric_part_min_eigenvalue':float(np.linalg.eigvalsh((K+K.T)/2)[0]),'core_reference_positive_symmetric_part_min_eigenvalue':float(np.linalg.eigvalsh(S@((Kcore+Kcore.T)/2)@S)[0])}
        summary.append({'family':fam,'matrix':tag,'constrained_Nmm':K[4,4],'relaxed_algebraic_Nmm':schur(K),'relaxed_over_constrained':schur(K)/K[4,4], 'stub_rotation_fraction':Cstub[4,4]/Cp[4,4], 'core_reference_relaxed_Nmm':schur(Kcore),'reference_stiffness_change_percent':100*(schur(Kcore)/schur(K)-1),'nonsymmetry_relative':normerr(K,K.T)})
        for i in range(12):
            for j in range(12):matrixrows.append({'family':fam,'matrix':tag,'row':i+1,'column':j+1,'two_sided_stiffness':K2[i,j]})
    Ipipe=np.pi*t*((D-t)/2)**3
    beamchecks={'E_MPa':E,'area_mm2':A,'annular_second_moment_mm4':I,'pipe_thin_wall_second_moment_mm4':Ipipe,'axial_analytic_mm_per_N':p['stub_length_mm']/(E*A),'rotation_pipe_analytic_rad_per_Nmm':p['stub_length_mm']/(E*Ipipe),'rotation_annular_analytic_rad_per_Nmm':p['stub_length_mm']/(E*I),'torsion_pipe_analytic_rad_per_Nmm':p['stub_length_mm']/(E/(2*(1+p['nu']))*2*Ipipe),'axial_relative_error':abs(Cstub[0,0]/(p['stub_length_mm']/(E*A))-1),'rotation_pipe_relative_error':abs(Cstub[4,4]/(p['stub_length_mm']/(E*Ipipe))-1),'pipe_vs_annular_rotation_relative_difference':abs(Cstub[4,4]/(p['stub_length_mm']/(E*I))-1),'mesh_relative_differences':[normerr(S@np.array(a['compliance'])@S.T,S@np.array(b['compliance'])@S.T) for a,b in zip(stub[:-1],stub[1:])], 'compliance_comparison_coordinates':'dimensionless q=[u/200,rotation], Q=[200F,M]','stub_reference_scope':'Unloaded linear elastic B31 beam with PIPE section'}
    mem=list(csv.DictReader((ROOT/'inputs/tower_members.csv').open(encoding='utf-8-sig')));m=next(x for x in mem if int(x['ElementID'])==5)
    EI=E*np.pi*(float(m['D_mm'])**4-(float(m['D_mm'])-2*float(m['T_mm']))**4)/64;d=4*EI/float(m['Length_mm'])
    for row in summary:row['representative_end_diagonal_Nmm']=d;row['constrained_theta_reference']=row['constrained_Nmm']/d;row['algebraic_relaxed_theta_reference']=row['relaxed_algebraic_Nmm']/d
    for name,rs in [('connection_summary',summary),('two_sided_matrices',matrixrows)]:
        with (out/f'{name}.csv').open('w',newline='',encoding='utf-8') as f:w=csv.DictWriter(f,fieldnames=rs[0]);w.writeheader();w.writerows(rs)
    (out/'mapping_checks.json').write_text(json.dumps({'matrices':tests,'stub_reference':beamchecks},indent=2),encoding='utf-8')
    assert max(max(v[k] for k in v if 'error' in k or 'residual' in k) for v in tests.values())<1e-11
    assert beamchecks['rotation_pipe_relative_error']<1e-6
    print(json.dumps({'matrices':len(summary),'A24_central_half':summary[0],'stub_checks':beamchecks},indent=2))
if __name__=='__main__':main()

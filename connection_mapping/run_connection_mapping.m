function results = run_connection_mapping(outputRoot)
% Work-conjugate two-sided mapping of a six-component CTJ tangent operator.
% Input translations use mm and rotations use rad. Forces use N and N mm.
root=fileparts(mfilename('fullpath')); inp=fullfile(root,'inputs');
if nargin<1||isempty(outputRoot),outputRoot=fullfile(root,'results');end
out=outputRoot;
if ~isfolder(out),mkdir(out);end
p=jsondecode(fileread(fullfile(inp,'connection_parameters.json')));
M=readtable(fullfile(inp,'port_matrices.csv'),TextType='string');
stub=jsondecode(fileread(fullfile(inp,'stub_compliance.json'))); Cstub=stub(end).compliance;
S=diag([ones(1,3)/p.length_scale_mm ones(1,3)]);
r=[p.port_x_mm;0;0];T=S*relmap(r);G=[eye(6);rigidshift(r)];
U=rigidshift([p.stub_length_mm;0;0]);
R=[.36 -.48 .8;.8 .60 0;-.48 .64 .60];J=kron(eye(2),R);J2=kron(eye(4),R);
Tr=S*relmap(R*r); names=unique(M(:,1:2),'rows','stable');rows=struct([]);kplot=zeros(6);vals=zeros(2,3);
tm=readtable(fullfile(inp,'tower_members.csv'));mem=tm(tm.ElementID==5,:);
I=pi*(mem.D_mm^4-(mem.D_mm-2*mem.T_mm)^4)/64;d=4*p.E_MPa*I/mem.Length_mm;
for n=1:height(names)
 a=M(M.Family==names.Family(n)&M.Matrix==names.Matrix(n),:);K=zeros(6);
 for k=1:height(a),K(a.OutputComponent(k),a.InputComponent(k))=a.K_Nmm(k);end
 K2=T'*K*T;Cp=inv(S'*K*S);Cc=U\(Cp-Cstub)/U';Kc=inv(Cc);Q=K2*sin((1:12)');
 z=sin((1:12)');dz=cos((1:12)'*.7);q=T*z;dq=T*dz;
 bal=[Q(1:3)+Q(7:9);Q(4:6)+Q(10:12)+cross(r,Q(7:9))];
 e=[norm(K2*G,'fro')/(norm(K2,'fro')*norm(G,'fro')),abs(dz'*Q-dq'*(K*q))/max(abs([dz'*Q,dq'*(K*q)])),norm(bal)/norm(Q),relerr(Tr'*(J*K*J')*Tr,J2*K2*J2'),relerr(U*Cc*U'+Cstub,Cp)];
 assert(max(e)<1e-11,'Work-conjugate mapping check failed');
 C=inv(K);sc=1/C(5,5);scc=1/Cc(5,5);
 rows(n).family=names.Family(n);rows(n).matrix=names.Matrix(n);rows(n).constrained_Nmm=K(5,5);
 rows(n).relaxed_algebraic_Nmm=sc;rows(n).core_reference_relaxed_Nmm=scc;
 rows(n).reference_stiffness_change_percent=100*(scc/sc-1);rows(n).max_mapping_error=max(e);
 rows(n).constrained_theta_reference=K(5,5)/d;rows(n).algebraic_relaxed_theta_reference=sc/d;
 if names.Matrix(n)=="central_half"
  id=1+(names.Family(n)=="A20MATCH");vals(id,:)=[K(5,5),sc,scc]/1e6;
  if id==1,kplot=K./sqrt(diag(K)*diag(K)');end
 end
end
results=struct2table(rows);writetable(results,fullfile(out,'connection_matlab.csv'));
Py=readtable(fullfile(root,'results','connection_summary.csv'),TextType='string');
err=0;fields={'constrained_Nmm','relaxed_algebraic_Nmm','core_reference_relaxed_Nmm','constrained_theta_reference','algebraic_relaxed_theta_reference'};
for n=1:height(results)
 j=find(Py.family==results.family(n)&Py.matrix==results.matrix(n));
 for k=1:numel(fields),a=results.(fields{k})(n);b=Py.(fields{k})(j);err=max(err,abs(a-b)/max(abs([a b])));end
end
assert(err<1e-10,'Independent Python result differs');
Ipipe=pi*p.wall_mm*((p.diameter_mm-p.wall_mm)/2)^3;
beamerror=abs(Cstub(5,5)/(p.stub_length_mm/(p.E_MPa*Ipipe))-1);
assert(beamerror<1e-6,'PIPE-section bending compliance mismatch');
mesherr=zeros(1,numel(stub)-1);
for k=1:numel(mesherr),mesherr(k)=relerr(S*stub(k).compliance*S',S*stub(k+1).compliance*S');end
env=struct('MATLAB',version,'matrix_count',height(results),'max_mapping_error',max(results.max_mapping_error),'python_relative_error',err,'pipe_compliance_error',beamerror,'scaled_mesh_compliance_difference',mesherr);
fid=fopen(fullfile(out,'matlab_execution.json'),'w');fwrite(fid,jsonencode(env,PrettyPrint=true));fclose(fid);
makefigure(out,kplot,vals);
disp(env)
end
function A=skew(r),A=[0 -r(3) r(2);r(3) 0 -r(1);-r(2) r(1) 0];end
function H=rigidshift(r),H=[eye(3) -skew(r);zeros(3) eye(3)];end
function B=relmap(r),B=[-eye(3) skew(r) eye(3) zeros(3);zeros(3) -eye(3) zeros(3) eye(3)];end
function v=relerr(a,b),v=norm(a-b,'fro')/max([norm(a,'fro') norm(b,'fro') realmin]);end
function makefigure(out,K,V)
f=figure(Visible='off',Color='w',Units='centimeters',Position=[2 2 18 7.3]);
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman');
tiledlayout(f,1,2,Padding='compact',TileSpacing='compact');
a=nexttile;hold(a,'on');axis(a,'equal');xlim(a,[.5 6.5]);ylim(a,[.5 6.5]);a.YDir='reverse';clim(a,[-1 1]);
c1=[.13 .30 .48];c2=[.80 .34 .14];white=[1 1 1];
cm=[c1+(white-c1).*linspace(0,1,128)';white+(c2-white).*linspace(0,1,128)'];colormap(a,cm);
for i=1:6,for j=1:6
 v=max(-1,min(1,K(i,j)));idx=1+round((v+1)*255/2);
 patch(a,j+[-.5 .5 .5 -.5],i+[-.5 -.5 .5 .5],cm(idx,:),EdgeColor='none');
 if abs(v)>.01
  if abs(v)>.55,tc='w';else,tc='k';end
  text(a,j,i,sprintf('%.4f',v),HorizontalAlignment='center',FontSize=7,Color=tc);
 end
end,end
xlabel(a,'Input component');ylabel(a,'Output component');xticks(a,1:6);yticks(a,1:6);
text(a,0,1.04,'(a)',Units='normalized',FontWeight='bold',FontSize=11,Clipping='off');
b=nexttile;h=bar(b,V);h(1).FaceColor=c1;h(2).FaceColor=[.0 .45 .70];h(3).FaceColor=[.90 .62 .0];
for k=1:3,h(k).EdgeColor='none';end
xticks(b,1:2);xticklabels(b,{'A24','A20MATCH'});ylabel(b,'Bending coefficient (MN mm/rad)');ylim(b,[0 800]);
legend(b,{'Constrained','Algebraic relaxation','Stub reference removed'},Location='northoutside',Box='off',FontSize=8);
text(b,0,1.04,'(b)',Units='normalized',FontWeight='bold',FontSize=11,Clipping='off');
set([a b],FontSize=9,LineWidth=.7,TickDir='out');b.YLabel.Rotation=90;a.YLabel.Rotation=90;
savefig(f,fullfile(out,'Figure_Connection_Mapping.fig'));
exportgraphics(f,fullfile(out,'Figure_Connection_Mapping.pdf'),ContentType='vector');
print(f,fullfile(out,'Figure_Connection_Mapping.svg'),'-dsvg');
print(f,fullfile(out,'Figure_Connection_Mapping.emf'),'-dmeta');
exportgraphics(f,fullfile(out,'Figure_Connection_Mapping.png'),Resolution=180);close(f);
end

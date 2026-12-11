function summary=run_tower_solver_benchmark(outputRoot,mode)
% Exact and remainder-bounded queries on the 56-port lattice tower.
arguments
 outputRoot (1,:) char=''
 mode (1,:) char {mustBeMember(mode,{'validation','timing','all'})}='validation'
end
root=fileparts(mfilename('fullpath'));
if isempty(outputRoot),outputRoot=fullfile(root,'results');end
if ~isfolder(outputRoot),mkdir(outputRoot);end
started=tic;t=build_tower(fullfile(root,'inputs'),'family');k=build_kernels(fullfile(root,'inputs','spectra_bins.csv'));
[states,names]=state_design(t);write_json(fullfile(outputRoot,'protocol.json'),struct('states',{names},'parameter_values',states,...
 'orders',0:6,'range_only_loads',[.8,1,1.2],'inherited_mean_states',[1,6,12],'inherited_mean_orders',[0,3,6],'inherited_mean_load',1,'material_points',size(t.a0,1),...
 'relative_interval_width_tolerance',.002,'timing_repeats',5,'timing_load',1,'timing_kernel','range_only',...
 'timing_scope','all material points, three unit-load solutions, relative end rotations, stress recovery and fatigue',...
 'query_states_are_related',true));
rows={};exactRows={};directions=t.dirs;maxforce=0;maxq=0;maxcoef=0;maxout=0;
if ~strcmp(mode,'timing')
for s=1:size(states,2)
 eta=states(:,s);[qr,dr]=query(t,eta,'port_exact',0);fr=recover(t,qr,dr);ar=coefficients(t,fr);
 for method={'condensed_direct','augmented_direct'}
  [q,d]=query(t,eta,method{1},0);f=recover(t,q,d);a=coefficients(t,f);
  eq=norm(q-qr,'fro')/norm(qr,'fro');ef=norm(f(:)-fr(:))/norm(fr(:));ea=norm(a-ar,'fro')/norm(ar,'fro');
  maxq=max(maxq,eq);maxforce=max(maxforce,ef);maxcoef=max(maxcoef,ea);
  exactRows(end+1,:)={names{s},method{1},eq,ef,ea};
 end
 for p=0:6
  [q,d,rho,fac,hn,bn]=query(t,eta,'port_neumann',p);f=recover(t,q,d);a=coefficients(t,f);
  e=abs((a-ar)*directions');bd=fac*hn*bn;
  excess=max(0,max(e-bd,[],'all'))/max(abs(ar*directions'),[],'all');maxout=max(maxout,excess);
  for meanFlag=[false,true]
   if meanFlag && ~(ismember(s,[1,6,12]) && ismember(p,[0,3,6])),continue;end
   tag='range_only';if meanFlag,tag='inherited_mean';end
   loads=[.8,1,1.2];if meanFlag,loads=1;end
   for load=loads
    J=pointvalue(t,k,load*ar,meanFlag);Jp=pointvalue(t,k,load*a,meanFlag);
    [L,U]=target_bounds(t,k,load*a,load*fac*hn,bn,meanFlag);
    violation=max([0,L-J,J-U]);maxout=max(maxout,violation/max(J,1e-30));
    rows(end+1,:)={names{s},tag,load,p,rho,J,Jp,abs(Jp-J)/J,L,U,(U-L)/J,excess,violation};
   end
  end
 end
 fprintf('Validated %s\n',names{s});
end
T=cell2table(rows,'VariableNames',{'State','Kernel','Load','Order','SpectralRadius','ExactTarget','ApproximateTarget','RelativeTargetError','LowerBound','UpperBound','RelativeBoundWidth','CoefficientExcess','TargetViolation'});
writetable(T,fullfile(outputRoot,'neumann_validation.csv'));
writetable(cell2table(exactRows,'VariableNames',{'State','Method','RelativeDisplacementError','RelativeForceError','RelativeCoefficientError'}),fullfile(outputRoot,'exact_solver_validation.csv'));
assert(max([maxq,maxforce,maxcoef])<1e-8 && maxout<1e-9,'Solver or remainder checks failed.');
end
if ~strcmp(mode,'validation')
methods={'condensed_direct','augmented_direct','port_exact','port_neumann_bounded'};cost={};
% Warm each full pathway before rotating the measured execution order.
for m=1:numel(methods),for s=1:size(states,2),timed_query(t,k,states(:,s),methods{m});end,end
for rep=1:5
 order=circshift(1:4,[0,rep-1]);
 for m=order
  for s=1:size(states,2)
   [parts,p,J,L,U]=timed_query(t,k,states(:,s),methods{m});
   cost(end+1,:)={methods{m},rep,names{s},parts(1),parts(2),parts(3),sum(parts),p,J,L,U};
  end
 end
end
C=cell2table(cost,'VariableNames',{'Method','Repeat','State','SolveSeconds','RecoverySeconds','FatigueSeconds','TotalSeconds','Order','Target','LowerBound','UpperBound'});
writetable(C,fullfile(outputRoot,'query_costs.csv'));
end
summary=struct('status','PASS','mode',mode,'matlab_version',version,'release',version('-release'),'computer',computer,...
 'model_assembly_seconds',t.assemblySeconds,'port_output_preparation_seconds',t.portPreparationSeconds,...
 'max_exact_displacement_relative_error',maxq,'max_exact_force_relative_error',maxforce,'max_exact_coefficient_relative_error',maxcoef,...
 'max_scaled_enclosure_violation',maxout,'states',numel(names),'full_material_points',size(t.a0,1),...
 'elapsed_seconds',toc(started),'code_sha256',sha256_file([mfilename('fullpath') '.m']));
if strcmp(mode,'timing')
 file='timing_summary.json';summary=rmfield(summary,{'max_exact_displacement_relative_error','max_exact_force_relative_error','max_exact_coefficient_relative_error','max_scaled_enclosure_violation'});
else,file='execution_summary.json';summary.target_comparisons=height(T);end
write_json(fullfile(outputRoot,file),summary);disp(summary);
end
function [states,names]=state_design(t)
n=t.nport;states=repmat(logspace(-1,1,5),n,1);names={'uniform_0p1','uniform_0p3162','uniform_1','uniform_3p1623','uniform_10'};
z=t.nodes(t.ports(:,3),3);x=t.nodes(t.ports(:,3),1);masks={z<=median(z),x>=0};labels={'height','east_west'};
pairs=[.1,10;.1,1;1,10];
for g=1:2
 for i=1:3
  for flip=0:1
   v=pairs(i,:);if flip,v=fliplr(v);end
   eta=ones(n,1)*v(2);eta(masks{g})=v(1);states(:,end+1)=eta;
   names{end+1}=sprintf('%s_pair%d_flip%d',labels{g},i,flip);
  end
 end
end
end
function [q,d,rho,fac,hn,bn]=query(t,eta,method,p)
rho=NaN;fac=0;hn=[];bn=[];
switch method
 case 'condensed_direct'
  A=t.K-sparse((t.Bp./(1+eta)')*t.Bp');q=scaled_solve(A,t.F);d=-(t.P'*q)./(t.ds.*(1+eta));
 case 'augmented_direct'
  A=[t.K,t.P;t.P',spdiags(t.ds.*(1+eta),0,t.nport,t.nport)];sol=scaled_solve(A,[t.F;zeros(t.nport,3)]);q=sol(1:size(t.K,1),:);d=sol(size(t.K,1)+1:end,:);
 case 'port_exact'
  A=diag(1+eta)-t.Cp;v=A\t.B3;q=t.u0+t.Z*v;d=-v./sqrt(t.ds);
 case 'port_neumann'
  w=1./sqrt(1+eta);S=(w.*t.Cp).*w';rho=max(eig((S+S')/2));
  term=w.*t.B3;y=term;for j=1:p,term=S*term;y=y+term;end
  v=w.*y;q=t.u0+t.Z*v;d=-v./sqrt(t.ds);fac=rho^(p+1)/(1-rho);
  hn=sqrt((t.h.^2)*(w.^2));bn=vecnorm((w.*t.B3)*t.dirs',2,1);
 otherwise,error('Unknown method');
end
end
function J=pointvalue(t,k,a,mn)
alpha=atan2(-a(:,1),a(:,2));v=hypot(a(:,1),a(:,2)).*cos(alpha-round(alpha/(pi/36))*(pi/36));
D=max(damage(k,v,t.cls,t.beta,1,mn),damage(k,-v,t.cls,t.beta,1,mn))+damage(k,a(:,3),t.cls,t.beta,2,mn);J=max(D);
end
function [L,U]=target_bounds(t,k,a,hn,bn,mn)
center=a*t.dirs';radius=hn*bn;lo=center-radius;hi=center+radius;
near=min(abs(lo(:,1:36)),abs(hi(:,1:36)));near(lo(:,1:36).*hi(:,1:36)<=0)=0;
far=max(abs(lo(:,1:36)),abs(hi(:,1:36)));lv=max(near,[],2);uv=max(far,[],2);
Dl=max(damage(k,lv,t.cls,t.beta,1,mn),damage(k,-lv,t.cls,t.beta,1,mn));
Du=max(damage(k,uv,t.cls,t.beta,1,mn),damage(k,-uv,t.cls,t.beta,1,mn));
l=lo(:,37);u=hi(:,37);near=max(l,min(u,0));Dl=Dl+damage(k,near,t.cls,t.beta,2,mn);
Du=Du+max(damage(k,l,t.cls,t.beta,2,mn),damage(k,u,t.cls,t.beta,2,mn));L=max(Dl);U=max(Du);
end
function [parts,p,J,L,U]=timed_query(t,k,eta,method)
parts=zeros(1,3);p=-1;L=NaN;U=NaN;
if strcmp(method,'port_neumann_bounded')
 tm=tic;w=1./sqrt(1+eta);S=(w.*t.Cp).*w';rho=max(eig((S+S')/2));
 hn=sqrt((t.h.^2)*(w.^2));bn=vecnorm((w.*t.B3)*t.dirs',2,1);term=w.*t.B3;y=zeros(size(term));parts(1)=toc(tm);
 for p=0:6
  tm=tic;if p>0,term=S*term;end;y=y+term;v=w.*y;q=t.u0+t.Z*v;d=-v./sqrt(t.ds);fac=rho^(p+1)/(1-rho);parts(1)=parts(1)+toc(tm);
  tm=tic;f=recover(t,q,d);a=coefficients(t,f);parts(2)=parts(2)+toc(tm);
  tm=tic;[L,U]=target_bounds(t,k,a,fac*hn,bn,false);parts(3)=parts(3)+toc(tm);
  if L>0 && U-L<=.002*L,break;end
 end
 J=(L+U)/2;assert(L>0 && U-L<=.002*L,'Order budget insufficient.');
else
 tm=tic;[q,d]=query(t,eta,method,0);parts(1)=toc(tm);
 tm=tic;f=recover(t,q,d);a=coefficients(t,f);parts(2)=toc(tm);
 tm=tic;J=pointvalue(t,k,a,false);parts(3)=toc(tm);L=J;U=J;
end
end

function t=build_tower(inputs,scenario)
buildTimer=tic;t.inputs=inputs;t.scenario=scenario;t.p=jsondecode(fileread(fullfile(inputs,'model_parameters.json')));
n=readmatrix(fullfile(inputs,'nodes.csv'));t.nodes=n(:,2:4);t.mem=readtable(fullfile(inputs,'members.csv'));
t.nd=6*size(t.nodes,1);t.ne=height(t.mem);
fixed=reshape((6*(t.p.BaseNodes(:)-1)+(1:6))',[],1);
slave=reshape((6*(t.p.TopSlaveNodes(:)-1)+(1:6))',[],1);
indep=setdiff((1:t.nd)',[fixed;slave]);t.C=sparse(indep,1:numel(indep),1,t.nd,numel(indep));
md=6*(t.p.MasterNode-1)+(1:6);[~,cols]=ismember(md,indep);
for j=t.p.TopSlaveNodes(:)'
    r=t.nodes(j,:)-t.nodes(t.p.MasterNode,:);S=[0,-r(3),r(2);r(3),0,-r(1);-r(2),r(1),0];
    t.C(6*(j-1)+(1:6),cols)=[eye(3),-S;zeros(3),eye(3)];
end
t.elements=cell(t.ne,1);K=sparse(t.nd,t.nd);
for e=1:t.ne
    ni=t.mem.NodeI(e);nj=t.mem.NodeJ(e);v=t.nodes(nj,:)-t.nodes(ni,:);L=norm(v);ex=v/L;
    ref=[0,0,1];if abs(ex(3))>.95,ref=[1,0,0];end
    ey=cross(ref,ex);ey=ey/norm(ey);ez=cross(ex,ey);R=[ex;ey;ez];T=kron(eye(4),R);
    d=t.mem.D_mm(e);th=t.mem.T_mm(e);A=pi*th*(d-th);I=pi/64*(d^4-(d-2*th)^4);
    kl=frame_stiffness(t.p.E,t.p.G,A,I,L);ix=[6*(ni-1)+(1:6),6*(nj-1)+(1:6)];
    K(ix,ix)=K(ix,ix)+T'*kl*T;
    t.elements{e}=struct('ix',ix,'T',T,'k',kl,'A',A,'I',I,'W',2*I/d,'L',L);
end
t.Kfull=K;t.K=t.C'*K*t.C;t.F6=sparse(md,1:6,1,t.nd,6);t.Fr6=t.C'*t.F6;
t.q6=scaled_solve(t.K,t.Fr6);t.u6=t.C*t.q6;t.F=t.Fr6(:,4:6);t.u0=t.q6(:,4:6);
ports=zeros(0,3);
if strcmp(scenario,'single')
    ports=[t.p.SpringElementID,t.p.SpringLocalDOF,t.mem.NodeJ(t.p.SpringElementID)];
else
    for e=1:t.ne
        if t.mem.MemberClass(e)~=3,continue;end
        ni=t.mem.NodeI(e);nj=t.mem.NodeJ(e);
        if min(t.nodes([ni,nj],3))>=t.p.Hlattice_mm-1e-6,continue;end
        endj=norm(t.nodes(nj,1:2))>norm(t.nodes(ni,1:2));r=6*endj+6;
        if endj,ncol=nj;else,ncol=ni;end
        ports(end+1,:)=[e,r,ncol];
    end
    assert(size(ports,1)==56);[~,~,gi]=unique(t.nodes(ports(:,3),3));assert(all(accumarray(gi,1)==8));
end
t.ports=ports;t.nport=size(ports,1);P=zeros(size(t.K,1),t.nport);t.ds=zeros(t.nport,1);
for j=1:t.nport
    el=t.elements{ports(j,1)};r=ports(j,2);pg=zeros(t.nd,1);pg(el.ix)=el.T'*el.k(:,r);
    P(:,j)=t.C'*pg;t.ds(j)=el.k(r,r);
end
t.assemblySeconds=toc(buildTimer);portTimer=tic;t.P=sparse(P);t.Bp=P./sqrt(t.ds)';t.Z=scaled_solve(t.K,t.Bp);Cp=t.Bp'*t.Z;Cp=(Cp+Cp')/2;
[t.Q,M]=eig(Cp,'vector');[t.mu,ord]=sort(M);t.Q=t.Q(:,ord);t.B3=t.Bp'*t.u0;t.QB=t.Q'*t.B3;
assert(max(t.mu)<1,'Release pole: theta domain is not admissible.');
t.f0=recover(t,t.u0,zeros(t.nport,3));hforces=recover(t,t.Z,-diag(1./sqrt(t.ds)));
t.a0=coefficients(t,t.f0);h=coefficients(t,hforces);t.h=h;t.Cp=Cp;t.hq=h*t.Q;t.hnorm=vecnorm(h,2,2);t.portPreparationSeconds=toc(portTimer);
phi=(0:1.25:358.75)';t.cls=repelem(t.mem.MemberClass,2*numel(phi));
t.beta=repelem(1.265*max(1,(t.mem.T_mm/25).^.25),2*numel(phi));
t.meta=[repelem((1:t.ne)',2*numel(phi)),repmat(repelem([1;2],numel(phi)),t.ne,1),repmat(phi,2*t.ne,1)];
angle=deg2rad((0:5:175)');t.dirs=[-sin(angle),cos(angle),zeros(36,1);0,0,1];
end

function k=frame_stiffness(E,G,A,I,L)
k=zeros(12);k([1,7],[1,7])=E*A/L*[1,-1;-1,1];k([4,10],[4,10])=2*G*I/L*[1,-1;-1,1];
a=12*E*I/L^3;b=6*E*I/L^2;c=4*E*I/L;d=2*E*I/L;
q=[a,b,-a,b;b,c,-b,d;-a,-b,a,-b;b,d,-b,c];k([2,6,8,12],[2,6,8,12])=q;
s=diag([1,-1,1,-1]);k([3,5,9,11],[3,5,9,11])=s*q*s;
end

function x=scaled_solve(K,F)
s=1./sqrt(diag(K));S=spdiags(s,0,numel(s),numel(s));A=S*K*S;
L=chol(A,'lower');x=S*(L'\(L\(S*F)));
end

function f=recover(t,q,delta)
u=t.C*q;f=zeros(t.ne,12,size(q,2));
for e=1:t.ne
    el=t.elements{e};v=el.T*u(el.ix,:);j=find(t.ports(:,1)==e);
    if ~isempty(j),assert(numel(j)==1);v(t.ports(j,2),:)=v(t.ports(j,2),:)+delta(j,:);end
    f(e,:,:)=reshape(el.k*v,1,12,size(q,2));
end
end

function a=coefficients(t,f)
phi=deg2rad((0:1.25:358.75)');np=numel(phi);nc=size(f,3);a=zeros(t.ne*2*np,nc);
for e=1:t.ne
    el=t.elements{e};
    for en=0:1
        ff=reshape(f(e,6*en+[1,5,6],:),3,nc);ix=(e-1)*2*np+en*np+(1:np);
        a(ix,:)=(2*en-1)*(ff(1,:)/el.A+sin(phi)*ff(2,:)/el.W-cos(phi)*ff(3,:)/el.W);
    end
end
end

function k=build_kernels(file)
T=readtable(file,'TextType','string');k.spec=cell(2,1);k.groups=cell(2,2);
names=["My","Mz"];
for ch=1:2
    sel=T.Channel==names(ch);a=[T.Mean_Nmm(sel),T.Range_Nmm(sel),T.Count(sel)];k.spec{ch}=a;
    for mn=0:1
        m=zeros(size(a,1),1);if mn,m=a(:,1);end
        um=unique(m);groups=cell(numel(um),1);
        for j=1:numel(um)
            ix=m==um(j);[r,~,gi]=unique(a(ix,2)/1e10);nn=accumarray(gi,a(ix,3));
            groups{j}=struct('m',um(j),'r',r,'lo',[0;cumsum(nn.*r.^5)],'hi',[flipud(cumsum(flipud(nn.*r.^3)));0]);
        end
        k.groups{ch,mn+1}=groups;
    end
end
end

function D=damage(k,a,cls,beta,ch,mn)
a=a(:);a1=ones(size(a))*10^11.261;a2=ones(size(a))*10^14.101;
a1(cls==1)=10^11.855;a2(cls==1)=10^15.091;knee=sqrt(a2./a1);fac=knee.^3./a1;
v=beta.*abs(a)*1e10./knee;D=zeros(size(a));gr=k.groups{ch,mn+1};
for j=1:numel(gr)
    g=gr{j};den=1-max(a*g.m/345,0);assert(all(den>0),'Correction pole in coefficient set.');
    z=v./den;threshold=1./z;ix=discretize(threshold,[-Inf;g.r;Inf]);
    D=D+fac.*(z.^5.*g.lo(ix)+z.^3.*g.hi(ix));
end
end

function write_json(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(data,'PrettyPrint',true));
end

function hash=sha256_file(path)
fid=fopen(path,'rb');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));data=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(data);hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

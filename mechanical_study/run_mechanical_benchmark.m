function summary=run_mechanical_benchmark(scenario,mode,outputRoot)
arguments
    scenario (1,:) char {mustBeMember(scenario,{'single','family'})}='family'
    mode (1,:) char {mustBeMember(mode,{'modules','smoke','formal'})}='modules'
    outputRoot (1,:) char=''
end
root=fileparts(mfilename('fullpath'));
if isempty(outputRoot),outputRoot=fullfile(root,'runs',['matlab_' scenario '_' mode]);end
assert(~isfolder(outputRoot),'Output already exists: preserve previous execution.');mkdir(outputRoot);
started=tic;build=tic;t=build_tower(fullfile(root,'inputs'),scenario);buildSeconds=toc(build);
k=build_kernels(fullfile(root,'inputs','spectra_bins.csv'));
checks=module_checks(t,k);write_json(fullfile(outputRoot,'mechanical_checks.json'),checks);
assert(checks.passed,'Mechanical module checks failed.');
summary=struct('status','PASS','scenario',scenario,'mode',mode,'matlab_version',version,...
    'matlab_release',version('-release'),'computer',computer,'base_license_available',license('test','MATLAB'),...
    'construction_seconds',buildSeconds,'physical_calibration',false,'new_contact_solutions',false,...
    'new_linear_beam_solutions',true,'mechanical',checks);
if strcmp(scenario,'family'),proto='protocol_family.json';else,proto='protocol_single.json';end
summary.protocol_sha256=sha256_file(fullfile(root,proto));
summary.code_sha256=sha256_file([mfilename('fullpath') '.m']);
files=dir(fullfile(root,'inputs','*'));files=files(~[files.isdir]);inputHashes=cell(numel(files),1);
for j=1:numel(files),inputHashes{j}=struct('file',files(j).name,'sha256',sha256_file(fullfile(files(j).folder,files(j).name)));end
summary.input_sha256=inputHashes;
if ~strcmp(mode,'modules')
    summary.formal=run_formal(t,k,mode,outputRoot);
    summary.cost=timing_checks(t,outputRoot);
end
summary.seconds=toc(started);write_json(fullfile(outputRoot,'run_summary.json'),summary);
fprintf('PASS %s %s %.6g seconds\n',scenario,mode,summary.seconds);
end
function t=build_tower(inputs,scenario)
t.inputs=inputs;t.scenario=scenario;t.p=jsondecode(fileread(fullfile(inputs,'model_parameters.json')));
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
t.P=sparse(P);t.Bp=P./sqrt(t.ds)';t.Z=scaled_solve(t.K,t.Bp);Cp=t.Bp'*t.Z;Cp=(Cp+Cp')/2;
[t.Q,M]=eig(Cp,'vector');[t.mu,ord]=sort(M);t.Q=t.Q(:,ord);t.B3=t.Bp'*t.u0;t.QB=t.Q'*t.B3;
assert(max(t.mu)<1,'Release pole: theta domain is not admissible.');
t.f0=recover(t,t.u0,zeros(t.nport,3));hforces=recover(t,t.Z,-diag(1./sqrt(t.ds)));
t.a0=coefficients(t,t.f0);h=coefficients(t,hforces);t.hq=h*t.Q;t.hnorm=vecnorm(h,2,2);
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
function [q,d,f]=analytic(t,theta)
v=t.Q*(t.QB./(1+theta-t.mu));q=t.u0+t.Z*v;d=-v./sqrt(t.ds);f=recover(t,q,d);
end
function [q,d,f]=direct(t,theta,aug)
if aug
    A=[t.K,t.P;t.P',spdiags(t.ds*(1+theta),0,t.nport,t.nport)];
    sol=scaled_solve(A,[t.F;zeros(t.nport,3)]);q=sol(1:size(t.K,1),:);d=sol(size(t.K,1)+1:end,:);
else
    A=t.K-sparse(t.Bp*t.Bp')/(1+theta);q=scaled_solve(A,t.F);d=-(t.P'*q)./(t.ds*(1+theta));
end
f=recover(t,q,d);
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
function D=dense_damage(k,a,cls,beta,ch,mn)
s=k.spec{ch};den=ones(numel(a),size(s,1));if mn,den=1-max(a*s(:,1)'/345,0);end
x=beta.*abs(a).*s(:,2)'./den;a1=ones(size(a))*10^11.261;a2=ones(size(a))*10^14.101;
a1(cls==1)=10^11.855;a2(cls==1)=10^15.091;low=x<sqrt(a2./a1);
z=x.^5./a2;other=x.^3./a1;z(~low)=other(~low);D=z*s(:,3);
end
function g=target(t,load,mn)
g=struct('a0',t.a0*load,'hq',t.hq,'hnorm',t.hnorm,'QB',t.QB*load,'B3',t.B3*load,...
    'mu',t.mu,'dirs',t.dirs,'cls',t.cls,'beta',t.beta,'meta',t.meta,'mean',mn,'load',load);
end
function D=gvalue(g,k,v)
D=max(damage(k,v,g.cls,g.beta,1,g.mean),damage(k,-v,g.cls,g.beta,1,g.mean));
end
function [value,meta]=point(g,k,theta)
a=g.a0+g.hq*(g.QB./(1+theta-g.mu));alpha=atan2(-a(:,1),a(:,2));
v=hypot(a(:,1),a(:,2)).*cos(alpha-round(alpha/(pi/36))*(pi/36));
D=gvalue(g,k,v)+damage(k,a(:,3),g.cls,g.beta,2,g.mean);[value,i]=max(D);meta=g.meta(i,:);
end
function [lo,hi]=coefficient_intervals(g,l,u)
rl=1./(1+l-g.mu);ru=1./(1+u-g.mu);delta=rl-ru;
av=g.a0+g.hq*(g.QB.*((rl+ru)/2));hv=sqrt(max(g.hq.^2*delta,0));qb=g.QB*g.dirs';
bv=sqrt(max(sum(qb.^2.*delta,1),0));center=av*g.dirs';radius=.5*hv*bv;lo=center-radius;hi=center+radius;
c=(l+u)/2;h=(u-l)/2;rc=1./(1+c-g.mu);
ac=(g.a0+g.hq*(g.QB.*rc))*g.dirs';der=(-g.hq*(g.QB.*rc.^2))*g.dirs';
M=g.hnorm*vecnorm(g.B3*g.dirs',2,1)/(1+l-max(g.mu))^3;
radius=abs(der)*h+M*h^2;lo=max(lo,ac-radius);hi=min(hi,ac+radius);
mono=(der-2*M*h>=0)|(der+2*M*h<=0);
al=(g.a0+g.hq*(g.QB.*rl))*g.dirs';au=(g.a0+g.hq*(g.QB.*ru))*g.dirs';
mi=min(al,au);ma=max(al,au);lo(mono)=mi(mono);hi(mono)=ma(mono);
assert(all(lo<=hi+1e-22,'all'),'Numerically inconsistent interval intersection.');
end
function [L,U,low,up]=bounds(g,k,l,u)
[lo,hi]=coefficient_intervals(g,l,u);near=min(abs(lo(:,1:36)),abs(hi(:,1:36)));near(lo(:,1:36).*hi(:,1:36)<=0)=0;
far=max(abs(lo(:,1:36)),abs(hi(:,1:36)));lmy=gvalue(g,k,max(near,[],2));umy=gvalue(g,k,max(far,[],2));
l=lo(:,37);u=hi(:,37);n=max(l,min(u,0));f=u;f(u<=0)=l(u<=0);
lmz=damage(k,n,g.cls,g.beta,2,g.mean);umz=damage(k,f,g.cls,g.beta,2,g.mean);
crossing=l<0 & u>0;
if any(crossing),umz(crossing)=max(umz(crossing),damage(k,l(crossing),g.cls(crossing),g.beta(crossing),2,g.mean));end
low=lmy+lmz;up=umy+umz;L=max(low);U=max(up);
end
function [g,box]=prune(g,k)
[L,U,~,up]=bounds(g,k,.1,10);keep=up>=L*(1-1e-13);box=[L,U,numel(keep),sum(keep)];
names={'a0','hq','hnorm','cls','beta','meta'};
for j=1:numel(names),g.(names{j})=g.(names{j})(keep,:);end
end
function out=module_checks(t,k)
names={'baseline_unit_displacements','baseline_unit_forces','low_rank_vs_condensed_displacements',...
    'low_rank_vs_condensed_forces','low_rank_vs_augmented','scaled_equilibrium',...
    'spring_action_reaction_normalized','coefficient_map_vs_recovery','grouped_kernel_vs_direct_bins',...
    'coefficient_enclosure_scaled_excess'};
v=zeros(numel(names),1);base=readmatrix(fullfile(t.inputs,'baseline_unit_displacements.csv'));v(1)=relative(t.u6,base);
raw=readmatrix(fullfile(t.inputs,'baseline_local_forces.csv'));basef=permute(reshape(raw,[12,t.ne,3]),[2,1,3]);v(2)=relative(t.f0,basef);
g=target(t,1,false);[lo,hi]=coefficient_intervals(g,.1,10);grid=[0,logspace(-1,1,17)];
for theta=grid
    [q,d,f]=analytic(t,theta);[qd,~,fd]=direct(t,theta,false);[qa,~,fa]=direct(t,theta,true);
    v(3)=max(v(3),relative(q,qd));v(4)=max(v(4),relative(f,fd));v(5)=max([v(5),relative(q,qa),relative(f,fa)]);
    A=t.K-sparse(t.Bp*t.Bp')/(1+theta);s=1./sqrt(diag(A));v(6)=max(v(6),norm((A*q-t.F).*s,'fro')/norm(t.F.*s,'fro'));
    beam=zeros(t.nport,3);ref=beam;
    for j=1:t.nport,beam(j,:)=reshape(f(t.ports(j,1),t.ports(j,2),:),1,3);ref(j,:)=reshape(t.f0(t.ports(j,1),t.ports(j,2),:),1,3);end
    v(7)=max(v(7),norm(beam+t.ds.*theta.*d,'fro')/max(norm(ref,'fro'),1e-30));
    ac=t.a0+t.hq*(t.QB./(1+theta-t.mu));v(8)=max(v(8),relative(ac,coefficients(t,fd)));
    if theta>=.1 && theta<=10,val=ac*t.dirs';v(10)=max(v(10),max([0;lo(:)-val(:);val(:)-hi(:)])/max(abs(val),[],'all'));end
end
aa=linspace(-4e-10,4e-10,81)';cls=ones(81,1);cls(2:2:end)=3;beta=ones(81,1)*1.265;
for mn=0:1
    for ch=1:2,x=damage(k,aa,cls,beta,ch,mn);y=dense_damage(k,aa,cls,beta,ch,mn);v(9)=max(v(9),relative(x,y));end
end
records=repmat(struct('name','','value',0,'tolerance',1e-8,'passed',false),numel(v),1);
tolerances=ones(size(v))*1e-8;tolerances(9)=1e-10;tolerances(10)=1e-9;
for j=1:numel(v),records(j)=struct('name',names{j},'value',v(j),'tolerance',tolerances(j),'passed',v(j)<=tolerances(j));end
out=struct('passed',all([records.passed]),'checks',records,'port_count',t.nport,...
    'maximum_normalized_port_eigenvalue',max(t.mu),'pole_margin',1-max(t.mu),'port_selection',t.ports,...
    'stiffness_scales_Nmm_per_rad',t.ds,'full_dof',t.nd,'reduced_dof',size(t.K,1));
end
function brief=run_formal(t,k,mode,out)
smoke=strcmp(mode,'smoke');means=[false,true];loads=[.8,1,1.2];if smoke,means=false;loads=1;end
curves={};enclosures={};brief={};theta=logspace(-1,1,17);
headers={'Kernel','LoadMultiplier','Segments','OuterLower','AttainedMinUpper','AttainedMaxLower','OuterUpper',...
    'MinEndpointGap','MaxEndpointGap','UnsegmentedWidth','SegmentedWidth','WidthReductionPercent','Decision',...
    'AllRegisteredPoints','RetainedPotentialCriticalPoints'};
for mn=means
    for load=loads
        started=tic;g=target(t,load,mn);[g,box]=prune(g,k);tag='range_only';if mn,tag='inherited_mean';end
        sampleTheta=theta;sampleVal=zeros(size(theta));
        for j=1:numel(theta)
            [value,meta]=point(g,k,theta(j));sampleVal(j)=value;decision='pass';if value>.8,decision='fail';end
            curves(end+1,:)={tag,load,theta(j),value,meta(1),meta(2),meta(3),decision};
        end
        for n=[1,2,4,8,16,32,64]
            if strcmp(t.scenario,'single')
                w=linspace(1/(1+10-t.mu),1/(1+.1-t.mu),n+1);edges=sort(1./w-1+t.mu);
            else,edges=linspace(.1,10,n+1);end
            lower=zeros(n,1);upper=lower;
            for j=1:n,[lower(j),upper(j)]=bounds(g,k,edges(j),edges(j+1));end
            extra=setdiff(edges,sampleTheta);
            for th=extra,sampleVal(end+1)=point(g,k,th);end
            sampleTheta=[sampleTheta,extra];L=min(lower);U=max(upper);m=min(sampleVal);M=max(sampleVal);
            decision='unresolved';if U<=.8,decision='all_pass';elseif L>.8,decision='all_fail';end
            row={tag,load,n,L,m,M,U,m-L,U-M,box(2)-box(1),U-L,100*(1-(U-L)/(box(2)-box(1))),decision,box(3),box(4)};
            enclosures(end+1,:)=row;
            fprintf('%s load=%.2f segments=%d [%.12g, %.12g] gap=%.6g\n',tag,load,n,L,U,max(m-L,U-M));
            if max(m-L,U-M)<=max(1e-6,1e-3*max(abs([m,M]))) || smoke,break;end
        end
        brief(end+1,:)=[row,{toc(started)}];
    end
end
writetable(cell2table(curves,'VariableNames',{'Kernel','LoadMultiplier','Theta','J','CriticalElement','CriticalEnd','CriticalPhi_deg','Decision'}),fullfile(out,'parameter_curves.csv'));
writetable(cell2table(enclosures,'VariableNames',headers),fullfile(out,'parameter_enclosures.csv'));
writetable(cell2table(brief,'VariableNames',[headers,{'Seconds'}]),fullfile(out,'formal_summary.csv'));
brief=table2struct(cell2table(brief,'VariableNames',[headers,{'Seconds'}]));
end
function result=timing_checks(t,out)
grid=logspace(-1,1,17);methods={'low_rank_reuse','sparse_condensed_direct','sparse_augmented_direct'};rows={};
for m=1:3,for theta=grid,[q,d]=cost_solve(t,theta,m);recover(t,q,d);end,end
for repeat=1:5
    for m=1:3
        solveSeconds=0;recoverySeconds=0;maxerr=0;
        for theta=grid
            started=tic;[q,d]=cost_solve(t,theta,m);solveSeconds=solveSeconds+toc(started);
            started=tic;f=recover(t,q,d);recoverySeconds=recoverySeconds+toc(started);
            [qr,~,fr]=analytic(t,theta);maxerr=max([maxerr,relative(q,qr),relative(f,fr)]);
        end
        rows(end+1,:)={methods{m},repeat,numel(grid),solveSeconds,recoverySeconds,solveSeconds+recoverySeconds,maxerr};
    end
end
T=cell2table(rows,'VariableNames',{'Method','Repeat','Queries','SolveSeconds','RecoverySeconds','TotalSeconds','MaximumRelativeDiscrepancy'});
writetable(T,fullfile(out,'structural_cost.csv'));result=struct('repeats',5,'queries_per_repeat',17,...
    'same_outputs','three unit-load displacement and element end-force fields',...
    'timing_scope','structural query; excludes validation, shared preparation and fatigue',...
    'direct_solver','scaled sparse Cholesky','warmup','one untimed 17-query batch per method','end_to_end_speedup_claim',false);
end
function [q,d]=cost_solve(t,theta,method)
if method==1
    v=t.Q*(t.QB./(1+theta-t.mu));q=t.u0+t.Z*v;d=-v./sqrt(t.ds);
elseif method==2
    A=t.K-sparse(t.Bp*t.Bp')/(1+theta);q=scaled_solve(A,t.F);d=-(t.P'*q)./(t.ds*(1+theta));
else
    A=[t.K,t.P;t.P',spdiags(t.ds*(1+theta),0,t.nport,t.nport)];sol=scaled_solve(A,[t.F;zeros(t.nport,3)]);
    q=sol(1:size(t.K,1),:);d=sol(size(t.K,1)+1:end,:);
end
end
function x=relative(a,b),x=norm(a(:)-b(:))/max(norm(b(:)),1e-30);end
function write_json(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(data,'PrettyPrint',true));
end
function hash=sha256_file(path)
fid=fopen(path,'rb');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));data=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(data);hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

function summary=run_matched_benchmark(mode,outputRoot)
arguments
mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
outputRoot (1,:) char=''
end
root=fileparts(mfilename('fullpath'));if isempty(outputRoot),outputRoot=fullfile(root,'runs',['matlab_' mode]);end
assert(~isfolder(outputRoot));mkdir(outputRoot);started=tic;maxNumCompThreads(1);
st=tic;t=build_tower(fullfile(root,'inputs'),'family');k=build_kernels(fullfile(root,'inputs','spectra_bins.csv'));buildSeconds=toc(st);
scenarios=[0,1;0,1.075;0,1.08;1,1;1,1.075;1,1.08];budgets=[1,2,4,8,16,32,64];repeats=3;
if strcmp(mode,'smoke'),scenarios=scenarios(1,:);budgets=[1,4];repeats=1;end
methods={'endpoint_estimate','taylor_certified','derivative_endpoint_certified','hybrid'};
st=tic;keep=false(size(t.a0,1),1);pruning=zeros(size(scenarios,1),5);allupper=zeros(size(t.a0,1),size(scenarios,1));
for s=1:size(scenarios,1)
g=target(t,scenarios(s,2),logical(scenarios(s,1)));[lo,hi]=coefficient_intervals(g,.1,10);[L,U,ll,uu]=bm_propagate(g,k,lo,hi);keep=keep|(uu>=L*(1-1e-13));allupper(:,s)=uu;pruning(s,1:4)=[scenarios(s,:),L,U];
end
pruning(:,5)=pruning(:,3)-max(allupper(~keep,:),[],1)';assert(all(pruning(:,5)>0));pruningSeconds=toc(st);
writetable(array2table(pruning,'VariableNames',{'Mean','Load','Lower','Upper','OmissionMargin'}),fullfile(outputRoot,'pruning.csv'));
meta=t.meta(keep,:);writetable(table(find(keep),meta(:,1),meta(:,2),meta(:,3),'VariableNames',{'PointID','ElementID','End','Phi_deg'}),fullfile(outputRoot,'retained_points.csv'));
xis=unique(round([logspace(-1,1,17),linspace(.1,10,129)],12));rows=[];timings=[];refs=[];spots=[];
for s=1:size(scenarios,1)
mnflag=logical(scenarios(s,1));load=scenarios(s,2);g=target(t,load,mnflag);tag='range_only';if mnflag,tag='inherited_mean';end
full=zeros(3,1);sampleXi=[.1,1,10];for j=1:3,full(j)=point(g,k,sampleXi(j));end
names={'a0','hq','hnorm','cls','beta','meta'};for j=1:numel(names),g.(names{j})=g.(names{j})(keep,:);end
values=zeros(numel(xis),1);for j=1:numel(xis),values(j)=point(g,k,xis(j));refs=[refs struct('Kernel',tag,'Load',load,'Xi',xis(j),'J',values(j))];end
mn=min(values);mx=max(values);
for j=1:3,v=point(g,k,sampleXi(j));assert(abs(v-full(j))<1e-10);spots=[spots struct('Kernel',tag,'Load',load,'Xi',sampleXi(j),'FullTarget',full(j),'RetainedTarget',v,'Difference',abs(v-full(j)))];end
for n=budgets
res=zeros(4,7);
for m=1:4
res(m,:)=bm_run(g,k,n,methods{m},true);
if m>1,assert(res(m,7)==0 && res(m,1)<=mn+1e-10 && res(m,2)>=mx-1e-10);end
end
tt=zeros(repeats,4,3);
for rep=1:repeats
for j=1:4
m=mod(j-1+rep-1,4)+1;v=bm_run(g,k,n,methods{m},false);tt(rep,m,:)=[v(3),v(4),v(3)+v(4)];
timings=[timings struct('Kernel',tag,'Load',load,'Segments',n,'Method',methods{m},'Repeat',rep,'CoefficientSeconds',v(3),'FatigueSeconds',v(4),'TotalSeconds',v(3)+v(4))];
end
end
for m=1:4
v=res(m,:);tm=reshape(tt(:,m,:),repeats,3);status='analytic_enclosure';if m==1,status='estimate';end
rows=[rows struct('Kernel',tag,'Load',load,'Segments',n,'Method',methods{m},'Lower',v(1),'Upper',v(2),'Width',v(2)-v(1),'AttainedMin',mn,'AttainedMax',mx,'TargetCoverageExcess',max([v(1)-mn,mx-v(2),0]),'SampleCoefficientExcess',v(6),'CoefficientViolationCount',v(7),'CertifiedFraction',v(5),'Decision',bm_decide(v(1),v(2)),'BoundStatus',status,'CoefficientSecondsMedian',median(tm(:,1)),'FatigueSecondsMedian',median(tm(:,2)),'TotalSecondsMedian',median(tm(:,3)),'TotalSecondsMin',min(tm(:,3)),'TotalSecondsMax',max(tm(:,3)),'Points',sum(keep))];
end
fprintf('%s %.3f %d complete\n',tag,load,n);
end
end
writetable(struct2table(rows),fullfile(outputRoot,'comparison.csv'));writetable(struct2table(timings),fullfile(outputRoot,'timing_repeats.csv'));writetable(struct2table(refs),fullfile(outputRoot,'attained_reference.csv'));writetable(struct2table(spots),fullfile(outputRoot,'full_grid_checks.csv'));
summary=struct('status','PASS','mode',mode,'matlab_version',version,'release',version('-release'),'computer',computer,'build_seconds',buildSeconds,'pruning_seconds',pruningSeconds,'full_points',numel(keep),'retained_points',sum(keep),'attained_parameters',numel(xis),'rows',numel(rows),'total_seconds',toc(started),'source_sha256',sha256_file([mfilename('fullpath') '.m']),'protocol_sha256',sha256_file(fullfile(root,'protocol.json')));
write_json(fullfile(outputRoot,'summary.json'),summary);disp(summary);
end
function [lo,hi,cert]=bm_interval(g,l,u,method)
rl=1./(1+l-g.mu);ru=1./(1+u-g.mu);al=(g.a0+g.hq*(g.QB.*rl))*g.dirs';au=(g.a0+g.hq*(g.QB.*ru))*g.dirs';elo=min(al,au);ehi=max(al,au);
if strcmp(method,'endpoint_estimate'),lo=elo;hi=ehi;cert=0;return;end
c=(l+u)/2;h=(u-l)/2;rc=1./(1+c-g.mu);ac=(g.a0+g.hq*(g.QB.*rc))*g.dirs';der=(-g.hq*(g.QB.*rc.^2))*g.dirs';M=g.hnorm*vecnorm(g.B3*g.dirs',2,1)/(1+l-max(g.mu))^3;
rad=abs(der)*h+M*h^2;lo=ac-rad;hi=ac+rad;
if strcmp(method,'derivative_endpoint_certified')
q=g.QB*g.dirs';dc=-g.hq*(((rl.^2+ru.^2)/2).*q);delta2=rl.^2-ru.^2;hv=sqrt(max(g.hq.^2*delta2,0));bv=sqrt(max(sum(q.^2.*delta2,1),0));dr=.5*hv*bv;mono=(dc-dr>=0)|(dc+dr<=0);
else,mono=(der-2*M*h>=0)|(der+2*M*h<=0);end
if strcmp(method,'hybrid')
d=rl-ru;center=(g.a0+g.hq*(g.QB.*((rl+ru)/2)))*g.dirs';hv=sqrt(max(g.hq.^2*d,0));q=g.QB*g.dirs';bv=sqrt(max(sum(q.^2.*d,1),0));rad=.5*hv*bv;lo=max(lo,center-rad);hi=min(hi,center+rad);
end
lo(mono)=elo(mono);hi(mono)=ehi(mono);cert=sum(mono,'all');
end
function [L,U,ll,uu]=bm_propagate(g,k,lo,hi)
near=min(abs(lo(:,1:36)),abs(hi(:,1:36)));near(lo(:,1:36).*hi(:,1:36)<=0)=0;far=max(abs(lo(:,1:36)),abs(hi(:,1:36)));
lmy=gvalue(g,k,max(near,[],2));umy=gvalue(g,k,max(far,[],2));l=lo(:,37);u=hi(:,37);zero=min(max(zeros(size(l)),l),u);
lmz=damage(k,zero,g.cls,g.beta,2,g.mean);umz=max(damage(k,l,g.cls,g.beta,2,g.mean),damage(k,u,g.cls,g.beta,2,g.mean));ll=lmy+lmz;uu=umy+umz;L=max(ll);U=max(uu);
end
function v=bm_run(g,k,n,method,check)
ed=linspace(.1,10,n+1);lv=zeros(n,1);uv=lv;cs=0;fs=0;cert=0;excess=0;viol=0;
for j=1:n
l=ed(j);u=ed(j+1);st=tic;[lo,hi,m]=bm_interval(g,l,u,method);cs=cs+toc(st);cert=cert+m;st=tic;[lv(j),uv(j)]=bm_propagate(g,k,lo,hi);fs=fs+toc(st);
if check
for xi=l+(u-l)*[.25,.5,.75]
a=(g.a0+g.hq*(g.QB./(1+xi-g.mu)))*g.dirs';e=max(lo-a,a-hi);tol=1e-20+1e-10*max(max(abs(lo),abs(hi)),abs(a));excess=max(excess,max(e,[],'all'));viol=viol+sum(e>tol,'all');
end
end
end
v=[min(lv),max(uv),cs,fs,cert/(n*size(g.a0,1)*37),excess,viol];
end
function d=bm_decide(l,u)
d='unresolved';if u<=.8,d='all_pass';elseif l>.8,d='all_fail';end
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
function write_json(path,data)
fid=fopen(path,'w','n','UTF-8');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(data,'PrettyPrint',true));
end
function hash=sha256_file(path)
fid=fopen(path,'rb');assert(fid>=0);cleaner=onCleanup(@()fclose(fid));data=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256');md.update(data);hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end

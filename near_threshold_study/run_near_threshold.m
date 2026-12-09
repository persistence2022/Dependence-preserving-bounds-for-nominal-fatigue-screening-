function summary=run_near_threshold(mode,outputRoot)
arguments
    mode (1,:) char {mustBeMember(mode,{'smoke','formal'})}='formal'
    outputRoot (1,:) char=''
end
root=fileparts(mfilename('fullpath'));
if isempty(outputRoot),outputRoot=fullfile(root,'runs',['matlab_' mode]);end
assert(~isfolder(outputRoot),'Output already exists: preserve previous execution.');mkdir(outputRoot);
started=tic;startedUTC=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSSXXX'));
protocol=jsondecode(fileread(fullfile(root,'protocol.json')));assert(protocol.load_grid.count==41);
stage=tic;t=build_tower(fullfile(root,'inputs'),'family');k=build_kernels(fullfile(root,'inputs','spectra_bins.csv'));g=target(t,1,false);buildSeconds=toc(stage);
a=linspace(0,5e-10,81)';cls=ones(81,1);cls(2:2:end)=3;beta=ones(81,1)*1.265;
checks=struct('check',{},'max_abs_error',{},'passed',{});
for ch=1:2
    dense=dense_damage(k,a,cls,beta,ch,false);grouped=damage(k,a,cls,beta,ch,false);
    err=max(abs(dense-grouped));assert(all(abs(dense-grouped)<=1e-12+1e-10*abs(dense)));
    checks(ch)=struct('check',sprintf('range_only_grouped_vs_raw_bins_channel_%d',ch),'max_abs_error',err,'passed',true);
end
write_json(fullfile(outputRoot,'module_checks.json'),struct('passed',true,'checks',checks,'all_registered_points',size(g.a0,1),'ports',t.nport,'maximum_port_eigenvalue',max(t.mu)));
stage=tic;m1=nt_magnitudes(g,.1,10);coeff1=toc(stage);
loads=1+(0:40)'/200;np=size(m1,1);keepUnion=false(np,1);one=zeros(41,2);allUpper=zeros(np,41);required=zeros(41,1);
stage=tic;
for i=1:41
    [lower,upper]=nt_evaluate(k,m1,g.cls,g.beta,loads(i));L=max(lower);U=max(upper);keep=upper>=L*(1-1e-13);
    keepUnion=keepUnion|keep;one(i,:)=[L,U];allUpper(:,i)=upper;required(i)=sum(keep);
end
pruningSeconds=toc(stage);omittedMax=max(allUpper(~keepUnion,:),[],1)';margin=one(:,1)-omittedMax;assert(all(margin>0));
pruningTable=table(loads,repmat(np,41,1),one(:,1),one(:,2),required,repmat(sum(keepUnion),41,1),omittedMax,margin,...
    'VariableNames',{'LoadMultiplier','FullPointCount','FullOneBoxLower','FullOneBoxUpper','RequiredAtThisLoad','UnionRetained','MaximumOmittedPointUpper','StrictOmissionMargin'});
writetable(pruningTable,fullfile(outputRoot,'pruning_audit.csv'));
meta=g.meta(keepUnion,:);writetable(table(find(keepUnion),meta(:,1),meta(:,2),meta(:,3),'VariableNames',{'PointID','ElementID','End','Phi_deg'}),fullfile(outputRoot,'retained_union_points.csv'));
fullspot=zeros(9,3);n=0;
for xi=[.1,1,10]
    dm=nt_direct_magnitudes(g,xi);
    for load=[1,1.1,1.2],n=n+1;fullspot(n,:)=[xi,load,max(nt_direct_evaluate(k,dm,g.cls,g.beta,load))];end
end
names={'a0','hq','hnorm','cls','beta','meta'};
for j=1:numel(names),g.(names{j})=g.(names{j})(keepUnion,:);end
stage=tic;edges=linspace(.1,10,65);mb=cell(64,1);
for j=1:64,mb{j}=nt_magnitudes(g,edges(j),edges(j+1));end
coeff64=toc(stage);
xis=unique(round([logspace(-1,1,17),edges],12));assert(numel(xis)==80);
stage=tic;dm=cell(80,1);for j=1:80,dm{j}=nt_direct_magnitudes(g,xis(j));end;directPrep=toc(stage);
spot=zeros(9,5);
for j=1:9
    xi=fullspot(j,1);load=fullspot(j,2);ref=fullspot(j,3);value=max(nt_direct_evaluate(k,nt_direct_magnitudes(g,xi),g.cls,g.beta,load));err=abs(value-ref);assert(err<=1e-10);
    spot(j,:)=[xi,load,ref,value,err];
end
writetable(array2table(spot,'VariableNames',{'Xi','LoadMultiplier','FullGridTarget','UnionTarget','AbsoluteDifference'}),fullfile(outputRoot,'full_grid_spot_checks.csv'));
anchors=readtable(fullfile(root,'baseline_parameter_enclosures.csv'),'TextType','string');smoke={};
for load=[1,1.2]
    row=nt_analysis(k,g,m1(keepUnion,:),mb,dm,load);
    ns=[1,64];keysL={'OneBoxLower','SixtyFourBoxLower'};keysU={'OneBoxUpper','SixtyFourBoxUpper'};
    for j=1:2
        ix=anchors.Kernel=="range_only" & abs(anchors.LoadMultiplier-load)<1e-14 & anchors.Segments==ns(j);assert(sum(ix)==1);
        err=max(abs([row.(keysL{j})-anchors.OuterLower(ix),row.(keysU{j})-anchors.OuterUpper(ix)]));assert(err<=1e-10);
        smoke(end+1,:)={load,ns(j),err,true};
    end
end
writetable(cell2table(smoke,'VariableNames',{'LoadMultiplier','Segments','MaximumAbsoluteRegressionError','passed'}),fullfile(outputRoot,'smoke_regression.csv'));
rows=struct([]);curves=zeros(0,3);
if strcmp(mode,'formal')
    curves=zeros(41*80,3);
    for i=1:41
        [row,values]=nt_analysis(k,g,m1(keepUnion,:),mb,dm,loads(i));
        assert(max(abs([row.OneBoxLower,row.OneBoxUpper]-one(i,:)))<=1e-10);
        if i==1,rows=row;else,rows(i)=row;end
        curves((i-1)*80+(1:80),:)=[repmat(loads(i),80,1),xis',values];
        fprintf('load=%.3f 1box=%s 64box=%s\n',loads(i),row.OneBoxDecision,row.SixtyFourBoxDecision);
    end
    writetable(struct2table(rows),fullfile(outputRoot,'load_grid_results.csv'));
    writetable(array2table(curves,'VariableNames',{'LoadMultiplier','Xi','AttainedJ'}),fullfile(outputRoot,'attained_parameter_curves.csv'));
end
improved=[];mixed=[];boundaryCount=0;
for j=1:numel(rows)
    if strcmp(rows(j).OneBoxDecision,'unresolved') && ~strcmp(rows(j).SixtyFourBoxDecision,'unresolved'),improved(end+1)=rows(j).LoadMultiplier;end
    if rows(j).AttainedMixedWitness,mixed(end+1)=rows(j).LoadMultiplier;end
    boundaryCount=boundaryCount+rows(j).NearNumericalBoundary;
end
nt1='not_supported_on_registered_grid';if ~isempty(improved),nt1='supported_on_registered_grid';end
if strcmp(mode,'smoke'),nt1='not_evaluated_in_smoke_mode';end
summary=struct('status','PASS','mode',mode,'matlab_version',version,'matlab_release',version('-release'),'computer',computer,...
    'base_license_available',license('test','MATLAB'),'started_utc',startedUTC,'protocol_sha256',sha256_file(fullfile(root,'protocol.json')),...
    'source_sha256',sha256_file([mfilename('fullpath') '.m']),'load_count',numel(rows),'xi_count',numel(xis),'all_points',np,'union_points',sum(keepUnion),...
    'decision_improvement_loads',improved,'mixed_witness_loads',mixed,'NT1',nt1,'NT2','within_language_checks_pass; pending_independent_cross_language_audit',...
    'numerical_boundary_count',boundaryCount,'construction_seconds',buildSeconds,'one_box_coefficient_preparation_seconds',coeff1,...
    'full_grid_union_pruning_seconds',pruningSeconds,'sixty_four_coefficient_preparation_seconds',coeff64,'attained_coefficient_preparation_seconds',directPrep,...
    'total_wall_seconds',toc(started),'timing_scope','Single execution with shared preparation and pruning reported separately.',...
    'physical_calibration',false,'independent_unused_test',false);
files=dir(fullfile(root,'inputs','*'));files=files(~[files.isdir]);hashes=cell(numel(files),1);
for j=1:numel(files),hashes{j}=struct('file',files(j).name,'sha256',sha256_file(fullfile(files(j).folder,files(j).name)));end
summary.input_sha256=hashes;write_json(fullfile(outputRoot,'run_summary.json'),summary);
fprintf('PASS %s %d loads %.6g seconds\n',mode,numel(rows),summary.total_wall_seconds);
end
function m=nt_magnitudes(g,l,u)
[lo,hi]=coefficient_intervals(g,l,u);near=min(abs(lo(:,1:36)),abs(hi(:,1:36)));near(lo(:,1:36).*hi(:,1:36)<=0)=0;
far=max(abs(lo(:,1:36)),abs(hi(:,1:36)));zl=lo(:,37);zu=hi(:,37);zn=min(abs(zl),abs(zu));zn(zl.*zu<=0)=0;
m=[max(near,[],2),max(far,[],2),zn,max(abs(zl),abs(zu))];
end
function [lower,upper]=nt_evaluate(k,m,cls,beta,load)
lower=damage(k,load*m(:,1),cls,beta,1,false)+damage(k,load*m(:,3),cls,beta,2,false);
upper=damage(k,load*m(:,2),cls,beta,1,false)+damage(k,load*m(:,4),cls,beta,2,false);
end
function dm=nt_direct_magnitudes(g,xi)
a=g.a0+g.hq*(g.QB./(1+xi-g.mu));alpha=atan2(-a(:,1),a(:,2));v=hypot(a(:,1),a(:,2)).*cos(alpha-round(alpha/(pi/36))*(pi/36));dm=[v,abs(a(:,3))];
end
function D=nt_direct_evaluate(k,m,cls,beta,load)
D=damage(k,load*m(:,1),cls,beta,1,false)+damage(k,load*m(:,2),cls,beta,2,false);
end
function d=nt_decide(L,U)
d='unresolved';if U<=.8,d='all_pass';elseif L>.8,d='all_fail';end
end
function [r,values]=nt_analysis(k,g,m1,mb,dm,load)
stage=tic;[ll,uu]=nt_evaluate(k,m1,g.cls,g.beta,load);L1=max(ll);U1=max(uu);sec1=toc(stage);
stage=tic;lb=zeros(64,1);ub=lb;
for j=1:64,[ll,uu]=nt_evaluate(k,mb{j},g.cls,g.beta,load);lb(j)=max(ll);ub(j)=max(uu);end
L64=min(lb);U64=max(ub);sec64=toc(stage);
stage=tic;values=zeros(80,1);for j=1:80,values(j)=max(nt_direct_evaluate(k,dm{j},g.cls,g.beta,load));end;sd=toc(stage);
mn=min(values);mx=max(values);assert(L1<=mn+1e-10 && L64<=mn+1e-10 && U1>=mx-1e-10 && U64>=mx-1e-10);
r=struct('LoadMultiplier',load,'OneBoxLower',L1,'OneBoxUpper',U1,'SixtyFourBoxLower',L64,'SixtyFourBoxUpper',U64,...
    'AttainedMinimum',mn,'AttainedMaximum',mx,'OneBoxDecision',nt_decide(L1,U1),'SixtyFourBoxDecision',nt_decide(L64,U64),...
    'OneBoxWidth',U1-L1,'SixtyFourBoxWidth',U64-L64,'WidthReductionPercent',100*(1-(U64-L64)/(U1-L1)),...
    'LowerGap64',mn-L64,'UpperGap64',U64-mx,'OneBoxLowerMinusThreshold',L1-.8,'OneBoxUpperMinusThreshold',U1-.8,...
    'SixtyFourLowerMinusThreshold',L64-.8,'SixtyFourUpperMinusThreshold',U64-.8,'AttainedMinimumMinusThreshold',mn-.8,'AttainedMaximumMinusThreshold',mx-.8,...
    'AttainedMixedWitness',mn<=.8 && mx>.8,'NearNumericalBoundary',min(abs([L1,U1,L64,U64,mn,mx]-.8))<=1e-10,...
    'OneBoxKernelSeconds',sec1,'SixtyFourKernelSeconds',sec64,'AttainedKernelSeconds',sd,'RetainedPoints',size(g.a0,1),'AttainedXiCount',numel(dm));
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

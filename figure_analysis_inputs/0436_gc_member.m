function [rows,points]=gc_member(c,e,data,compiled,phi,variantList)
na=numel(c.Directions);sec=c.Sections(e,:);cfg=c.Config;Su=cfg.UltimateStrength_MPa;
a1=10^11.261;a2=10^14.101;if c.Class(e)==1,a1=10^11.855;a2=10^15.091;end
beta=cfg.GammaM*cfg.GammaN*cfg.GammaF*max(1,(sec.T_mm/cfg.ReferenceThickness_mm)^.25);
A=zeros(2*numel(phi),na+1);analytic=zeros(2,na+1);
for en=1:2
 P=reshape(c.Forces(e,(en-1)*6+[1,5,6],:),3,[]);
 A((en-1)*numel(phi)+(1:numel(phi)),:)=(2*en-3)*(P(1,:)/sec.Area_mm2+sind(phi)*P(2,:)/sec.W_mm3-cosd(phi)*P(3,:)/sec.W_mm3);
 analytic(en,:)=abs(P(1,:))/sec.Area_mm2+hypot(P(2,:),P(3,:))/sec.W_mm3;
end
env=[c.EnvelopeMy(e,:),c.EnvelopeMz(e)];envgap=min(env-max(analytic,[],1));
assert(envgap>=-2e-12*max(env),'GC:Envelope','Continuous section coefficient exceeds inherited envelope.');
sets={1:na,na+1};rows=struct([]);points=cell(numel(variantList),1);
for vv=1:numel(variantList)
 variant=string(variantList(vv));J=zeros(1,7);Pabs=zeros(size(A,1),2);Psig=Pabs;dirs=zeros(size(A,1),1);
 for channel=1:2
  ix=sets{channel};E=env(ix).';V=A(:,ix);C=max(E);att=max(abs(V),[],1).';
  G=compiled{vv,channel};Gbin=compiled{vv,channel+2};
  J(1)=J(1)+gc_kernel(C,C,G,beta,Su,a1,a2);
  J(2)=J(2)+max(gc_kernel(att,E,G,beta,Su,a1,a2));
  am=max(att);J(3)=J(3)+gc_kernel(am,am,G,beta,Su,a1,a2);
  [hi,ih]=max(V,[],2);[lo,il]=min(V,[],2);b=max(abs(hi),abs(lo));
  Pabs(:,channel)=gc_kernel(b,b,G,beta,Su,a1,a2);
  dhi=gc_kernel(abs(hi),hi,G,beta,Su,a1,a2);dlo=gc_kernel(abs(lo),lo,G,beta,Su,a1,a2);
  Psig(:,channel)=max(dhi,dlo);if channel==1,dirs=ih;dirs(dlo>dhi)=il(dlo>dhi);end
  J(6)=J(6)+max(gc_kernel([C;C],[C;-C],G,beta,Su,a1,a2));
  J(7)=J(7)+gc_kernel(C,C,Gbin,beta,Su,a1,a2);
 end
 [J(4),pa]=max(sum(Pabs,2));[J(5),ps]=max(sum(Psig,2));
 en=floor((ps-1)/numel(phi))+1;ph=phi(mod(ps-1,numel(phi))+1);dir=dirs(ps);
 p=reshape(c.Forces(e,(en-1)*6+[1,5,6],:),3,[]);ss=2*en-3;
 r=struct('CaseID',c.CaseID,'ElementID',e,'OriginalElementID',c.OriginalElementID(e),'MemberClass',c.Class(e),'Spectrum',char(variant),...
 'J0Envelope',J(1),'J1RangeOnly',J(2),'J2SeparateUnsignedPoints',J(3),'J3CommonAbsolute',J(4),'J4CommonSigned',J(5),...
 'JPlusMinus',J(6),'JBin',J(7),'RangeLoss',J(1)-J(2),'UnsignedMeanLoss',J(2)-J(3),'SpatialLoss',J(3)-J(4),'SignGain',J(5)-J(4),...
 'SignedOverEnvelope',J(5)/J(1),'SignedCriticalEnd',en,'SignedCriticalPhi_deg',ph,'SignedCriticalMyDirection_deg',c.Directions(dir),...
 'AbsoluteCriticalPoint',pa,'SignedCriticalPoint',ps,'SignGainAtSignedPoint',sum(Psig(ps,:)-Pabs(ps,:)),...
 'AbsoluteSelectionPenalty',J(4)-sum(Pabs(ps,:)),...
 'SignedTransferMy',A(ps,dir),'SignedTransferMz',A(ps,end),'EnvelopeTransferMy',max(env(1:na)),'EnvelopeTransferMz',env(end),...
 'MyAxialTransferAtSignedPoint',ss*p(1,dir)/sec.Area_mm2,'MyBendingYTransferAtSignedPoint',ss*sind(ph)*p(2,dir)/sec.W_mm3,'MyBendingZTransferAtSignedPoint',-ss*cosd(ph)*p(3,dir)/sec.W_mm3,...
 'Finite',all(isfinite(J(1:5))),'BoundFinite',all(isfinite(J(6:7))),...
 'MinimumEnvelopeCoefficientMargin',envgap,'PhiStep_deg',phi(2)-phi(1),...
 'TelescopeRelativeError',abs((J(5)-J(1))-(-sum(diff(-J(1:4)))+(J(5)-J(4))))/max(abs(J(1)),1e-300));
 if isempty(rows),rows=r;else,rows(end+1)=r;end
 points{vv}=struct('A',A,'Absolute',Pabs,'Signed',Psig,'CriticalPoint',ps,'MyDirectionIndex',dir,'Environment',env,'AnalyticMaximumAbsTransfer',max(analytic,[],1));
end
end

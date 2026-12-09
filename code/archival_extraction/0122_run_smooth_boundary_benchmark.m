function report = run_smooth_boundary_benchmark(stageRoot)
if nargin==0, stageRoot=fileparts(fileparts(mfilename('fullpath'))); end
configPath=fullfile(stageRoot,'00_protocol','smooth_boundary_benchmark.json');
cfg=jsondecode(fileread(configPath));
out=fullfile(stageRoot,'04_results','smooth_boundary'); if ~isfolder(out), mkdir(out); end
B=diag(cfg.B_diagonal); c=cfg.c(:); seed=cfg.d_seed(:); k=cfg.k;
g=cfg.cubic_coefficient; z=cfg.quartic_coefficient;
assert(min(diag(B))>g^2/(3*z),'Global complementary convexity condition failed.');
d0=seed-c*((c'*B*seed)/(c'*B*c));
d1=c*sqrt((d0'*B*d0)/(c'*B*c));
Ds=[d0,d1]; rows=[]; checked=[]; tic;
for id=1:2
 d=Ds(:,id);
 for s=cfg.signs(:)'
  for aa=cfg.amplitudes(:)'
   a=s*aa; exact=c*a+d*a*a; candidate=c*a;
   [r,qa,K]=response(candidate,a,B,c,d,k,g,z);
   correction=-K\r; once=candidate+correction;
   [r1,qa1]=response(once,a,B,c,d,k,g,z);
   [rExact,qaExact]=response(exact,a,B,c,d,k,g,z);
   b=candidate; its=0;
   for j=1:cfg.solver_max_iterations
    [rr,~,KK]=response(b,a,B,c,d,k,g,z);
    if norm(rr)<=cfg.solver_relative_residual_tolerance*max(abs(k*a),1), break; end
    b=b-KK\rr; its=its+1;
   end
   [rf,qaf]=response(b,a,B,c,d,k,g,z);
   leading=-B\r; predictedQaChange=(c'*r);
   currentQaChange=(c+2*d*a)'*r;
   actualQaChange=qaExact-qa;
   T=diag(cfg.coordinate_rescaling); rp=T'\r;
   G=eye(5); Gp=T*G*T';
   metric0=sqrt(r'*G*r); metric1=sqrt(rp'*Gp*rp);
   exactError=norm(rExact)/max(abs(k*a),1);
   newtonError=norm(b-exact)/max(norm(exact),eps);
   metricError=abs(metric0-metric1)/max(metric0,eps);
   assert(exactError<=cfg.pass_conditions.exact_solution_relative_force_residual);
   assert(newtonError<=cfg.pass_conditions.newton_state_relative_error);
   assert(metricError<=cfg.pass_conditions.consistent_metric_relative_invariance);
   assert(norm(rf)<=cfg.solver_relative_residual_tolerance*max(abs(k*a),1));
   assert(abs(qaExact-k*a)<=cfg.pass_conditions.exact_solution_relative_force_residual*max(abs(k*a),1));
   assert(all(eig(K)>0),'Complementary Hessian lost positive definiteness.');
   rows=[rows; id,s,a,norm(r),norm(r)/abs(k*a),abs(qa-k*a)/abs(k*a), ...
       norm(candidate-exact),norm(once-exact),norm(r1),abs(qa1-k*a), ...
       norm(leading-(exact-candidate))/norm(exact-candidate), ...
       abs(predictedQaChange-actualQaChange),norm(rf),newtonError,its,metricError, ...
       abs(currentQaChange-actualQaChange),norm(exact),abs(k*a)];
   checked=[checked;exactError,newtonError,metricError];
  end
 end
end
names={'Case','Sign','Amplitude','CandidateResidual','RelativeResidual', ...
 'RetainedRelativeError','CandidateStateError','OneNewtonStateError', ...
 'OneNewtonResidual','OneNewtonRetainedError','LeadingStatePredictionRelativeError', ...
 'LeadingRetainedCorrectionAbsoluteError','ConvergedResidual','ConvergedStateRelativeError', ...
 'NewtonIterations','MetricInvarianceRelativeError','CurrentRetainedCorrectionAbsoluteError', ...
 'ExactStateNorm','ExactRetainedForce'};
data=array2table(rows,'VariableNames',names); writetable(data,fullfile(out,'benchmark_results.csv'));
orders=[];
for id=1:2
 for s=cfg.signs(:)'
  sub=data(data.Case==id & data.Sign==s,:);
  for j=1:height(sub)-1
   ix=j:j+1;
   resolvedR=all(sub.CandidateResidual(ix)>100*eps*sub.ExactRetainedForce(ix));
   resolvedN=all(sub.OneNewtonStateError(ix)>100*eps*sub.ExactStateNorm(ix));
   pR=NaN; pN=NaN;
   if resolvedR, pR=log(sub.CandidateResidual(j+1)/sub.CandidateResidual(j))/log(2); end
   if resolvedN, pN=log(sub.OneNewtonStateError(j+1)/sub.OneNewtonStateError(j))/log(2); end
   orders=[orders;id,s,abs(sub.Amplitude(j)),abs(sub.Amplitude(j+1)),pR,pN,resolvedR,resolvedN];
  end
 end
end
orderTable=array2table(orders,'VariableNames',{'Case','Sign','LowerAmplitude','UpperAmplitude','ResidualOrder','OneNewtonStateOrder','ResidualResolved','OneNewtonStateResolved'});
writetable(orderTable,fullfile(out,'empirical_orders.csv'));
small=orderTable.LowerAmplitude<=cfg.amplitudes(2);
assert(all(orderTable.ResidualResolved(small)) && all(orderTable.OneNewtonStateResolved(small)));
assert(all(abs(orderTable.ResidualOrder(small)-2)<cfg.pass_conditions.order_tolerance_smallest_resolved_three));
assert(all(abs(orderTable.OneNewtonStateOrder(small)-4)<cfg.pass_conditions.order_tolerance_smallest_resolved_three));
report=struct('Version',cfg.version,'ExecutedUTC',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd HH:mm:ss')),...
 'MATLAB',version,'ElapsedSeconds',toc,'Cases',height(data),'Pass',true,...
 'MaximumExactResidual',max(checked(:,1)), 'MaximumNewtonStateRelativeError',max(checked(:,2)), ...
 'MaximumMetricInvarianceRelativeError',max(checked(:,3)), ...
 'OrthogonalityRelative',abs(c'*B*d0)/(norm(c)*norm(B*d0)), ...
 'Scope',cfg.mechanism_scope);
save(fullfile(out,'benchmark_results.mat'),'cfg','B','c','Ds','data','orderTable','report');
fid=fopen(fullfile(out,'verification.json'),'w'); fwrite(fid,jsonencode(report,PrettyPrint=true),'char'); fclose(fid);
make_figure(data,orderTable,out);
disp(report);
end
function [r,qa,K]=response(b,a,B,c,d,k,g,z)
y=b-c*a-d*a*a;
r=B*y+g*y.^2+z*y.^3;
K=B+diag(2*g*y+3*z*y.^2);
qa=k*a-(c+2*d*a)'*r;
end
function make_figure(T,O,out)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1,1,18,13]);
tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
cols=[0,114,178;213,94,0]/255;
for k=1:4
 ax=nexttile(tl); hold(ax,'on');
 for id=1:2
  a=T(T.Case==id & T.Sign==1,:);
  switch k
   case 1, y=a.RelativeResidual*100; ylabel('Complementary residual (%)');
   case 2, y=a.RetainedRelativeError*100; ylabel('Retained-reaction error (%)');
   case 3, y=a.CandidateStateError; ylabel('Released-coordinate error');
   case 4, y=a.OneNewtonStateError; ylabel('Error after one Newton correction');
  end
  styles={'-o','--s'};
  plot(abs(a.Amplitude),y,styles{id},'Color',cols(id,:),'LineWidth',1.1,'MarkerSize',4);
 end
 set(ax,'XScale','log','YScale','log','FontName','Times New Roman','FontSize',9,'LineWidth',0.75,'TickDir','out');
 xlabel('Prescribed retained coordinate |\ita\rm|'); box(ax,'off');
 text(ax,-.14,1.07,['(' char('a'+k-1) ')'],'Units','normalized','FontWeight','bold','FontSize',10);
 if k==1, legend({'Orthogonal curvature','Aligned curvature'},'Location','northwest','Box','off','FontSize',8); end
end
savefig(f,fullfile(out,'Smooth_Boundary_Benchmark.fig'));
exportgraphics(f,fullfile(out,'Smooth_Boundary_Benchmark.pdf'),'ContentType','vector');
print(f,fullfile(out,'Smooth_Boundary_Benchmark.svg'),'-dsvg');
exportgraphics(f,fullfile(out,'Smooth_Boundary_Benchmark.png'),'Resolution',450);
close(f);
end

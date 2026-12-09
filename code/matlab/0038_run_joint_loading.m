function report=run_joint_loading(moduleRoot)
if nargin<1 || isempty(moduleRoot),moduleRoot=fileparts(mfilename('fullpath'));end
cfg=jsondecode(fileread(fullfile(moduleRoot,'protocol.json')));
out=fullfile(moduleRoot,'results_matlab');if ~isfolder(out),mkdir(out);end
phase=cfg.Construction.JointPhases_deg(:);phi=phase*pi/180;
analytic=2*sqrt(1.25+cos(phi));convergence=struct([]);phaseRows=struct([]);previous=Inf;
for N=cfg.GridSizes(:)'
 t=2*pi*(0:N-1)/N;M1=sin(t);M2=sin(t+phi);stress=M1+0.5*M2;
 r1=max(M1)-min(M1);r2=max(M2,[],2)-min(M2,[],2);rs=max(stress,[],2)-min(stress,[],2);
 e1=abs(r1-2);e2=abs(r2-2);es=abs(rs-analytic);oneMinusCos=2*sin(pi/(2*N))^2;
 bound=analytic*oneMinusCos;boundMarginal=2*oneMinusCos;
 excess=max([e1-boundMarginal; e2-boundMarginal; es-bound;0]);
 meanError=max([abs(mean(M1));abs(mean(M2,2));abs(mean(stress,2))]);
 assert(excess<=1e-12 && meanError<=1e-12 && max(es)<=previous+1e-12);previous=max(es);
 convergence=push(convergence,struct('GridSize',N,'MaxStressRangeError',max(es),'MaxM1RangeError',e1,...
  'MaxM2RangeError',max(e2),'MaxStressRangeBound',max(bound),'MarginalRangeBound',boundMarginal,...
  'MaxMeanError',meanError,'RangeErrorBoundExcess',excess));
 if N==max(cfg.GridSizes)
  for j=1:numel(phase)
   phaseRows=push(phaseRows,struct('Phase_deg',phase(j),'Synthetic',true,'GridSize',N,'AnalyticMarginalRange',2,...
    'AnalyticMarginalMean',0,'AnalyticCountPerPeriod',1,'NumericalM1Range',r1,'NumericalM2Range',r2(j),...
    'NumericalM1Mean',mean(M1),'NumericalM2Mean',mean(M2(j,:)),'AnalyticStressRange',analytic(j),...
    'NumericalStressRange',rs(j),'StressRangeAbsoluteError',es(j),...
    'NormalizedPurePowerDamage_p3',analytic(j)^3,'NormalizedPurePowerDamage_p5',analytic(j)^5));
  end
 end
end
assert(previous<cfg.Verification.FinestGridMaximumRangeError);
assert(abs((analytic(1)/analytic(end))^3-27)<1e-12 && abs((analytic(1)/analytic(end))^5-243)<1e-12);
writetable(struct2table(convergence),fullfile(out,'grid_convergence.csv'));
writetable(struct2table(phaseRows),fullfile(out,'phase_analysis.csv'));
report=struct('Version',cfg.Version,'MATLAB',version,'MATLABExecuted',true,'AllChecksPassed',true,...
 'FinestGridMaximumStressRangeError',previous,'PurePowerDamageRatio_p3',27,'PurePowerDamageRatio_p5',243,...
 'NewPhysicalObservations',0,'RainflowSoftwareValidation',false);
fid=fopen(fullfile(out,'validation.json'),'w','n','UTF-8');assert(fid>=0);cl=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report,'PrettyPrint',true));
save(fullfile(out,'joint_loading_results.mat'),'cfg','phaseRows','convergence','report');disp(report);
end
function a=push(a,b),if isempty(a),a=b;else,a(end+1)=b;end;end

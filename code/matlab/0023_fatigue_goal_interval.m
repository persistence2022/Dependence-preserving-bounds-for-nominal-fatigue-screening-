function [lower,upper,domainValid,numericallyFinite] = fatigue_goal_interval(lo,hi,spectra,parameters)
assert(isequal(size(lo),size(hi))&&size(lo,2)==2,'Fatigue:GoalShape','Endpoint shape differs.');
dl=zeros(size(lo,1),1);du=dl;domainValid=true;
for c=1:2
    [lc,uc,info]=fatigue_interval(lo(:,c),hi(:,c),spectra{c},parameters.beta_base,parameters.S_corr_MPa,45,parameters);
    dl=dl+lc;du=du+uc;
    domainValid=domainValid&&~any(info.invalid_endpoint);
end
lower=max(dl);upper=max(du);numericallyFinite=all(isfinite(dl))&&all(isfinite(du));
end

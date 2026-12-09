function [value,domainValid,numericallyFinite] = fatigue_goal(a,spectra,parameters)
assert(size(a,2)==2 && numel(spectra)==2,'Fatigue:GoalChannels','Exactly two marginal channels required.');
d=zeros(size(a,1),1);valid=true(size(d));
for c=1:2
    [dc,invalid]=fatigue_damage(a(:,c),spectra{c},parameters.beta_base,parameters.S_corr_MPa,45,parameters);
    d=d+dc;valid=valid&~invalid;
end
value=max(d);domainValid=all(valid);numericallyFinite=all(isfinite(d));
end

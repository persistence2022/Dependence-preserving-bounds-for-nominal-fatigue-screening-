function [damage,metadata]=nominal_nominal_damage_kernel(transfer,thickness,memberClass,markov,cfg)
transfer=transfer(:);thickness=thickness(:);memberClass=memberClass(:);
assert(numel(transfer)==numel(thickness)&&numel(transfer)==numel(memberClass), 'ST3:FatigueShape', 'FatigueShape.');
assert(all(isfinite(transfer))&&all(isfinite(thickness)&thickness>0)&&all(isfinite(memberClass)), 'ST3:FatigueInput', 'FatigueInput.');
means=markov.Mean_Nmm(:).';ranges=markov.Amplitude_Nmm(:).';cycles=markov.Cycles(:).';
assert(numel(means)==numel(ranges)&&numel(means)==numel(cycles), 'ST3:MarkovShape', 'MarkovShape.');
assert(all(isfinite(means))&&all(isfinite(ranges)&ranges>=0)&&all(isfinite(cycles)&cycles>=0), 'ST3:MarkovInput', 'MarkovInput.');
active=cycles>0;means=means(active);ranges=ranges(active);cycles=cycles(active);
convention='legacy-rounded';if isfield(cfg.Fatigue,'SNConvention'),convention=char(cfg.Fatigue.SNConvention);end
assert(any(strcmp(convention,{'legacy-rounded','continuous-intersection'})), 'ST3:SNConvention', 'SNConvention.');
ultimate=cfg.Fatigue.UltimateStrength_MPa;gamma=cfg.Fatigue.GammaM*cfg.Fatigue.GammaN*cfg.Fatigue.GammaF;
refThickness=cfg.Fatigue.ReferenceThickness_mm;batch=cfg.Fatigue.TransferBatchSize;
assert(isscalar(ultimate)&&isfinite(ultimate)&&ultimate>0&&isscalar(gamma)&&isfinite(gamma)&&gamma>0 ...
 &&isscalar(refThickness)&&isfinite(refThickness)&&refThickness>0 ...
 &&isscalar(batch)&&isfinite(batch)&&batch>=1&&batch==floor(batch), 'ST3:FatigueConfig', 'FatigueConfig.');
a1All=10^11.261*ones(size(transfer));a2All=10^14.101*ones(size(transfer));
kneeAll=26.32*ones(size(transfer));leg=memberClass==1;
a1All(leg)=10^11.855;a2All(leg)=10^15.091;kneeAll(leg)=41.52;
exactKnee=sqrt(a2All./a1All);
if strcmp(convention,'continuous-intersection'),kneeAll=exactKnee;end
damage=zeros(size(transfer));
for isLeg=[false,true]
 classRows=find(leg==isLeg);
 for first=1:batch:numel(classRows)
 rows=classRows(first:min(first+batch-1,numel(classRows)));t=transfer(rows);
 meanStress=t*means;amplitude=abs(t)*ranges;equivalent=amplitude;
 tension=meanStress>0;
 equivalent(tension)=amplitude(tension).*ultimate./(ultimate-meanStress(tension));
 equivalent(tension & meanStress>=ultimate)=Inf;
 if cfg.Fatigue.CompressiveMeanCorrection
  compression=meanStress<0;
  equivalent(compression)=amplitude(compression).*ultimate./(ultimate-meanStress(compression));
 end
 factor=max(1,(thickness(rows)/refThickness).^0.25);
 stress=equivalent.*factor*gamma;
 high=stress>=kneeAll(rows);low=stress>0&~high;
 inverseLife=zeros(size(stress));
 a1=a1All(rows(1));a2=a2All(rows(1));
 inverseLife(high)=stress(high).^3/a1;
 inverseLife(low)=stress(low).^5/a2;
 damage(rows)=sum(cycles.*inverseLife,2);
 end
end
if nargout>1
 a1=[10^11.261,10^11.855];a2=[10^14.101,10^15.091];rounded=[26.32,41.52];
 drop=1-a2./(a1.*rounded.^2);
 metadata=struct('SNConvention',convention,'Classes',{{'nonleg_FAT45','leg_FAT71'}}, ...
  'RoundedKnees_MPa',rounded,'IntersectionKnees_MPa',sqrt(a2./a1), ...
  'ContinuousRelativeDecreaseFromLegacyUpperBoundByClass',drop, ...
  'ContinuousRelativeDecreaseFromLegacyUpperBound',max(drop), ...
  'RangeDefinition','Amplitude_Nmm denotes full cycle range.', ...
  'Monotonicity','Continuous-intersection is nondecreasing with absolute transfer on each fixed-sign branch. Strict increase requires a finite active positive-range contribution; an infinite-damage plateau is possible. Legacy-rounded is not globally monotone.', ...
  'ChangeBoundScope','Nonnegative cycle sums and their maxima; same stress/correction inputs. Compare zero/Inf masks separately.');
end
end

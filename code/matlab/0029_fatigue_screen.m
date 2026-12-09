function result = fatigue_screen(model,rho,loadScale,spectra,cfg,recordTrace)
bc=cfg.controlled_benchmark;fp=cfg.fatigue_parameters;
if nargin<6,recordTrace=false;end
validateattributes(rho,{'numeric'},{'scalar','real','finite','>=',0,'<',1});
E=rho*model.Ebase;F=loadScale*model.F;H=model.H;
y=model.Sinv*F;h=H*model.Sinv;v=y;x=v;
decision='unresolved';nprod=0;history=struct([]);
for order=0:bc.maximum_series_order
    next=-E*v;nprod=nprod+size(F,2);approximate=h*x;
    radius=vecnorm(h,2,2)*vecnorm(next,2,1)/(1-rho);
    lo=approximate-radius;hi=approximate+radius;
    [L,U,domainValid,numericallyFinite]=fatigue_goal_interval(lo,hi,spectra,fp);
    if recordTrace
        row=struct('Order',order,'Lower',L,'Upper',U,'Width',U-L, ...
            'MaxCoefficientRadius',max(radius,[],'all'),'DomainValid',domainValid, ...
            'CoefficientLower',lo,'CoefficientUpper',hi);
        if isempty(history),history=row;else,history(end+1)=row;end
    end
    if domainValid && numericallyFinite && U<=cfg.threshold,decision='pass';break;end
    if domainValid && numericallyFinite && L>cfg.threshold,decision='fail';break;end
    x=x+next;v=next;
end
fallback=strcmp(decision,'unresolved');fallbackValue=NaN;
intervalDomainValid=domainValid;referenceDomainValid=[];
if fallback
    K=model.S*(eye(size(E))+E)*model.S;
    [fallbackValue,domainValid,numericallyFinite]=fatigue_goal(H*(K\F),spectra,fp);
    referenceDomainValid=domainValid;
    if ~domainValid
        decision='domain_invalid';
    elseif ~numericallyFinite
        decision='numerical_invalid';
    elseif fallbackValue<=cfg.threshold
        decision='pass';
    else
        decision='fail';
    end
end
result=struct('Decision',decision,'Fallback',fallback,'LastOrder',order, ...
    'MatrixVectorProducts',nprod,'Lower',L,'Upper',U,'DomainValid',domainValid, ...
    'IntervalDomainValid',intervalDomainValid,'ReferenceDomainValid',referenceDomainValid, ...
    'FallbackValue',fallbackValue,'History',history);
end

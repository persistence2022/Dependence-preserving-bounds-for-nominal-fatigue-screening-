function [logA3,logA5] = fatigue_intercepts(fat,parameters)
validateattributes(fat,{'numeric'},{'scalar','real','finite'});
assert(ismember(fat,[45,71]),'Fatigue:UnsupportedFAT','Only inherited FAT45/FAT71 classes are defined.');
if nargin<2||isempty(fieldnames(parameters))
    if fat==71,logA3=11.855;logA5=15.091;else,logA3=11.261;logA5=14.101;end
else
    assert(isfield(parameters,'sn_classes'),'Fatigue:MissingParameter','Missing sn_classes.');
    classes=parameters.sn_classes;
    if fat==71
        key=matlab.lang.makeValidName('1');
        assert(isfield(classes,key),'Fatigue:MissingParameter','Missing class 1 intercepts.');
    else
        key='other';
    end
    assert(isfield(classes,key),'Fatigue:MissingParameter','Missing intercept class.');
    item=classes.(key);logA3=item.log10_a1;logA5=item.log10_a2;
end
validateattributes(logA3,{'numeric'},{'scalar','real','finite'});
validateattributes(logA5,{'numeric'},{'scalar','real','finite'});
assert(isfinite(10^logA3)&&isfinite(10^logA5)&&10^logA3>0&&10^logA5>0, ...
    'Fatigue:InvalidIntercept','Intercept must yield a finite positive value.');
end

function report = test_screen_domain()
here=fileparts(mfilename('fullpath'));
frozen=fileparts(fileparts(here));
oldPath=path;cleanup=onCleanup(@()path(oldPath));
addpath(fullfile(frozen,'04_code','matlab'));addpath(here,'-begin');
cfg=jsondecode(fileread(fullfile(frozen,'02_protocol','protocol.json')));
cfg.controlled_benchmark.maximum_series_order=0;
labels={'valid_direct_after_invalid_box','invalid_direct', ...
    'finite_domain_but_numerical_overflow','valid_box_numerical_overflow'};
coeff=[.1,1.1,.1,.1];ranges=[1,1,1e200,8e110];counts=[1,1,1,1e-320];
rhos=[.9,.9,.9,0];expected={'pass','domain_invalid','numerical_invalid','numerical_invalid'};
rows=struct([]);
for k=1:numel(labels)
    rho=rhos(k);
    model=struct('S',1,'Sinv',1,'Ebase',1,'F',[(1+rho)*coeff(k),0],'H',1);
    spectra={[345,ranges(k),counts(k)],[0,1,1]};
    result=fatigue_screen(model,rho,1,spectra,cfg,true);
    assert(result.Fallback && strcmp(result.Decision,expected{k}));
    assert(result.IntervalDomainValid==(rho==0));
    assert(result.DomainValid==(k~=2));
    row=struct('Case',labels{k},'Decision',result.Decision, ...
        'IntervalDomainValid',result.IntervalDomainValid, ...
        'ReferenceDomainValid',result.ReferenceDomainValid,'Passed',true);
    if isempty(rows),rows=row;else,rows(end+1)=row;end
end
report=struct('MATLABVersion',version,'Cases',rows,'Passed',true);
end

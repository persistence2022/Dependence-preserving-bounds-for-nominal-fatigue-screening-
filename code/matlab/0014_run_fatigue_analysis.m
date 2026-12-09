function report = run_fatigue_analysis(action,force,stageRoot)
if nargin<1||isempty(action),action='all';end
if nargin<2||isempty(force),force=false;end
if nargin<3||isempty(stageRoot),stageRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));end
action=validatestring(action,{'all','modules','smoke','formal','local','extensions','figures'});
validateattributes(force,{'logical','numeric'},{'scalar','real','finite'});
assert(ismember(force,[0,1]),'Fatigue:Force','FORCE must be logical.');
assert(~isMATLABReleaseOlderThan('R2024b'),'Fatigue:Release','R2024b or later required.');
assert(usejava('jvm'),'Fatigue:JVM','Standard MATLAB JVM required for SHA-256.');
prior=path;pathCleanup=onCleanup(@()path(prior));
addpath(fullfile(stageRoot,'04_code','matlab'));
cfg=jsondecode(fileread(fullfile(stageRoot,'02_protocol','protocol.json')));
fp=cfg.fatigue_parameters;
validateattributes(fp.beta_base,{'numeric'},{'scalar','positive','finite'});
validateattributes(fp.S_corr_MPa,{'numeric'},{'scalar','positive','finite'});
validateattributes(fp.thickness_reference_mm,{'numeric'},{'scalar','positive','finite'});
validateattributes(fp.thickness_exponent,{'numeric'},{'scalar','nonnegative','finite'});
fatigue_intercepts(45,fp);fatigue_intercepts(71,fp);
if ismember(action,{'all','formal','extensions'})
    [a3,a5]=fatigue_intercepts(45,fp);[b3,b5]=fatigue_intercepts(71,fp);
    assert(fp.beta_base==1.265&&fp.S_corr_MPa==345&&fp.thickness_reference_mm==25&&fp.thickness_exponent==.25 ...
        &&a3==11.261&&a5==14.101&&b3==11.855&&b5==15.091, ...
        'Fatigue:FormalParameters','Formal archive comparison binds to inherited constants; use modules/smoke or explicitly labelled sensitivity for alternatives.');
end
oldRng=rng;rngCleanup=onCleanup(@()rng(oldRng));rng(cfg.random_seed,'twister');
logDir=fullfile(stageRoot,'08_verification','matlab_runs');if ~isfolder(logDir),mkdir(logDir);end
stamp=char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss_SSS'));
logFile=fullfile(logDir,['calculation_' action '_' stamp '.log']);diary(logFile);diaryCleanup=onCleanup(@()diary('off'));
fprintf('Fatigue analysis | %s | MATLAB %s | %s\n',cfg.version,version,action);timer=tic;
if strcmp(action,'all'),actions={'input','modules','smoke','formal','local','extensions','figures'};
elseif strcmp(action,'figures'),actions={'figures'};else,actions={'input',action};end
results=struct([]);
try
    for ai=1:numel(actions)
        item=executeAction(actions{ai},logical(force),stageRoot,cfg,logDir);
        if isempty(results),results=item;else,results(end+1)=item;end
    end
    report=struct('Status','executed_successfully','Action',action,'MATLABExecution',true, ...
        'MATLABVersion',version,'CompatibilityTarget','R2024b','Protocol',cfg.version, ...
        'ElapsedSeconds',toc(timer),'CompletedUTC',utcNow(),'Results',results,'Log',logFile, ...
        'Interpretation','Numerical implementation and reanalysis of archived tower and connection responses.');
    fatigue_write_json(fullfile(logDir,['calculation_' action '_' stamp '.json']),report);
catch e
    report=struct('Status','failed','Action',action,'MATLABExecution',true,'CompletedUTC',utcNow(), ...
        'ElapsedSeconds',toc(timer),'CompletedActions',results,'ErrorIdentifier',e.identifier,'ErrorMessage',e.message);
    fatigue_write_json(fullfile(logDir,['calculation_' action '_' stamp '_failed.json']),report);rethrow(e)
end
end
function item=executeAction(action,force,stageRoot,cfg,logDir)
[key,~]=identity(action,stageRoot);cache=fullfile(logDir,['cache_' action '.json']);
if ~force&&isfile(cache)
    previous=jsondecode(fileread(cache));ok=isfield(previous,'CacheKey')&&strcmp(previous.CacheKey,key)&&~isempty(previous.Outputs);
    if ok
        for j=1:numel(previous.Outputs)
            f=fullfile(stageRoot,previous.Outputs(j).Path);
            if ~isfile(f)||~strcmp(shaFile(f),previous.Outputs(j).SHA256),ok=false;break;end
        end
    end
    if ok
        item=struct('Action',action,'Status','verified_cache_hit','CacheKey',key,'ElapsedSeconds',0);
        fprintf('%s: existing MATLAB run verified by content hashes.\n',action);return
    end
end
timer=tic;
switch action
    case 'input'
        payload=fatigue_prepare_spectra(stageRoot);folder=fullfile(stageRoot,'05_results','matlab','input');
    case 'modules'
        payload=moduleChecks(stageRoot,cfg);folder=fullfile(stageRoot,'05_results','matlab','modules');
    case {'smoke','formal'}
        payload=fatigue_controlled(stageRoot,cfg,action);folder=fullfile(stageRoot,'05_results','matlab',action);
        if strcmp(action,'formal'),payload.Archive=fatigue_archive(stageRoot,cfg);end
    case 'extensions'
        payload=fatigue_extensions(stageRoot,cfg);folder=fullfile(stageRoot,'05_results','matlab','extensions');
    case 'local'
        payload=fatigue_local(stageRoot,true);folder=fullfile(stageRoot,'03_local_only','results_matlab');
    case 'figures'
        payload=fatigue_figures(stageRoot,cfg);folder=fullfile(stageRoot,'06_figures','matlab');
end
paths=filesBelow(folder);assert(~isempty(paths),'Fatigue:MissingOutput','No output files.');records=struct([]);
for j=1:numel(paths)
    r=struct('Path',relative(paths{j},stageRoot),'SHA256',shaFile(paths{j}));
    if isempty(records),records=r;else,records(end+1)=r;end
end
[key,bindings]=identity(action,stageRoot);
record=struct('Action',action,'Mode',action,'CacheKey',key,'MATLABExecution',true, ...
    'Status','executed_outputs_hashed','CompletedUTC',utcNow(),'SourceBindings',bindings, ...
    'Outputs',records,'Result',payload,'ElapsedSeconds',toc(timer));
fatigue_write_json(cache,record);item=struct('Action',action,'Status','executed_outputs_hashed','CacheKey',key,'ElapsedSeconds',toc(timer));
end
function report=moduleChecks(stageRoot,cfg)
spectra=fatigue_read_spectra(fullfile(stageRoot,'05_results','matlab','input','spectra_bins.csv'));fp=cfg.fatigue_parameters;
checks=struct([]);rng(410,'twister');
for k=1:80
    sp=spectra{1+mod(k,2)};endpoints=sort(-3e-9+6e-9*rand(1,2));
    [L,U]=fatigue_interval(endpoints(1),endpoints(2),sp,fp.beta_base,fp.S_corr_MPa,45,fp);
    D=fatigue_damage(linspace(endpoints(1),endpoints(2),101),sp,fp.beta_base,fp.S_corr_MPa,45,fp);
    flipped=sp;flipped(:,1)=-flipped(:,1);
    delta=fatigue_damage(endpoints,sp,fp.beta_base,fp.S_corr_MPa,45,fp)-fatigue_damage(-endpoints,flipped,fp.beta_base,fp.S_corr_MPa,45,fp);
    err=max([0,L-min(D),max(D)-U]);pol=max(abs(delta));assert(err<1e-10&&pol<1e-10,'Fatigue:ModuleBounds','Kernel/interval check failed.');
    row=struct('Case',k,'IntervalViolation',err,'PolarityDifference',pol);
    if isempty(checks),checks=row;else,checks(end+1)=row;end
end
assert(isinf(fatigue_damage(345,[1,0,1],1.265,345,45)),'Fatigue:Pole','Positive-count zero-range pole missed.');
assert(fatigue_damage(345,[1,0,0],1.265,345,45)==0,'Fatigue:ZeroCount','Zero-count bin constrained the domain.');
assert(fatigue_damage(0,[1,0,1],1.265,345,45)==0,'Fatigue:ZeroA','Zero coefficient must yield zero.');
bad={@()fatigue_damage(NaN,[0,1,1],1,345,45),@()fatigue_damage(1,[0,-1,1],1,345,45), ...
    @()fatigue_damage(1,[0,1,-1],1,345,45),@()fatigue_damage(1,[NaN,1,1],1,345,45), ...
    @()fatigue_interval(1,0,[0,1,1],1,345,45)};
for i=1:numel(bad)
    failed=false;
    try
        bad{i}();
    catch
        failed=true;
    end
    assert(failed,'Fatigue:InvalidInputAccepted','Invalid input was not rejected.');
end
base=fatigue_damage(1,[1,2,3],1.265,345,45,fp);changed=fp;changed.sn_classes.other.log10_a1=fp.sn_classes.other.log10_a1+.1;
changed.sn_classes.other.log10_a2=fp.sn_classes.other.log10_a2+.1;
assert(abs(fatigue_damage(1,[1,2,3],1.265,345,45,changed)/base-10^(-.1))<1e-12,'Fatigue:ConfigIntercept','SN parameters not applied.');
assert(fatigue_damage(1,[1,2,3],1.265,400,45,fp)~=base,'Fatigue:ConfigScorr','Scorr not applied.');
probeCfg=cfg;probeCfg.controlled_benchmark.maximum_series_order=0;
mo=struct('S',1,'Sinv',1,'Ebase',0,'F',[fp.S_corr_MPa,0],'H',1);
probeSpectra={[1,0,1],[0,1,1]};probe=fatigue_screen(mo,0,1,probeSpectra,probeCfg,true);
assert(strcmp(probe.Decision,'domain_invalid')&&probe.Fallback,'Fatigue:DomainClassification','Pole classified as pass or fail.');
mo.F=[.9*fp.S_corr_MPa,0];mo.Ebase=1;probeSpectra{1}=[1,1,1];
probe=fatigue_screen(mo,.4,1,probeSpectra,probeCfg,true);
assert(probe.Fallback&&~probe.History(1).DomainValid&&probe.DomainValid&&~strcmp(probe.Decision,'domain_invalid'), ...
    'Fatigue:FiniteFallback','A pole-crossing enclosure must refine or fall back to a finite reference.');
out=fullfile(stageRoot,'05_results','matlab','modules');if ~isfolder(out),mkdir(out);end
writetable(struct2table(checks),fullfile(out,'module_checks.csv'));
report=struct('Status','executed_and_checked','MATLABExecution',true,'Intervals',80,'GridEvaluations',8080, ...
    'RejectedInvalidInputs',numel(bad),'BoundaryChecks',3,'ParameterChecks',2,'ScreeningDomainChecks',2, ...
    'MaxIntervalViolation',max([checks.IntervalViolation]),'MaxPolarityDifference',max([checks.PolarityDifference]));
fatigue_write_json(fullfile(out,'module_run.json'),report);
end
function [key,records]=identity(action,stageRoot)
project=fileparts(stageRoot);code=filesBelow(fullfile(stageRoot,'04_code','matlab'));files=code;
files{end+1}=fullfile(stageRoot,'02_protocol','protocol.json');
files{end+1}=fullfile(project,'Submission Materials','Code and Data','Raw_Data','original_matlab','data','Markov_matrices.xlsx');
if ismember(action,{'smoke','formal'}),files{end+1}=fullfile(stageRoot,'05_results',action,'benchmark_model_entries.csv');end
if ismember(action,{'formal','extensions'})
    data=fullfile(project,'Submission Materials','Code and Data');
    files{end+1}=fullfile(data,'expected_target','global_coverage','all_four_step_decomposition.csv');
    d=dir(fullfile(data,'assembled_model','beam_model','reference','formal_continuous','04_results','formal','**','member_summary.csv'));
    for i=1:numel(d),files{end+1}=fullfile(d(i).folder,d(i).name);end
end
if strcmp(action,'extensions')
    files{end+1}=fullfile(project,'scalar_analysis','07_extensions','joint_loading_nonidentifiability','protocol.json');
end
if strcmp(action,'local')
    p=fullfile(stageRoot,'03_local_only','protocol.json');files{end+1}=p;lc=jsondecode(fileread(p));
    root=fullfile(project,lc.SourceRootRelativeToProject);input=fullfile(root,lc.InputRelativeToSourceRoot);
    manifest=fullfile(fileparts(input),'source_manifest.json');mf=jsondecode(fileread(manifest));X=jsondecode(fileread(input));
    files=[files,{input,manifest,fullfile(root,X.PlanPath)}];
    for j=1:numel(mf.Files),files{end+1}=fullfile(root,mf.Files(j).Path);end
end
if strcmp(action,'figures')
    files=[files,filesBelow(fullfile(stageRoot,'05_results')),filesBelow(fullfile(stageRoot,'03_local_only')), ...
        filesBelow(fullfile(stageRoot,'07_extensions')),filesBelow(fullfile(stageRoot,'01_scientific_audit')), ...
        filesBelow(fullfile(project,'scalar_analysis','06_figures','Figure06_conditional_budget'))];
    captions=dir(fullfile(stageRoot,'06_figures','Figure*','caption.md'));
    for j=1:numel(captions),files{end+1}=fullfile(captions(j).folder,captions(j).name);end
end
files=sort(unique(files));records=struct([]);parts={'MATLAB-CACHE',action,version,computer};
for i=1:numel(files)
    assert(isfile(files{i}),'Fatigue:MissingBoundInput','Required input is absent: %s',files{i});
    rel=relative(files{i},project);sha=shaFile(files{i});row=struct('PathRelativeToProject',rel,'SHA256',sha);
    if isempty(records),records=row;else,records(end+1)=row;end
    parts{end+1}=[rel '|' sha];
end
key=shaText(strjoin(parts,'|'));
end
function files=filesBelow(folder)
files={};if ~isfolder(folder),return;end
d=dir(fullfile(folder,'**','*'));for i=1:numel(d),if ~d(i).isdir,files{end+1}=fullfile(d(i).folder,d(i).name);end,end
end
function path=relative(file,root)
file=strrep(char(file),'\','/');root=strrep(char(root),'\','/');if endsWith(root,'/'),root=root(1:end-1);end
assert(startsWith(file,[root '/']),'Fatigue:Path','Path is outside the declared project.');path=file(numel(root)+2:end);
end
function hash=shaFile(file)
md=java.security.MessageDigest.getInstance('SHA-256');fid=fopen(file,'rb');assert(fid>=0);closer=onCleanup(@()fclose(fid));
while true,b=fread(fid,1048576,'*uint8');if isempty(b),break;end;md.update(b);end
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function hash=shaText(value)
md=java.security.MessageDigest.getInstance('SHA-256');md.update(unicode2native(value,'UTF-8'));
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
function value=utcNow()
value=char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z'''));
end

function report = run_si_reproduction(action,force,outputRoot)
if nargin<1||isempty(action),action='modules';end
if nargin<2||isempty(force),force=true;end
action=validatestring(action,{'modules','smoke','formal','local','extensions','domain_tests'});
root=fileparts(mfilename('fullpath'));
if nargin<3||isempty(outputRoot)
    stamp=char(datetime('now','TimeZone','UTC','Format','yyyyMMdd_HHmmss_SSS'));
    outputRoot=fullfile(fileparts(root),'calculation_outputs',['matlab_' stamp]);
end
validateattributes(force,{'logical','numeric'},{'scalar','real','finite'});
assert(ismember(force,[0 1]),'Reproduction:Force','FORCE must be logical.');
assert(usejava('jvm'),'Reproduction:JVM','The standard MATLAB JVM is required.');
assert(~isMATLABReleaseOlderThan('R2024b'),'Reproduction:Release','R2024b or later required.');
if isfolder(outputRoot)
    entries=dir(outputRoot);
    assert(numel(entries)<=2,'Reproduction:Output','The output folder must be empty or absent.');
else
    mkdir(outputRoot);
end
manifest=readtable(fullfile(root,'provenance','runtime_manifest.csv'),'TextType','string');
work=fullfile(outputRoot,'workspace');mkdir(work);
for k=1:height(manifest)
    rel=char(manifest.RuntimePath(k));
    assert(~startsWith(rel,'/')&&isempty(regexp(rel,'(^|/)\.\.(/|$)|^[A-Za-z]:','once')), ...
        'Reproduction:Path','Runtime paths must be relative without parent traversal.');
    source=fullfile(root,strrep(char(manifest.Path(k)),'/',filesep));
    assert(strcmp(fileHash(source),char(manifest.SHA256(k))), ...
        'Reproduction:SourceHash','Delivered source/input hash mismatch.');
    target=fullfile(work,strrep(rel,'/',filesep));
    folder=fileparts(target);if ~isfolder(folder),mkdir(folder);end
    copyfile(source,target);
end
stageRoot=fullfile(work,'Data and Code','project_copy','fatigue_analysis');
prior=path;restorePath=onCleanup(@()path(prior));
addpath(fullfile(stageRoot,'04_code','matlab'));
if strcmp(action,'domain_tests')
    report=test_screen_domain();
else
    report=run_fatigue_analysis(action,logical(force),stageRoot);
end
report.PortableOutputRoot=outputRoot;
report.CompatibilityWorkspace=work;
report.InputManifestSHA256=fileHash(fullfile(root,'provenance','runtime_manifest.csv'));
end
function result=fileHash(name)
fid=fopen(name,'rb');assert(fid>=0,'Reproduction:Input','Cannot open source.');
closeFile=onCleanup(@()fclose(fid));bytes=fread(fid,Inf,'*uint8');
digest=java.security.MessageDigest.getInstance('SHA-256');
digest.update(bytes);values=typecast(digest.digest(),'uint8');
result=lower(reshape(dec2hex(values,2).',1,[]));
end

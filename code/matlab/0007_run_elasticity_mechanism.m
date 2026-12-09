function output = run_elasticity_mechanism(outputDir)
arguments
    outputDir (1,1) string = ""
end
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
if strlength(outputDir)==0
    outputDir = string(fullfile(here,'matlab_elasticity_results'));
end
if ~isfolder(outputDir), mkdir(outputDir); end
diary(fullfile(outputDir,'execution.log'));
diary on
cleanup = onCleanup(@() diary('off'));
tic;
data = fullfile(root,'Submission Materials','Code and Data');
binPath = fullfile(root,'scalar_analysis','05_results','spectra_bins.csv');
archivePath = fullfile(data,'expected_target','global_coverage','all_four_step_decomposition.csv');
bins = readtable(binPath,'TextType','string');
archive = readtable(archivePath,'TextType','string');
ix = archive.CaseID=="D17_section_legacy" & archive.Spectrum=="original" & archive.ElementID==148;
assert(nnz(ix)==1,'Expected one archived point.');
ref = archive(ix,:);
searchDir = fullfile(data,'assembled_model','beam_model','reference','formal_continuous','04_results','formal','D17_section_legacy');
paths = dir(fullfile(searchDir,'**','member_summary.csv'));
assert(numel(paths)==1,'Expected one section table.');
sectionPath = fullfile(paths(1).folder,paths(1).name);
sec = readtable(sectionPath,'TextType','string');
t = sec.T_mm(sec.ElementID==148);
assert(isscalar(t));
beta = 1.265*max(1,(t/25)^.25);
if ref.MemberClass==1
    a1=10^11.855; a2=10^15.091;
else
    a1=10^11.261; a2=10^14.101;
end
protocol = struct('Version','KERNEL-ELASTICITY-MATLAB', ...
    'Classification','Exploratory; archived fixed point; no new structural solves', ...
    'CreatedUTC',char(datetime('now','TimeZone','UTC')), ...
    'ActualMATLABVersion',version,'CorrectionScale_MPa',345, ...
    'DerivativeToleranceAbsolute',2e-5,'ClosureToleranceAbsolute',2e-12);
savejson(fullfile(outputDir,'protocol.json'),protocol);
rows = struct([]);
channels = ["My","Mz"]; variants = ["original","zero_mean"];
factors = linspace(.25,1.5,101);
for ch = channels
    bb = bins(bins.Channel==ch,:);
    m=bb.Mean_Nmm; r=bb.Range_Nmm; n=bb.Count;
    assert(all(n>0) && all(r>=0));
    a0 = ref.(char("SignedTransfer"+ch));
    assert(a0~=0);
    for variant = variants
        mm=m;
        if variant=="zero_mean", mm(:)=0; end
        for factor = factors
            a = a0*factor;
            [s,branch] = kernel(a,345,mm,r,n,beta,a1,a2);
            [da,ds,step] = central(a,345,mm,r,n,beta,a1,a2,branch);
            row = struct('Channel',ch,'Variant',variant,'ElementID',148, ...
                'MemberClass',ref.MemberClass,'CoefficientFactor',factor, ...
                'SignedCoefficient_MPa_per_Nmm',a,'BaselineCoefficient_MPa_per_Nmm',a0, ...
                'CorrectionScale_MPa',345,'Thickness_mm',t,'Beta',beta);
            fields = fieldnames(s);
            for k=1:numel(fields), row.(fields{k})=s.(fields{k}); end
            row.FiniteDifferenceA=da; row.FiniteDifferenceS=ds;
            row.FiniteDifferenceStep=step;
            row.DerivativeAbsoluteErrorA=abs(da-s.ElasticityA);
            row.DerivativeAbsoluteErrorS=abs(ds-s.ElasticityS);
            row.IdentityAbsoluteError=abs(s.ElasticityA+s.ElasticityS-s.SNElasticity);
            assert(row.DerivativeAbsoluteErrorA<protocol.DerivativeToleranceAbsolute);
            assert(row.DerivativeAbsoluteErrorS<protocol.DerivativeToleranceAbsolute);
            assert(row.IdentityAbsoluteError<protocol.ClosureToleranceAbsolute);
            assert(s.SNElasticity>=3-1e-12 && s.SNElasticity<=5+1e-12);
            if variant=="zero_mean", assert(s.ElasticityS==0); end
            rows(end+1)=row;
        end
    end
end
output=struct2table(rows);
writetable(output,fullfile(outputDir,'elasticity_decomposition.csv'));
writetable(output(abs(output.CoefficientFactor-1)<1e-12,:),fullfile(outputDir,'elasticity_baseline.csv'));
result=struct('Status','Executed and verified in MATLAB', ...
    'ActualVersion',version,'Rows',height(output),'ElapsedSeconds',toc, ...
    'MaxDerivativeAbsoluteErrorA',max(output.DerivativeAbsoluteErrorA), ...
    'MaxDerivativeAbsoluteErrorS',max(output.DerivativeAbsoluteErrorS), ...
    'MaxIdentityAbsoluteError',max(output.IdentityAbsoluteError), ...
    'MinimumDomainDenominator',min(output.MinimumDenominator), ...
    'NewStructuralSolves',0);
savejson(fullfile(outputDir,'validation.json'),result);
disp(result);
end
function [s,branch]=kernel(a,scorr,m,r,n,beta,a1,a2)
h=max(a*m/scorr,0); den=1-h;
assert(all(den>0),'Outside declared finite domain.');
x=beta*abs(a)*r./den; knee=sqrt(a2/a1);branch=x>=knee;
power=5*ones(size(x)); power(branch)=3;
d=n.*x.^5/a2; d(branch)=n(branch).*x(branch).^3/a1;
D=sum(d);assert(D>0,'Log elasticity undefined at zero damage.');
w=d/D;sn=sum(w.*power);amp=sum(w.*power.*h./den);
s=struct('Damage',D,'SNElasticity',sn,'MeanAmplification',amp, ...
    'ElasticityA',sum(w.*power./den),'ElasticityS',-amp, ...
    'MinimumDenominator',min(den),'TensileMeanDamageFraction',sum(w(h>0)), ...
    'AboveKneeDamageFraction',sum(w(branch)), ...
    'KneeRelativeDistance',min(abs(x-knee)/knee));
end
function [da,ds,step]=central(a,s,m,r,n,beta,a1,a2,base)
step=1e-5;
for attempt=1:8
    [p,bp]=kernel(a*exp(step),s,m,r,n,beta,a1,a2);
    [q,bq]=kernel(a*exp(-step),s,m,r,n,beta,a1,a2);
    [u,bu]=kernel(a,s*exp(step),m,r,n,beta,a1,a2);
    [v,bv]=kernel(a,s*exp(-step),m,r,n,beta,a1,a2);
    if isequal(bp,base)&&isequal(bq,base)&&isequal(bu,base)&&isequal(bv,base)
        da=(log(p.Damage)-log(q.Damage))/(2*step);
        ds=(log(u.Damage)-log(v.Damage))/(2*step);
        return
    end
    step=step*.1;
end
error('A differentiability boundary cannot be separated at tested precision.');
end
function savejson(path,value)
fid=fopen(path,'w','n','UTF-8');
assert(fid>0,'Cannot open output.'); cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(value,PrettyPrint=true));
end

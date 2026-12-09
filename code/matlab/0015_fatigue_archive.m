function result = fatigue_archive(stageRoot,cfg)
if nargin < 1 || isempty(stageRoot)
    stageRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
end
if nargin < 2 || isempty(cfg)
    cfg = jsondecode(fileread(fullfile(stageRoot,'02_protocol','protocol.json')));
end
clock = tic;
startedUtc = char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z'''));
projectRoot = fileparts(stageRoot);
dataRoot = fullfile(projectRoot,'Submission Materials','Code and Data');
out = fullfile(stageRoot,'05_results','matlab','formal');
if ~isfolder(out)
    mkdir(out);
end
source = fullfile(dataRoot,'expected_target','global_coverage','all_four_step_decomposition.csv');
archive = readtable(source,'VariableNamingRule','preserve','TextType','string');
key=archive.CaseID+"|"+archive.Spectrum+"|"+string(archive.ElementID);
assert(numel(unique(key))==height(archive),'Fatigue:DuplicateArchive','Duplicate dependent row keys.');
needed = {'CaseID','ElementID','MemberClass','Spectrum','SignedTransferMy', ...
    'SignedTransferMz','EnvelopeTransferMy','EnvelopeTransferMz','J4CommonSigned','JPlusMinus'};
assert(all(ismember(needed,archive.Properties.VariableNames)), ...
    'Fatigue:ArchiveColumns','Archived decomposition columns do not match.');
binsPath = fullfile(stageRoot,'05_results','matlab','input','spectra_bins.csv');
binTable = readtable(binsPath,'VariableNamingRule','preserve','TextType','string');
channels = ["My","Mz"];
specs = cell(1,2);
for c = 1:2
    selected = binTable.Channel == channels(c);
    assert(any(selected),'Fatigue:ArchiveChannel','Missing marginal spectrum.');
    specs{c} = [binTable.Mean_Nmm(selected),binTable.Range_Nmm(selected),binTable.Count(selected)];
end
memberRoot = fullfile(dataRoot,'assembled_model','beam_model','reference','formal_continuous','04_results','formal');
memberFiles = dir(fullfile(memberRoot,'**','member_summary.csv'));
caseIds = sort(unique(archive.CaseID));
transforms = ["original","paired_symmetric","zero_mean","mean_reversed"];
allBlocks = cell(numel(caseIds)*numel(transforms),1);
summaryRows = struct([]);
sources = strings(0,1);
block = 0;
for caseId = caseIds'
    matched = [];
    for ii = 1:numel(memberFiles)
        parent = fileparts(memberFiles(ii).folder);
        [~,folderCase] = fileparts(parent);
        if string(folderCase) == caseId
            matched(end+1) = ii;
        end
    end
    assert(isscalar(matched),'Fatigue:MemberVersion', ...
        'Each archived case must bind to exactly one inherited member_summary.csv.');
    memberPath = fullfile(memberFiles(matched).folder,memberFiles(matched).name);
    sources(end+1,1) = string(memberPath);
    members = readtable(memberPath,'VariableNamingRule','preserve','TextType','string');
    assert(numel(unique(members.ElementID)) == height(members), ...
        'Fatigue:DuplicateMember','Member IDs must be unique in each source summary.');
    for transformation = transforms
        selected = archive.CaseID == caseId & archive.Spectrum == transformation;
        records = archive(selected,:);
        assert(~isempty(records),'Fatigue:MissingTransform','Every declared transformed spectrum must be present.');
        [found,position] = ismember(records.ElementID,members.ElementID);
        assert(all(found),'Fatigue:MissingThickness','Every record needs an inherited member thickness.');
        thickness = members.T_mm(position);
        assert(all(isfinite(thickness) & thickness > 0), ...
            'Fatigue:ThicknessDomain','Thickness values must be finite and positive.');
        fp=cfg.fatigue_parameters;
        beta = fp.beta_base*max(1,(thickness/fp.thickness_reference_mm).^fp.thickness_exponent);
        cls = records.MemberClass;
        assert(all(ismember(cls,[1,2,3])),'Fatigue:MemberClass','Unknown member class.');
        n = height(records);
        signed = zeros(n,1);
        upper = zeros(n,1);
        polarity = zeros(n,1);
        noMean = zeros(n,1);
        positive = zeros(n,1);
        positiveFlip = zeros(n,1);
        for c = 1:2
            sp = specs{c};
            switch transformation
                case "paired_symmetric"
                    reflected = sp;
                    reflected(:,1) = -reflected(:,1);
                    sp(:,3) = sp(:,3)/2;
                    reflected(:,3) = reflected(:,3)/2;
                    sp = [sp;reflected];
                case "zero_mean"
                    sp(:,1) = 0;
                case "mean_reversed"
                    sp(:,1) = -sp(:,1);
            end
            transfer = records.(['SignedTransfer' char(channels(c))]);
            envelope = records.(['EnvelopeTransfer' char(channels(c))]);
            assert(all(isfinite(transfer)) && all(isfinite(envelope) & envelope >= 0), ...
                'Fatigue:TransferDomain','Transfer coefficients must be finite and envelopes nonnegative.');
            assert(all(abs(transfer)<=envelope+1e-20+1e-10*envelope), ...
                'Fatigue:EnvelopeCoverage','Stored transfer is outside the inherited envelope.');
            reflected = sp;
            reflected(:,1) = -reflected(:,1);
            zeroMean = sp;
            zeroMean(:,1) = 0;
            signed = signed+classDamage(transfer,sp,beta,fp,cls);
            upper = upper+max(classDamage(envelope,sp,beta,fp,cls),classDamage(-envelope,sp,beta,fp,cls));
            noMean = noMean+classDamage(transfer,zeroMean,beta,fp,cls);
            polarity = polarity+classDamage(-transfer,reflected,beta,fp,cls);
            positive = positive+classDamage(envelope,sp,beta,fp,cls);
            positiveFlip = positiveFlip+classDamage(envelope,reflected,beta,fp,cls);
        end
        assert(all(isfinite(signed)) && all(isfinite(upper)), ...
            'Fatigue:ArchivedFiniteDomain','An inherited record lies outside the finite kernel domain.');
        reproductionError = max([abs(signed-records.J4CommonSigned)./max(abs(records.J4CommonSigned),1e-300); ...
            abs(upper-records.JPlusMinus)./max(abs(records.JPlusMinus),1e-300)]);
        [a3,a5]=fatigue_intercepts(45,fp);[b3,b5]=fatigue_intercepts(71,fp);
        reproductionApplicable=fp.beta_base==1.265&&fp.S_corr_MPa==345&&fp.thickness_reference_mm==25 ...
            &&fp.thickness_exponent==.25&&a3==11.261&&a5==14.101&&b3==11.855&&b5==15.091;
        if reproductionApplicable
            assert(reproductionError < 2e-12,'Fatigue:ArchiveReproduction','Recalculated values disagree with the inherited archive.');
        end
        assert(max(abs(polarity-signed)) < 1e-10,'Fatigue:Polarity','Simultaneous coefficient/mean relabelling changed the index.');
        block = block+1;
        ratio = upper./max(signed,1e-300);
        allBlocks{block} = table(repmat(caseId,n,1),repmat(transformation,n,1),records.ElementID,cls, ...
            signed,upper,noMean,positive,positiveFlip,polarity-signed,ratio,positive+1e-12<signed, ...
            'VariableNames',{'CaseID','Spectrum','ElementID','MemberClass','Signed','SignCompleteUpper', ...
            'NoMeanAtSameArchivedPoint','PositiveEnvelope','RelabelledPositiveEnvelope','PolarityDifference', ...
            'BoundRatio','PositiveEnvelopeBelowSigned'});
        row = struct('CaseID',char(caseId),'Spectrum',char(transformation), ...
            'Rows',n,'SignedMax',max(signed),'UpperMax',max(upper), ...
            'PositiveEnvelopeMax',max(positive),'RelabelledPositiveEnvelopeMax',max(positiveFlip), ...
            'Violations',sum(positive+1e-12<signed),'MaxBoundRatio',max(ratio), ...
            'MedianBoundRatio',median(ratio),'MaxReproductionRelativeError',reproductionError, ...
            'ReproductionApplicable',reproductionApplicable);
        if isempty(summaryRows),summaryRows=row;else,summaryRows(end+1)=row;end
    end
end
memberAnalysis = vertcat(allBlocks{1:block});
assert(height(memberAnalysis) == height(archive),'Fatigue:ArchiveCoverage','Not every inherited row was recalculated.');
summary = struct2table(summaryRows);
writetable(memberAnalysis,fullfile(out,'archive_member_analysis.csv'));
writetable(summary,fullfile(out,'archive_summary.csv'));
result = struct('status','executed_and_numerically_verified','matlab_version',version, ...
    'matlab_release',version('-release'),'rows',height(memberAnalysis), ...
    'cases',numel(caseIds),'transformed_spectra',numel(transforms), ...
    'max_relative_error',max(summary.MaxReproductionRelativeError), ...
    'maximum_polarity_difference',max(abs(memberAnalysis.PolarityDifference)), ...
    'new_structural_solves',0,'independent_material_point_search',false, ...
    'classification','Exploratory reanalysis of inspected archived coefficients and marginal spectra', ...
    'decomposition_source',source,'portable_spectra_source',binsPath,'member_sources',sources, ...
    'started_utc',startedUtc,'elapsed_seconds',toc(clock), ...
    'finished_utc',char(datetime('now','TimeZone','UTC','Format','yyyy-MM-dd''T''HH:mm:ss.SSS''Z''')));
fid = fopen(fullfile(out,'archive_run.json'),'w','n','UTF-8');
assert(fid >= 0,'Fatigue:ArchiveOutput','Could not open archive run metadata file.');
cleaner = onCleanup(@() fclose(fid));
fprintf(fid,'%s',jsonencode(result,PrettyPrint=true));
end
function d = classDamage(a,bins,beta,fp,cls)
d = zeros(size(a));
for group = unique(cls)'
    selected = cls == group;
    if group == 1
        fat = 71;
    else
        fat = 45;
    end
    d(selected) = fatigue_damage(a(selected),bins,beta(selected),fp.S_corr_MPa,fat,fp);
end
end

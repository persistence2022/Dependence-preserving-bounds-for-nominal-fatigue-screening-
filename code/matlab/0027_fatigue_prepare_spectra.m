function result = fatigue_prepare_spectra(stageRoot)
source=fullfile(fileparts(stageRoot),'Submission Materials','Code and Data','Raw_Data','original_matlab','data','Markov_matrices.xlsx');
out=fullfile(stageRoot,'05_results','matlab','input');if ~isfolder(out),mkdir(out);end
channels=["My","Mz"];blocks=cell(2,1);qc=struct([]);
for c=1:2
    sheet=char(channels(c));
    means=readmatrix(source,'Sheet',sheet,'Range','A3:A130');
    ranges=readmatrix(source,'Sheet',sheet,'Range','B2:DY2');
    counts=readmatrix(source,'Sheet',sheet,'Range','B3:DY130');
    assert(isequal(size(means),[128,1])&&isequal(size(ranges),[1,128])&&isequal(size(counts),[128,128]), ...
        'Fatigue:RawSpectrumShape','Unexpected raw numeric region.');
    assert(all(isfinite(means))&&all(isfinite(ranges))&&all(isfinite(counts),'all'), ...
        'Fatigue:RawMissingCell','Missing/nonfinite numeric spectrum cell; no implicit zero-fill.');
    assert(all(ranges>=0)&&all(counts>=0,'all'),'Fatigue:RawSpectrumSign','Negative range or count.');
    [ii,jj]=find(counts>0);index=sub2ind(size(counts),ii,jj);n=counts(index);m=1e6*means(ii);r=1e6*ranges(jj)';
    blocks{c}=table(repmat(channels(c),numel(n),1),m,r,n,'VariableNames',{'Channel','Mean_Nmm','Range_Nmm','Count'});
    row=struct('Channel',sheet,'NumericCellsChecked',16640,'PositiveBins',numel(n), ...
        'TotalCount',sum(n),'ZeroRangePositiveBins',sum(r==0),'SourceUnitScaleToNmm',1e6);
    if isempty(qc),qc=row;else,qc(end+1)=row;end
end
writetable(vertcat(blocks{:}),fullfile(out,'spectra_bins.csv'));writetable(struct2table(qc),fullfile(out,'spectra_qc.csv'));
result=struct('Status','executed_and_checked','MATLABExecution',true,'Source',source,'Sheets',{qc}, ...
    'DataMeaning','Separate marginal bins only; no synchronous history recovered');
fatigue_write_json(fullfile(out,'spectra_run.json'),result);
end

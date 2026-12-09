function spectra = fatigue_read_spectra(file)
assert(isfile(file),'Fatigue:MissingSpectra','Missing portable spectra CSV: %s',file);
B=readtable(file,'TextType','string','VariableNamingRule','preserve');
assert(all(ismember({'Channel','Mean_Nmm','Range_Nmm','Count'},B.Properties.VariableNames)),'Fatigue:SpectrumColumns','Missing spectrum fields.');
assert(all(ismember(B.Channel,["My","Mz"])),'Fatigue:UnknownChannel','Unknown marginal channel.');
spectra=cell(1,2);channels=["My","Mz"];
for c=1:2
    selected=B.Channel==channels(c);assert(any(selected),'Fatigue:MissingChannel','Missing channel.');
    b=[B.Mean_Nmm(selected),B.Range_Nmm(selected),B.Count(selected)];
    assert(all(isfinite(b),'all')&&all(b(:,2)>=0)&&all(b(:,3)>=0),'Fatigue:SpectrumDomain','Invalid portable spectrum.');
    assert(any(b(:,3)>0),'Fatigue:EmptyChannel','No positive-count bins.');spectra{c}=b;
end
end

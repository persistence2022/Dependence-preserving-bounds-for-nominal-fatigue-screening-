function markov = lt_read_markov(workbook, sheet)
persistent cachePath cacheSheets cacheData
key = char(string(workbook));
sheetKey = char(string(sheet));
if isempty(cachePath) || ~strcmp(cachePath, key)
    cachePath = key;
    cacheSheets = {};
    cacheData = {};
end
hit = find(strcmp(cacheSheets, sheetKey), 1);
if ~isempty(hit)
    markov = cacheData{hit};
    return;
end
if ~isfile(workbook)
    error('LatticeTowerOptimization:MissingMarkovWorkbook', ...
        'Markov workbook not found: %s', workbook);
end
raw = readmatrix(workbook, 'Sheet', sheet, 'Range', 'A2:DY130');
if ~isequal(size(raw), [129, 129])
    error('LatticeTowerOptimization:InvalidMarkovMatrix', ...
        'Sheet %s must contain a 129-by-129 numeric block in A2:DY130.', sheet);
end
markov.Mean_kNm = raw(2:end, 1);
markov.Amplitude_kNm = raw(1, 2:end).';
markov.Cycles = raw(2:end, 2:end);
if any(~isfinite(markov.Mean_kNm)) || ...
        any(~isfinite(markov.Amplitude_kNm)) || ...
        any(~isfinite(markov.Cycles), 'all') || ...
        any(markov.Amplitude_kNm < 0) || any(markov.Cycles < 0, 'all')
    error('LatticeTowerOptimization:InvalidMarkovMatrix', ...
        'Sheet %s contains invalid axes or cycle counts.', sheet);
end
cacheSheets{end + 1} = sheetKey;
cacheData{end + 1} = markov;
end

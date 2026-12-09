function fatigue_write_json(file,value)
fid=fopen(file,'w','n','UTF-8');assert(fid>=0,'Fatigue:WriteJSON','Cannot write metadata.');
closer=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(value,PrettyPrint=true));
end

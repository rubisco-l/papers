function write_series_json(path, value)
% Save small JSON metadata for a completed analysis.
f = fopen(path,'w');
assert(f>=0,'Unable to write %s',path);
c = onCleanup(@()fclose(f));
fwrite(f,jsonencode(value,PrettyPrint=true));
end

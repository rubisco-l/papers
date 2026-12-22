function value=file_sha256(path)
% Streaming SHA-256 for small provenance files; raw LFP deliberately omitted.
f=fopen(path,'r');assert(f>=0,'Cannot open %s',path);c=onCleanup(@()fclose(f));md=java.security.MessageDigest.getInstance('SHA-256');while true,bytes=fread(f,1024*1024,'*uint8');if isempty(bytes),break,end;md.update(typecast(bytes,'int8'));end;raw=typecast(md.digest(),'uint8');value=lower(reshape(dec2hex(raw,2)',1,[]));
end

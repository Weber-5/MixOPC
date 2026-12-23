function v=sha256(file)
%SHA256 File digest without creating or changing project files.
id=fopen(file,'rb');assert(id>=0,'Missing source file %s',file);
cleanup=onCleanup(@()fclose(id)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(id)
    b=fread(id,1048576,'*int8');if ~isempty(b),md.update(b);end
end
v=string(lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[])));
end

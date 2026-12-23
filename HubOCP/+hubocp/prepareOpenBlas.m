function path=prepareOpenBlas()
%PREPAREOPENBLAS Stage the tested Windows LP64 pair in the user cache.
% Explicit opt-in for this particular CasADi 3.7.2 build and MSYS2 Ipopt
% 3.14.20. This function does not alter the environment or load the pair.
assert(ispc && strcmp(computer('arch'),'win64') && usejava('jvm'), ...
    'hubocp:Provider','This tested pair requires 64-bit Windows MATLAB with a JVM.');
ad=getenv('CASADI_MATLAB');
if isempty(ad),ad=fileparts(which('casadiMEX'));end
source=fullfile(ad,'libcasadi-tp-openblas.dll');
pin="7b78accfffba19f8738d701ce3f2420c9b120be5c921bf45c337dbb37720df75";
assert(~isempty(ad)&&isfile(source)&&hubocp.sha256(source)==pin,'hubocp:Provider', ...
    'The tested CasADi OpenBLAS binary was not found. Keep the installed BLAS pair.');
path=fullfile(prefdir,'HubOCP','lp64',char(pin));
if ~isfolder(path),mkdir(path);end
file=java.io.RandomAccessFile(fullfile(path,'setup.lock'),'rw');
cleanup=onCleanup(@()file.close()); %#ok<NASGU>
lock=file.getChannel().lock();
for name={'libblas.dll','liblapack.dll'}
    target=fullfile(path,name{1});
    if ~isfile(target)
        [ok,msg]=copyfile(source,target);
        assert(ok,'hubocp:Provider','Cannot stage local BLAS pair. %s',msg);
    end
    assert(hubocp.sha256(target)==pin,'hubocp:Provider','Unexpected contents in local BLAS cache.');
end
lock.release();
end

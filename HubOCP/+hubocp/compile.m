function [fn,seconds]=compile(functions,opt)
%COMPILE Cache a MATLAB gateway by graph, ABI, driver source and thread count.
% K and interval endpoints are runtime inputs, so refinement does not rebuild.
here=fileparts(mfilename('fullpath')); driver=fullfile(here,'batch.c');
root=fullfile(prefdir,'HubOCP','sparse-kernels');
if ~isfolder(root),mkdir(root);end
md=java.security.MessageDigest.getInstance('SHA-256');
id=[char(hubocp.sha256(driver)) char(hubocp.sha256(mfilename('fullpath')+".m")) ...
    version computer mexext num2str(opt.threads) char(casadi.CasadiMeta.version())];
md.update(uint8(id));
for k=1:numel(functions),md.update(uint8(functions{k}.serialize()));end
key=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
name=['hocp_' key(1:24)];binary=fullfile(root,[name '.' mexext]);data=fullfile(root,[name '.mat']);
seconds=0;
if ~(isfile(binary)&&isfile(data))
    file=java.io.RandomAccessFile(fullfile(root,[name '.lock']),'rw');
    unlock=onCleanup(@()file.close()); %#ok<NASGU>
    lock=file.getChannel().lock();
    if ~(isfile(binary)&&isfile(data))
        started=tic;
        build(functions,opt.threads,driver,name,binary);
        digest=hubocp.sha256(binary);
        save(data,'key','digest');
        seconds=toc(started);
    end
    lock.release();
end
q=load(data,'digest','key');
assert(strcmp(key,q.key)&&q.digest==hubocp.sha256(binary),'hubocp:Cache','Compiled graph does not match its cache entry.');
if ~strcmpi(which(name),binary),addpath(root,'-begin');rehash;end
assert(strcmpi(which(name),binary),'hubocp:Shadow','Kernel path mismatch.');
fn=str2func(name);
end

function build(functions,threads,driver,name,binary)
here=pwd;work=tempname;mkdir(work);back=onCleanup(@()cd(here));cd(work);
cg=casadi.CodeGenerator('model.c',struct('with_header',true,'with_mem',false));
sizes=zeros(1,3);w=1;iw=1;arg=3;res=1;
for k=1:numel(functions)
    f=functions{k};cg.add(f);
    sizes(k)=f.size1_out(0);
    w=max(w,f.sz_w());iw=max(iw,f.sz_iw());arg=max(arg,f.sz_arg());res=max(res,f.sz_res());
end
cg.generate();
file=fopen('config.h','wt');
assert(file>0,'hubocp:Build','Could not write MEX configuration.');
fprintf(file,'#define INPUT_V %d\n#define OUTPUT_V %d\n#define OUTPUT_J %d\n#define OUTPUT_H %d\n', ...
    functions{1}.size1_in(0),sizes(1),sizes(2),sizes(3));
fprintf(file,'#define HAS_HESS %d\n#define N_THREADS %d\n',numel(functions)==3,threads);
fprintf(file,'#define WORK_REAL %d\n#define WORK_INT %d\n#define WORK_ARG %d\n#define WORK_RES %d\n',w,iw,arg,res);
fclose(file);
copyfile(driver,'batch.c');
cc=mex.getCompilerConfigurations('C','Selected');
assert(~isempty(cc),'hubocp:Build','Configure a C compiler for MATLAB mex.');
extra={};gcc=contains(cc.Name,'GNU')||contains(cc.Name,'MinGW');
if gcc
    extra={'COPTIMFLAGS=-O2 -fno-math-errno -DNDEBUG'};
end
if threads>1
    assert(gcc,'hubocp:Build','Parallel MEX requires an OpenMP-enabled GCC compiler.');
    extra=[extra {'CFLAGS=$CFLAGS -fopenmp','LDFLAGS=$LDFLAGS -fopenmp'}];
end
mex('-R2018a',extra{:},'-output',name,'batch.c','model.c');
bin=[name '.' mexext];copyfile(bin,binary);
% Only remove temporary files created by this build.
delete('config.h','batch.c','model.c','model.h',bin);
cd(here);clear back
if numel(dir(work))==2,rmdir(work);end
end

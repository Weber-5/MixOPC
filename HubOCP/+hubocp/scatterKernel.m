function fn=scatterKernel()
%SCATTERKERNEL Compile the small, model-independent CSC kernel on request.
source=fullfile(fileparts(mfilename('fullpath')),'scatter.c');
digest=char(hubocp.sha256(source));
name=['hubscatter_' digest(1:24) '_' version('-release')];
root=fullfile(prefdir,'HubOCP','sparse-kernels');
if ~isfolder(root),mkdir(root);end
target=fullfile(root,[name '.' mexext]);
if ~isfile(target)
    handle=java.io.RandomAccessFile(fullfile(root,[name '.lock']),'rw');
    cleanup=onCleanup(@()handle.close()); %#ok<NASGU>
    lock=handle.getChannel().lock();
    if ~isfile(target)
        assert(~isempty(mex.getCompilerConfigurations('C','Selected')), ...
            'hubocp:Build','Configure a MATLAB MEX C compiler or use assembly="matlab".');
        mex('-R2018a','-outdir',root,'-output',name,source);
    end
    lock.release();
end
if ~strcmpi(which(name),target),addpath(root,'-begin');rehash;end
assert(strcmpi(which(name),target),'hubocp:Shadow','Unexpected scatter binary.');
fn=str2func(name);
end

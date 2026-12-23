function env=initialize(solver)
%INITIALIZE Verify the loaded IPOPT, linear solver and CasADi in this session.
% Call before opening an unrelated IPOPT interface in a fresh MATLAB session.
if nargin==0,solver='ma57';end
solver=hubocp.linearSolver(solver);
persistent cached
requested=getenv('HUB_IPOPT_VERSION');
provider=getenv('HUB_LINALG_DIR');
if ~isempty(provider) && strcmp(requested,'3.14.4')
    error('hubocp:Provider','Use the toolbox BLAS/LAPACK pair with the 3.14.4 Windows build.');
end
if ~isempty(cached)&&strcmp(cached.linearSolver,solver)&&strcmpi(which('ipopt'),cached.ipopt)&& ...
        strcmpi(which('casadiMEX'),cached.casadiMex)&&strcmpi(which('ipopt_win_mingw'),cached.ipoptMex)
    assert((isempty(requested)||strcmp(requested,cached.ipoptVersion))&&strcmp(provider,cached.provider), ...
        'hubocp:Runtime','Change Ipopt or BLAS builds only in fresh MATLAB sessions.');
    env=cached;return
end
ip=getenv('IPOPT_MATLAB');
if isempty(ip)&&ispc&&isempty(which('ipopt'))
    ip=fullfile(getenv('APPDATA'),'MathWorks','MATLAB Add-Ons','Toolboxes','IPOPT-toolbox');
end
if ~isempty(ip)
    if isfolder(fullfile(ip,'lib')),addpath(fullfile(ip,'lib'),'-begin');else,addpath(ip,'-begin');end
    bindir=fullfile(ip,'bin','windows_mingw');
    if ispc&&isfolder(bindir),addpath(bindir,'-begin');end
end
assert(~isempty(which('ipopt')),'hubocp:Runtime','Put mexIPOPT on the MATLAB path or set IPOPT_MATLAB.');
env=struct('ipopt',which('ipopt'),'ipoptMex',which('ipopt_win_mingw'), ...
    'matlab',version,'platform',computer,'ompThreads',getenv('OMP_NUM_THREADS'), ...
    'blasThreads',getenv('OPENBLAS_NUM_THREADS'),'mklThreads',getenv('MKL_NUM_THREADS'));
% Only within this process. The older pthread DLL shipped with CasADi lacks
% clock_gettime64 required by MSYS2 gfortran. Keep CasADi's C++ runtime.
runtime=getenv('HUB_RUNTIME_BIN');
if isempty(runtime)&&ispc,runtime=fullfile(getenv('SystemDrive'),'msys64','mingw64','bin');end
pthread=fullfile(runtime,'libwinpthread-1.dll');
if ispc && usejava('jvm') && isfile(pthread) && ~strcmp(requested,'3.14.4')
    java.lang.System.load(pthread);
end
try
    ad=getenv('CASADI_MATLAB');
    if ~isempty(ad)
        assert(isfile(fullfile(ad,['casadiMEX.' mexext])), ...
            'hubocp:Runtime','CASADI_MATLAB must contain casadiMEX for this platform.');
        addpath(ad,'-begin');
    end
    env.casadi=char(casadi.CasadiMeta.version());
catch err
    error('hubocp:Runtime','Cannot load CasADi. Start a clean MATLAB process and initialize the backend first. %s',err.message);
end
env.casadiMex=which('casadiMEX');
env.provider=provider;
if ~isempty(provider)
    % For an explicitly provisioned, ABI-compatible Windows LP64 pair only.
    % Never overwrite a system library or adjust the machine search path.
    assert(ispc&&usejava('jvm')&&java.io.File(provider).isAbsolute(), ...
        'hubocp:Provider','HUB_LINALG_DIR requires an absolute Windows path and the JVM.');
    blas=char(java.io.File(fullfile(provider,'libblas.dll')).getCanonicalPath());
    lapack=char(java.io.File(fullfile(provider,'liblapack.dll')).getCanonicalPath());
    assert(isfile(blas)&&isfile(lapack),'hubocp:Provider','Incomplete BLAS/LAPACK pair.');
    existing=System.Diagnostics.Process.GetCurrentProcess().Modules;
    for i=0:existing.Count-1
        m=existing.Item(i);
        if strcmpi(char(m.ModuleName),'libblas.dll') || strcmpi(char(m.ModuleName),'liblapack.dll')
            assert(any(strcmpi(char(m.FileName),{blas,lapack})),'hubocp:Provider', ...
                'Another BLAS/LAPACK pair is already loaded. Use a fresh MATLAB process.');
        end
    end
    try
        java.lang.System.load(blas);
        java.lang.System.load(lapack);
    catch err
        error('hubocp:Provider','Cannot load the LP64 pair. Start a new process with a compatible runtime. %s',err.message);
    end
end
env.hsl='';
[status,log]=probe(env.hsl,solver);
if status==-12 && contains(log,'DYNAMIC_LIBRARY_FAILURE') && startsWith(solver,'ma')
    % Some Windows packages ship IPOPT with dynamic HSL loading, others
    % link it at build time and reject the hsllib option.
    env.hsl=getenv('HUB_HSL_DLL');
    if isempty(env.hsl)&&ispc && isfile(fullfile(runtime,'libcoinhsl-2.dll'))
        env.hsl=fullfile(runtime,'libcoinhsl-2.dll');
    end
    if isfile(env.hsl),[status,log]=probe(env.hsl,solver);end
end
token=regexp(log,'Ipopt version ([^, ]+), running with linear solver (\w+)','tokens','once');
assert(status==0 && ~isempty(token) && strcmpi(token{2},solver), ...
    'hubocp:UnavailableSolver','IPOPT could not solve the probe with %s. %s',solver,log(1:min(1400,end)));
env.ipoptVersion=token{1};env.linearSolver=solver;
assert(isempty(requested)||strcmp(requested,env.ipoptVersion),'hubocp:Runtime', ...
    'Requested IPOPT %s but loaded %s. Use a fresh MATLAB session.',requested,env.ipoptVersion);
env.ipoptDLL='';env.hslDLL='';env.blasDLL='';env.lapackDLL='';env.mumpsDLL='';
if ispc && usejava('jvm')
    proc=System.Diagnostics.Process.GetCurrentProcess(); all=proc.Modules;
    for k=0:all.Count-1
        mod=all.Item(k);
        if strcmpi(char(mod.ModuleName),'libipopt-3.dll'),env.ipoptDLL=char(mod.FileName);end
        if contains(lower(char(mod.ModuleName)),'coinhsl'),env.hslDLL=char(mod.FileName);end
        if strcmpi(char(mod.ModuleName),'libblas.dll'),env.blasDLL=char(mod.FileName);end
        if strcmpi(char(mod.ModuleName),'liblapack.dll'),env.lapackDLL=char(mod.FileName);end
        if contains(lower(char(mod.ModuleName)),'coinmumps'),env.mumpsDLL=char(mod.FileName);end
    end
end
if isempty(env.hslDLL),env.hslDLL=env.hsl;end
if ~isempty(provider)
    assert(strcmpi(blas,env.blasDLL)&&strcmpi(lapack,env.lapackDLL), ...
        'hubocp:Provider','BLAS/LAPACK resolution mismatch. Use a new MATLAB process.');
    env.blasSHA256=hubocp.sha256(blas);
    env.lapackSHA256=hubocp.sha256(lapack);
end
cached=env;
end

function [status,log]=probe(hsl,solver)
fun=struct('objective',@(x)sum(x.^2),'gradient',@(x)2*x, ...
    'jacobianstructure',@()sparse([1 1]),'jacobian',@(x)sparse([1 1]), ...
    'constraints',@(x)sum(x)-1,'hessianstructure',@()speye(2), ...
    'hessian',@(x,s,l)2*s*speye(2));
o.lb=[-2;-2];o.ub=[2;2];o.cl=0;o.cu=0;
o.ipopt=struct('linear_solver',solver,'print_level',5,'max_iter',30);
if ~isempty(hsl),o.ipopt.hsllib=hsl;end
log=evalc('[~,info]=ipopt([.2;.8],fun,o);');
status=info.status;
end

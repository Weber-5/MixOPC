function opt = options(overrides)
%OPTIONS Options for the sparse direct-collocation backend. All meshes use [0,1].
% Per-phase values can be supplied as cells. IPOPT options pass through ipopt.
opt = struct('intervals',40,'mesh',[],'scheme',"hermite",'hessian',"exact", ...
    'scale',"none",'objectiveScale',1,'native',false,'threads',1,'warm',[], ...
    'minDuration',0,'ipopt',struct(),'rankCheck',false,'inputHull',false, ...
    'stateHull',false,'pathSamples',[],'cse',true,'assembly',"matlab",'graph',"sx", ...
    'separateParameters',false, ...
    'ruizIterations',4,'derivative',"ad",'provider',[],'recover',false,'checkModel',true);
if nargin==0, overrides=struct(); end
fields=fieldnames(overrides);
for k=1:numel(fields)
    key=fields{k};
    assert(isfield(opt,key),'hubocp:UnknownOption','Unknown option %s',key);
    opt.(key)=overrides.(key);
end
opt.hessian=string(opt.hessian); opt.scale=string(opt.scale);
opt.derivative=string(opt.derivative);
opt.assembly=string(opt.assembly);
assert(isscalar(opt.assembly)&&ismember(opt.assembly,["matlab","csc"]), ...
    'hubocp:Assembly','Expected matlab or csc.');
assert(isscalar(opt.cse)&&islogical(opt.cse),'hubocp:Options','cse must be a logical scalar.');
opt.graph=lower(string(opt.graph));
assert(isscalar(opt.graph)&&ismember(opt.graph,["sx","mx"])&& ...
    (opt.graph=="sx"||opt.derivative=="ad"),'hubocp:GraphType','Use sx, or mx for CasADi AD.');
assert(isscalar(opt.separateParameters)&&islogical(opt.separateParameters)&& ...
    (~opt.separateParameters || opt.graph=="mx"),'hubocp:GraphType', ...
    'Separate parameter columns require an MX graph.');
assert(isscalar(opt.hessian)&&ismember(opt.hessian,["exact","limited-memory"]),'hubocp:Hessian','Invalid Hessian mode.');
assert(isscalar(opt.scale)&&ismember(opt.scale,["none","bounds","ruiz"]),'hubocp:Scale','Unknown scaling mode.');
assert(isscalar(opt.derivative)&&ismember(opt.derivative,["ad","fd","analytic"]),'hubocp:Derivative','Unsupported derivative provider.');
assert(opt.derivative~="analytic"||isa(opt.provider,'function_handle'),'hubocp:Provider','An analytic block factory is required.');
assert(opt.derivative=="analytic"||isempty(opt.provider),'hubocp:Provider','Set derivative=analytic to provide a block factory.');
assert(opt.derivative=="ad"||(~opt.native&&opt.threads==1),'hubocp:Derivative','Native code and threads require AD.');
assert(opt.derivative~="fd" || opt.hessian=="limited-memory",'hubocp:Derivative','Explicit central differences require limited-memory.');
validateattributes(opt.threads,{'numeric'},{'integer','scalar','>=',1,'<=',64});
validateattributes(opt.minDuration,{'numeric'},{'real','finite','scalar','nonnegative'});
assert(all(isfinite(opt.pathSamples(:))&opt.pathSamples(:)>0&opt.pathSamples(:)<1), ...
    'hubocp:Mesh','Path check fractions must lie strictly within (0,1).');
validateattributes(opt.objectiveScale,{'numeric'},{'real','finite','positive','scalar'});
validateattributes(opt.ruizIterations,{'numeric'},{'integer','positive','scalar','<=',20});
params=struct('linear_solver','ma57','tol',1e-8,'constr_viol_tol',1e-8, ...
    'acceptable_iter',0,'max_iter',400,'mu_strategy','adaptive', ...
    'print_level',5,'print_timing_statistics','yes','bound_relax_factor',0, ...
    'hessian_approximation',char(opt.hessian),'nlp_scaling_method','none');
keys=fieldnames(opt.ipopt);
for k=1:numel(keys)
    key=keys{k}; params.(key)=opt.ipopt.(key);
end
params.linear_solver=hubocp.linearSolver(params.linear_solver);
assert(strcmp(params.hessian_approximation,opt.hessian),'hubocp:Hessian','Conflicting Hessian settings.');
assert(~isfield(params,'warm_start_init_point'),'hubocp:Warm','Provide opt.warm with primal and dual variables.');
opt.ipopt=params;
end

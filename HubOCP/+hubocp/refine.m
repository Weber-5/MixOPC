function [sol,report,nlp]=refine(p,g,user,control)
%REFINE Residual and feasibility driven h refinement, independently by phase.
% control.locks are normalized physical phase boundaries. A hard event should
% be a phase boundary if either side needs independent algebraic variables.
if nargin<3,user=struct();end
if nargin<4,control=struct();end
costTime=tic;
settings=struct('defect',1e-5,'violation',1e-5,'locks',[],'rounds',7, ...
    'maxIntervals',2000,'samples',9,'coarsen',false,'dual',false, ...
    'policy',"order",'probes',0,'safety',1.2,'maxSplit',16,'reuse',true, ...
    'monitor',[],'pilotInputs',[]);
names=fieldnames(control);
for i=1:numel(names)
    key=names{i};assert(isfield(settings,key),'hubocp:Refine','Unknown refinement option %s.',key);
    settings.(key)=control.(key);
end
settings.policy=string(settings.policy);
assert(ismember(settings.policy,["order","bisect"]) && isscalar(settings.policy),'hubocp:Refine','Unknown mesh policy.');
validateattributes(settings.defect,{'numeric'},{'positive','finite','scalar'});
validateattributes(settings.violation,{'numeric'},{'positive','finite','scalar'});
validateattributes(settings.safety,{'numeric'},{'scalar','finite','>=',1});
validateattributes(settings.maxSplit,{'numeric'},{'integer','scalar','>=',2});
validateattributes(settings.probes,{'numeric'},{'nonnegative','integer','scalar'});
assert(settings.probes==0||settings.probes>=8,'hubocp:Probe','Use zero or at least eight probe intervals.');
validateattributes(settings.rounds,{'numeric'},{'positive','integer','scalar'});
validateattributes(settings.maxIntervals,{'numeric'},{'positive','integer','scalar'});
validateattributes(settings.samples,{'numeric'},{'positive','integer','scalar'});
assert(isempty(settings.pilotInputs)||isa(settings.pilotInputs,'function_handle'), ...
    'hubocp:Pilot','pilotInputs must be a function of (x,p,t,data).');
opt=hubocp.options(user);
layout=hubocp.layout(p,g,opt); n=numel(layout.parts);meshes=cell(n,1);locks=meshes;
pilot=cell(n,1);
for k=1:n
    t=settings.locks;if iscell(t),t=t{k};end
    assert(all(t(:)>=0 & t(:)<=1),'hubocp:Refine','Mesh locks must be in [0,1].');
    locks{k}=unique([0 t(:).' 1]);
    if ~isempty(opt.mesh), locks{k}=unique([locks{k} layout.parts{k}.mesh]); end
    if isempty(settings.pilotInputs)
        [meshes{k},pilot{k}]=hubocp.predictMesh(layout,k,settings,locks{k});
    else
        [meshes{k},pilot{k}]=hubocp.simulatedMesh(layout,settings,locks{k});
    end
    assert(numel(meshes{k})<=settings.maxIntervals+1,'hubocp:MeshBudget','Initial grid exceeds budget.');
end
history=table;previous=[];met=false;cache=[];probeSeconds=toc(costTime);
for it=1:settings.rounds
    opt.mesh=meshes;
    if ~settings.reuse,cache=[];end
    observer=settings.monitor;
    if ~isempty(observer),observer("build",it,0,meshes,[]);end
    [nlp,cache]=hubocp.transcribe(p,g,opt,cache);
    if ~isempty(observer)
        nlp.funcs.iterfunc=@(iteration,value,info)observer("iteration",it,iteration,value,info);
    end
    if it==1
        start=opt.warm;
    else
        start=hubocp.transfer(previous,sol,nlp.layout,settings.dual);
    end
    if ~isempty(observer),observer("solve",it,0,nlp.times.transcribe,[]);end
    startSolve=tic;
    [sol,r]=hubocp.solve(nlp,start);
    if it>1 && ~r.success && settings.dual
        [sol,r]=hubocp.solve(nlp,start.z);
    end
    solveSeconds=toc(startSolve); startAudit=tic;
    a=hubocp.audit(nlp.layout,sol,settings.samples); auditSeconds=toc(startAudit);
    row=table(it,sum(cellfun(@numel,meshes))-n,r.status,r.iterations,r.cost, ...
        a.nodes,a.offGrid,a.localError,r.times.total, ...
        'VariableNames',{'Pass','Intervals','Status','Iterations','Cost','NodeViolation','OffGrid','Error','Seconds'});
    row.Build=nlp.times.transcribe;row.Graph=nlp.times.graph;
    row.Solve=solveSeconds;row.Audit=auditSeconds;
    row.NVariables=r.ipopt.variables;
    history=[history;row]; %#ok<AGROW>
    if ~isempty(observer),observer("audit",it,0,history,r.log);end
    met=r.success && a.valid && a.offGrid<=settings.violation && a.localError<=settings.defect;
    if met||~r.success||it==settings.rounds,break;end
    previous=nlp.layout;changed=false;
    for k=1:n
        updated=hubocp.refinementStep(previous.parts{k},a.phases{k},locks{k},settings);
        changed=changed||~isequal(updated,meshes{k});
        meshes{k}=updated;
    end
    if ~changed,break;end
end
report=struct('history',history,'met',met,'final',r,'audit',a,'seconds',toc(costTime), ...
    'pilot',{pilot},'pilotSeconds',probeSeconds,'settings',settings);
end

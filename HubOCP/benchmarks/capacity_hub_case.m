function capacity_hub_case(out,n,K,adaptive,job)
%CAPACITY_HUB_CASE One complete nonlinear DAE solve per fresh process.
% The external sampler supplies out/go.flag only after validating the PID.
% Dataset and derivatives are built from scratch in this process.
arguments
    out (1,1) string
    n (1,1) double {mustBeInteger,mustBePositive}
    K (1,1) double {mustBeInteger,mustBePositive}=30
    adaptive (1,1) logical=false
    job (1,1) struct=struct()
end
% Exclude the MATLAB startup and backend smoke probe from the timed region.
assert(all(ismember(fieldnames(job),{'options','control','verifyKKT','interior','replay','reference','initialDesign'})), ...
    'hubocp:Job','Unknown job field.');
if ~isfield(job,'options'),job.options=struct();end
if ~isfield(job,'control'),job.control=struct();end
if ~isfield(job,'verifyKKT'),job.verifyKKT=false;end
if ~isfield(job,'interior'),job.interior=false;end
if ~isfield(job,'reference'),job.reference="";end
if ~isfield(job,'replay'),job.replay=false;end
job.replay=job.replay || strlength(string(job.reference))>0;
if ~isfield(job,'initialDesign'),job.initialDesign=[.25 .55];end
validateattributes(job.initialDesign,{'double'},{'real','finite','vector','numel',2,'>=',0,'<=',1});
opt=job.options;
assert(isempty(intersect(fieldnames(opt),{'intervals','mesh','warm','scheme'})), ...
    'hubocp:Job','This cold-start benchmark owns its initial mesh, scheme and start.');
opt.intervals=K;
if ~isfield(opt,'ipopt'),opt.ipopt=struct();end
ip=opt.ipopt;
if ~isfield(ip,'linear_solver'),ip.linear_solver='ma57';end
if job.interior
    preset=hubocp.interiorOptions(ip.linear_solver,'csc','mx');
    preset.ipopt.max_iter=20;
    for nm=fieldnames(preset.ipopt).'
        key=nm{1};
        if ~isfield(ip,key),ip.(key)=preset.ipopt.(key);end
    end
    for key={'cse','assembly','graph'}
        if ~isfield(opt,key{1}),opt.(key{1})=preset.(key{1});end
    end
end
if strcmpi(ip.linear_solver,'ma57')&&~isfield(ip,'ma57_pivtol'),ip.ma57_pivtol=1e-6;end
% Strict diagnostic runs may tighten the tolerances, never relax them.
ceilings=struct('tol',1e-8,'constr_viol_tol',1e-8,'dual_inf_tol',1e-7,'compl_inf_tol',1e-7);
for nm=fieldnames(ceilings).'
    key=nm{1};
    if ~isfield(ip,key),ip.(key)=ceilings.(key);end
    validateattributes(ip.(key),{'double'},{'real','finite','positive','scalar','<=',ceilings.(key)});
end
ip.acceptable_iter=0;ip.print_level=5;ip.print_timing_statistics='yes';
opt.ipopt=ip;
opt=hubocp.options(opt);
control=struct('defect',1e-5,'violation',1e-5,'samples',19,'probes',0,'pilot',false, ...
    'rounds',5,'maxIntervals',38,'policy',"order",'dual',true,'reuse',true);
for nm=fieldnames(job.control).'
    key=nm{1};
    assert(adaptive && ismember(key,{'policy','rounds','maxIntervals','probes','dual','reuse', ...
        'coarsen','safety','maxSplit','pilot'}),'hubocp:Job','Unexpected adaptive control %s.',key);
    control.(key)=job.control.(key);
end
config=struct('nx',n,'options',opt,'adaptive',adaptive,'verifyKKT',job.verifyKKT,'replay',job.replay);
config.initialDesign=job.initialDesign(:).';
if adaptive,config.control=control;end
writelines(string(jsonencode(config,'PrettyPrint',true)),fullfile(out,'config.json'));
proc=System.Diagnostics.Process.GetCurrentProcess();
environment=hubocp.initialize(opt.ipopt.linear_solver);
file=fullfile(out,'stages.csv');
writelines("Stage,UTC_ms,Cpu_s,WorkingSetBytes,PrivateBytes,PeakWorkingSetBytes",file);
writelines(string(jsonencode(environment,'PrettyPrint',true)),fullfile(out,'runtime.json'));
mark("ready");
writelines(string(proc.Id),fullfile(out,'pid.txt'));
waiting=tic;
while ~isfile(fullfile(out,'go.flag'))
    if toc(waiting)>60,error('hubocp:Monitor','Resource monitor did not attach.');end
    pause(.1)
end
try
    mark("start");
    ticBuild=tic;
    [p,g]=hubocp.chain(n);
    g.parameters=config.initialDesign;
    initialK=K;
    iterfile=fullfile(out,'iterations.csv');
    writelines("UTC_ms,Iteration,Objective,Primal,Dual,Mu,Regularization",iterfile);
    if adaptive
        if control.pilot
            % The chain has an explicit algebraic projection. This is not
            % valid for a general DAE or a phase with protection events.
            control.pilotInputs=@(x,par,t,d)(x+.025*x.^2)*d.avg;
        end
        control=rmfield(control,'pilot');
        control.monitor=@(tag,j,it,value,extra)observe(out,tag,j,it,value,extra);
        mark("refine");
        [s,ad,q]=hubocp.refine(p,g,opt,control);
        core=toc(ticBuild);
        r=ad.final;K=q.layout.parts{1}.K;
        build=sum(ad.history.Build);
    else
        mark("transcribe");
        q=hubocp.transcribe(p,g,opt);
        build=toc(ticBuild);
        q.funcs.iterfunc=@(it,f,data)writeProgress(iterfile,it,f,data);
        mark("solve");
        [s,r]=hubocp.solve(q);
        core=toc(ticBuild);
    end
    mark("verify");
    writelines(string(r.log),fullfile(out,'ipopt.log'));
    ta=tic;
    a=hubocp.audit(q.layout,s,19);
    checkSeconds=toc(ta);
    status=struct('nx',n,'ny',numel(g.inputs(1,:)),'K',K,'nodes',2*K+1, ...
        'rawNLP',numel(q.z0),'freeNLP',r.ipopt.variables,'equalities',r.ipopt.equalities, ...
        'jacobianNNZ',r.ipopt.jacobianNNZ,'hessianNNZ',r.ipopt.hessianNNZ,'status',r.status, ...
        'iterations',r.iterations,'objective',r.cost,'nodeGap',a.nodes,'offGrid',a.offGrid, ...
        'localError',a.localError,'objectiveCheck',a.costError,'dual',r.ipopt.dual, ...
        'complementarity',r.ipopt.complementarity,'build_s',build,'solve_s',r.times.solve, ...
        'total_s',build+r.times.solve,'factor_s',r.ipopt.factor,'callbacks_s',r.ipopt.callbacks, ...
        'audit_s',checkSeconds,'parameters',s.parameters, ...
        'passed',r.success&&a.valid&&a.localError<=1e-5&&a.offGrid<=1e-5&& ...
            r.ipopt.dual<=1e-7&&r.ipopt.complementarity<=1e-7);
    status.initialK=initialK;status.adaptive=adaptive;
    status.linearSolver=r.ipopt.solver;status.ipoptVersion=r.ipopt.version;
    status.graph_s=q.times.graph;status.threadLimit=environment.ompThreads;
    status.mapThreads=opt.threads;
    status.lastIPOPT=r.ipopt;status.calls=r.calls;status.lastTiming=q.times;
    status.passed=status.passed && isfinite(status.objective) && all(isfinite(s.z)) ...
        && strcmpi(status.linearSolver,opt.ipopt.linear_solver);
    status.elapsedWithAudit_s=core+checkSeconds;
    if adaptive
        status.passed=status.passed&&ad.met;
        status.passes=height(ad.history);
        status.pilot=ad.pilot{1};status.pilot_s=ad.pilotSeconds;
        status.graph_s=sum(ad.history.Graph);
        status.total_s=core;
        status.solve_s=sum(ad.history.Solve);
        status.iterations=sum(ad.history.Iterations);
        status.internalAudit_s=sum(ad.history.Audit);
        status.lastFactor_s=status.factor_s;status.lastCallbacks_s=status.callbacks_s;
        status=rmfield(status,{'factor_s','callbacks_s'});
        status.worstSpacing_s=max(diff(s.T(1:2:end)));
        status.bestSpacing_s=min(diff(s.T(1:2:end)));
    end
    if job.verifyKKT
        mark("kkt"); tk=tic;
        kkt=hubocp.optimality(q,s);
        status.kktCheck_s=toc(tk);
        status.kkt=kkt;
        status.passed=status.passed && kkt.finite && kkt.objective<=1e-8 && kkt.primal<=1e-6 ...
            && max([kkt.stationarity kkt.dualFeasibility kkt.complementarity])<=1e-7;
    end
    mark("save");
    z=s.z;mesh=q.layout.parts{1}.mesh;
    save(fullfile(out,'solution.mat'),'z','mesh','status','-v7');
    if job.replay
        % Do not load the reference until the final solution is on disk.
        mark("replay");tr=tic;
        replay=verify_hub_chain(out,string(job.reference));
        status.replay_s=toc(tr);
        status.replayPassed=replay.passed;
        status.solverAuditPassed=status.passed;
        status.passed=status.passed && replay.passed;
        writelines(string(jsonencode(replay,'PrettyPrint',true)),fullfile(out,'replay.json'));
    end
    writelines(string(jsonencode(status,'PrettyPrint',true)),fullfile(out,'result.json'));
    fprintf('nx=%d ny=%d K=%d status=%d passed=%d total=%.3fs\n',n,status.ny,K,r.status,status.passed,status.total_s);
    mark("done");
catch ex
    mark("failed");
    writelines(string(getReport(ex,'extended','hyperlinks','off')),fullfile(out,'failure.txt'));
    rethrow(ex);
end
    function mark(label)
        proc.Refresh();
        row=sprintf('%s,%d,%.7f,%d,%d,%d',label,java.lang.System.currentTimeMillis(), ...
            proc.TotalProcessorTime.TotalSeconds,proc.WorkingSet64,proc.PrivateMemorySize64,proc.PeakWorkingSet64);
        writelines(string(row),file,'WriteMode','append');
    end
end

function proceed=writeProgress(file,it,f,data)
% Record scalar diagnostics even if a native linear solver stops abruptly.
row=sprintf('%d,%d,%.16g,%.12g,%.12g,%.12g,%.12g',java.lang.System.currentTimeMillis(), ...
    it,f,data.inf_pr,data.inf_du,data.mu,data.regularization_size);
writelines(string(row),file,'WriteMode','append');
proceed=true;
end

function proceed=observe(out,tag,j,it,value,extra)
% The instrumentation receives scalars or a mesh, not the NLP workspace.
proceed=true;
switch tag
    case "build"
        writematrix(value{1}.',fullfile(out,"mesh_"+j+".csv"));
        writelines("UTC_ms,Iteration,Objective,Primal,Dual,Mu,Regularization",fullfile(out,"iterations_"+j+".csv"));
    case "solve"
        writelines(string(value),fullfile(out,"build_s_"+j+".txt"));
    case "iteration"
        proceed=writeProgress(fullfile(out,"iterations_"+j+".csv"),it,value,extra);
    case "audit"
        writetable(value,fullfile(out,'rounds.csv'));
        writelines(string(extra),fullfile(out,"ipopt_"+j+".log"));
end
end

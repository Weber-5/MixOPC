function [sol,report]=solveChecked(nlp,backup,limits)
%SOLVECHECKED Verify physical KKT and intersample errors after a solve.
% Pass a second Ipopt option struct explicitly to permit one cold retry.
% The retry reuses only the transcription, never a failed iterate.
arguments
    nlp (1,1) struct
    backup (1,1) struct=struct()
    limits.nodes (1,1) double {mustBePositive,mustBeFinite}=1e-6
    limits.offGrid (1,1) double {mustBePositive,mustBeFinite}=1e-5
    limits.localError (1,1) double {mustBePositive,mustBeFinite}=1e-5
    limits.dual (1,1) double {mustBePositive,mustBeFinite}=1e-7
    limits.samples (1,1) double {mustBeInteger,mustBePositive}=19
end
retry=~isempty(fieldnames(backup));
if retry
    % Only numerical strategy settings may change. Solver, mesh, constraints,
    % tolerances and any user-specified iteration limit stay in force.
    keys=fieldnames(backup);
    allowed={'mu_strategy','mu_init','bound_mult_init_val','constr_mult_init_max', ...
        'ma57_pivot_order','ma57_pivtol','ma57_pre_alloc','linear_system_scaling'};
    assert(all(ismember(keys,allowed)),'hubocp:Retry','Invalid retry option.');
    assert(~nlp.opt.recover && ~any(isfield(nlp.opt.ipopt,{'max_cpu_time','max_wall_time'})), ...
        'hubocp:Retry','Use a single retry policy and an external deadline.');
end
start=tic; history=struct([]);trial=nlp;
for pass=1:1+double(retry)
    [sol,r]=hubocp.solve(trial);
    check=[];kkt=[];accepted=false;
    if r.success
        check=hubocp.audit(nlp.layout,sol,limits.samples);
        kkt=hubocp.optimality(nlp,sol);
        accepted=check.valid && check.nodes<=limits.nodes && check.localError<=limits.localError ...
            && check.offGrid<=limits.offGrid && kkt.finite && kkt.objective<=1e-8 ...
            && kkt.primal<=limits.nodes && max([kkt.stationarity kkt.dualFeasibility ...
            kkt.complementarity])<=limits.dual;
    end
    history(pass).status=r.status;
    history(pass).iterations=r.iterations;
    history(pass).wall=toc(start);
    history(pass).accepted=accepted;
    history(pass).ipopt=trial.opt.ipopt;
    history(pass).log=r.log;
    if accepted || ~retry || pass==2,break;end
    % Do not retry cancellation, time limits, invalid options or a fixed
    % grid that simply needs refinement.
    if ~ismember(r.status,[0 1 2 3 4 -1 -2 -3]) || ...
            (~isempty(check) && (check.offGrid>limits.offGrid || check.localError>limits.localError)),break;end
    remaining=nlp.opt.ipopt.max_iter-r.iterations;
    if remaining<1,break;end
    for i=1:numel(keys),trial.opt.ipopt.(keys{i})=backup.(keys{i});end
    trial.opt.ipopt.max_iter=remaining;trial.opt.warm=[];
end
report=r;
report.solverSuccess=r.success;report.success=accepted;
report.check=check;report.kkt=kkt;report.history=history;
report.totalIterations=sum([history.iterations]);
report.checkedWall=toc(start);
end

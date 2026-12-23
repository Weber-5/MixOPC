function [s,history,consistent]=hybridSolve(build,replay,schedule,opt,maxPasses,tol)
%HYBRIDSOLVE Update a prescribed mode sequence from independent hard replay.
% build(schedule,previous) supplies [problem,guess] including any dimension
% changes. replay(solution) returns .modes, .times (inner events), .valid.
% The callback owns priority, hysteresis, guards, permits and clock semantics.
if nargin<5,maxPasses=6;end
if nargin<6,tol=1e-6;end
history=table;consistent=false;s=[];
for k=1:maxPasses
    [p,g]=build(schedule,s);
    [s,r]=solve_hub_ocp(p,g,opt);
    gap=inf;match=false;valid=false;
    if r.success
        observed=replay(s);
        match=isequal(string(observed.modes(:)),string(schedule.modes(:)));
        valid=observed.valid;
        if match&&numel(observed.times)==numel(s.times)-2
            gap=norm(observed.times(:)-s.times(2:end-1),inf);
        end
        schedule=observed;
    end
    consistent=r.success&&match&&valid&&gap<=tol;
    history=[history;table(k,r.status,r.cost,r.violation,match,gap,valid,consistent, ...
        'VariableNames',{'Pass','Status','Cost','Violation','SameModes','TimeGap','ReplayOK','Consistent'})]; %#ok<AGROW>
    if ~r.success||consistent,break;end
end
end

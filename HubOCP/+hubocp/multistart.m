function [best,T,solutions]=multistart(nlp,starts)
%MULTISTART One physical start per column. Pick only hard-feasible solutions.
assert(size(starts,1)==nlp.layout.nv&&~isempty(starts),'hubocp:Size','Expected an nv by N matrix.');
T=table;solutions=cell(size(starts,2),1);best=[];bestValue=inf;
for k=1:numel(solutions)
    [s,r]=hubocp.solve(nlp,starts(:,k));solutions{k}=s;
    T=[T;table(k,r.status,r.iterations,r.cost,r.violation,r.times.solve,r.success, ...
        'VariableNames',{'Trial','Status','Iterations','Cost','Violation','Seconds','NodeFeasible'})]; %#ok<AGROW>
    if r.success && r.cost<bestValue,bestValue=r.cost;best=s;end
end
end

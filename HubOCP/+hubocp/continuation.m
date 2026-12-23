function [sol,history,done]=continuation(builder,user,step,minStep)
%CONTINUATION Adaptive continuation in alpha from zero to one. The builder
% returns [problem,guess]. Keep dimensions and the ordered phase topology.
if nargin<3,step=.25;end
if nargin<4,minStep=1e-3;end
assert(step>0 && step<=1 && minStep>0,'hubocp:Step','Use positive continuation steps.');
history=table;alpha=0;okPoint=-1;sol=[];last=[];done=false;
while true
    [p,g]=builder(alpha);nlp=hubocp.transcribe(p,g,user);
    if isempty(last)
        start=nlp.opt.warm;
    else
        start=hubocp.transfer(last,sol,nlp.layout,false);
    end
    [trial,r]=hubocp.solve(nlp,start);
    history=[history;table(alpha,step,r.status,r.iterations,r.cost,r.violation,r.times.total,r.success, ...
        'VariableNames',{'Alpha','Step','Status','Iterations','Cost','Violation','Seconds','Accepted'})]; %#ok<AGROW>
    if r.success
        sol=trial;last=nlp.layout;okPoint=alpha;
        if alpha==1,done=true;return;end
        if alpha>0,step=min(1,step*1.5);end
    else
        step=step/2;
        if okPoint<0||step<minStep,return;end
    end
    alpha=min(1,okPoint+step);
end
end

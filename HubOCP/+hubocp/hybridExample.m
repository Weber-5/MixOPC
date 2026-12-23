function [p,g]=hybridExample(delay)
%HYBRIDEXAMPLE Manufactured test for unequal dimensions, nonlinear reset,
% explicit time, an algebraic jump and an endogenous threshold. Not a grid.
if nargin<1,delay=.25;end
validateattributes(delay,{'numeric'},{'scalar','>',.05,'<',.45});
p.mp.time=struct('t_min',[-.05 .45 .55 2],'t_max',[.05 1.35 1.85 2]);
p.mp.parameters=struct('pl',.8,'pu',1.65);
p.mp.data=struct('delay',delay);p.mp.linkfunctions=@links;
p.mp.constraints.bll=struct('linear',[0 0 0],'nonlinear',[0 0]);
p.mp.constraints.blu=p.mp.constraints.bll;
g.mp.time=[0 .8 .8+delay 2];g.mp.parameters=1.15;
dims=[1 2 1];
for k=1:3
    j=k+[0 1];tl=p.mp.time.t_min(j);tu=p.mp.time.t_max(j);
    phase=struct();phase.time=struct('t0_min',tl(1),'t0_max',tu(1),'tf_min',tl(2), ...
        'tf_max',tu(2),'t0_idx',k,'tf_idx',k+1);
    g0=struct('t0',g.mp.time(k),'tf',g.mp.time(k+1),'parameters',g.mp.parameters);
    phase.parameters=p.mp.parameters;v=3*ones(1,dims(k));
    s=struct('xl',-v,'xu',v,'x0l',-v,'x0u',v,'xfl',-v,'xfu',v);
    switch k
        case 1
            s.x0=0;s.x0l=0;s.x0u=0;g0.states=[0;1];
        case 2
            g0.states=[1 .5;1-delay .45];
        case 3
            g0.states=[1-delay;1.5];
    end
    phase.states=s;phase.inputs=struct('N',0,'ul',-10,'uu',10,'u0l',-10,'u0u',10);
    phase.constraints=struct('ng_eq',1,'gl',[],'gu',[],'bl',[],'bu',[]);
    phase.functions_unscaled={@stage,@terminal,[],[],[],[]};
    phase.data=struct('phase',k,'InternalDynamics',@dynamics);
    g0.inputs=g0.states(:,1).^2+.1*g.mp.parameters*g.mp.time(j).'+2*(k==2);
    p.phases{k}=phase;g.phases{k}=g0;
end
end

function [f,c]=dynamics(x,y,p,t,d)
c=y-x(:,1).^2-.1*p.*t-2*(d.phase==2);
switch d.phase
    case 1, f=p+.2*t;
    case 2, f=[-1+.05*p.*t,-.3*x(:,2)+.05*y];
    case 3, f=p-.35*x+.01*y;
end
end
function [lin,nl]=links(x0,xf,~,~,~,t0,tf,d)
lin=[xf{1}(1)-1; x0{2}(1)-xf{1}(1);tf(2)-t0(2)-d.delay];
nl=[x0{2}(2)-.5*xf{1}(1)^2; x0{3}(1)-xf{2}(1)-.02*(xf{2}(2)^2-.25)];
end
function f=stage(x,~,~,~,~,t,~)
f=.01*x(:,1).^2+.001*t.^2;
end
function f=terminal(~,xf,~,~,p,t0,~,d)
switch d.phase
    case 1, f=2*t0^2;
    case 2, f=0;
    case 3, f=(p-1.25)^2+.03*(xf-1.5)^2;
end
end

function check=replayHybrid(sol,delay)
%REPLAYHYBRID Independently integrate the manufactured relay problem. Do not
% prescribe the two internal switch times from the collocation solution.
if nargin<2,delay=.25;end
p=sol.parameters(1);tf=sol.times(end);
settings=odeset('AbsTol',1e-12,'RelTol',1e-11,'MaxStep',1e-2);
[t1,x1,te,xe]=ode45(@(t,x)p+.2*t,[sol.times(1) tf],0,odeset(settings,'Events',@hit));
check=struct('sequence',false,'timeError',inf,'stateError',inf,'times',te);
if isempty(te)||te(1)+delay>=tf,return;end
tB=te(1);tR=tB+delay;
[t2,x2]=ode45(@(t,x)[-1+.05*p*t;-.3*x(2)+.05*(x(1)^2+.1*p*t+2)], ...
    [tB tR],[xe(1);xe(1)^2/2],settings);
xr=x2(end,1)+.02*(x2(end,2)^2-.25);
[t3,x3]=ode45(@(t,x)p-.35*x+.01*(x^2+.1*p*t),[tR tf],xr,settings);
check.times=[tB;tR];check.timeError=norm(check.times-sol.times(2:3),inf);
check.sequence=t1(end)<t2(end)&&t2(end)<t3(end)&&abs(x1(end)-1)<1e-9;
check.stateError=max([abs(sol.phaseSol{1}.X(end)-x1(end)), ...
    abs(sol.phaseSol{2}.X(end,:)-x2(end,:)),abs(sol.phaseSol{3}.X(1)-xr), ...
    abs(sol.phaseSol{3}.X(end)-x3(end))]);
end
function [value,stop,direction]=hit(~,x)
value=x-1;stop=1;direction=1;
end

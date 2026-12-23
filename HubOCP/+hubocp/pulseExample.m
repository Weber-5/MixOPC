function [p,g]=pulseExample(n,center,width)
%PULSEEXAMPLE Manufactured index-1 DAE for accuracy versus time tests.
% The initial guess is flat and contains no event times. The first state is
% constrained below by .75. The true optimum of min p is p=.5 at the
% maximum of the pulse. Neither the optimal parameter nor the target
% trajectory is supplied to the mesh planner.
if nargin<1,n=100;end
if nargin<2,center=.7317;end
if nargin<3,width=.026;end
validateattributes(center,{'numeric'},{'scalar','>',.25,'<',1.75});
validateattributes(width,{'numeric'},{'scalar','>',0,'<',.2});
[p,g]=hubocp.chain(n);
m=numel(p.inputs.ul);d=p.data;
d.amp=[.5 .32+.14*cos((2:n)/7).^2];
d.rates=1+mod((1:n)-1,7);
d.center=center;d.width=[width .22];d.weight=[.78 .22];
d.initial=sum(d.weight.*exp(-(center./d.width).^2));
d.InternalDynamics=@rhs;d.plantmodel='pulse';
p.data=d;p.parameters=struct('pl',.05,'pu',.85);p.states.x0=ones(1,n);
p.states.x0l=p.states.x0;p.states.x0u=p.states.x0;
p.states.xl=.3*ones(1,n);p.states.xl(1)=.75;p.states.xu=1.2*ones(1,n);
p.states.xfl=p.states.xl;p.states.xfu=p.states.xu;
p.functions_unscaled{1}=@stage;p.functions_unscaled{2}=@terminal;
p.data.functions_unscaled=p.functions_unscaled;
g.states=ones(2,n);g.inputs=ones(2,m);g.parameters=.62;
end
function [f,c]=rhs(x,u,p,t,d)
s=t-d.center;
wide=d.weight(2)*exp(-(s./d.width(2)).^2);
narrow=d.weight(1)*exp(-(s./d.width(1)).^2);
phi=(wide+narrow-d.initial)./(1-d.initial);
rate=-2*s.*(wide/d.width(2)^2+narrow/d.width(1)^2)./(1-d.initial);
target=1-(phi.*(1-p))*d.amp;
baseRate=-(rate.*(1-p))*d.amp;
e=x-target;dy=u-target.^2*d.avg;
f=baseRate+(e*d.A+.15*dy(:,d.owner)-.03*e.^3).*d.rates;
c=u-x.^2*d.avg;
end
function L=stage(~,~,~,~,~,t,~)
L=0*t;
end
function E=terminal(~,~,~,~,p,~,~,~)
E=p(1);
end

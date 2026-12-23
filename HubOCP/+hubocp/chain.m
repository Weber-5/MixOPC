function [p,g]=chain(n,scenario,density)
%CHAIN Synthetic nonlinear index-1 DAE. This is not a power-grid model.
% Each group of ten states is coupled through its own algebraic mean.
% All groups share two design parameters. There is no independent control.
if nargin<2,scenario=1;end
if nargin<3,density=0;end
validateattributes(n,{'numeric'},{'scalar','integer','>=',2});
validateattributes(density,{'numeric'},{'scalar','>=',0,'<=',1});
m=ceil(n/10);i=1:n;owner=ceil(i/10);
S=sparse(i,owner,1,n,m);avg=S*spdiags(1./full(sum(S,1)).',0,m,m);
width=max(1,round(density*n/2));
A=spdiags(ones(n,2*width+1),-width:width,n,n);
A=.15*(A-spdiags(sum(A,2),0,n,n))/width;
A=A-spdiags(1+mod(i',7)/3,0,n,n);
d=struct('A',A,'avg',avg,'owner',owner,'scenario',scenario,'B', ...
    [.55+.25*sin(i/5);.4+.18*cos(i/7)],'InternalDynamics',@rhs,'ng_eq',m, ...
    'plantmodel','chain');
p=struct('data',d,'time',struct('t0_min',0,'t0_max',0,'tf_min',2,'tf_max',2), ...
    'parameters',struct('pl',[0 0],'pu',[1 1]));
one=ones(1,n); zero=zeros(1,n); z=zeros(1,m); epsx=1e-6*one; epsu=1e-6*ones(1,m);
p.states=struct('xl',-3*one,'xu',3*one,'x0l',zero,'x0u',zero,'x0',zero, ...
    'xfl',-3*one,'xfu',3*one,'xErrorTol_local',epsx,'xErrorTol_integral',epsx,'xConstraintTol',epsx);
p.inputs=struct('N',0,'ul',z-2,'uu',z+2,'u0l',z-2,'u0u',z+2,'uConstraintTol',epsu);
p.constraints=struct('ng_eq',m,'gTol_eq',epsu,'gl',[],'gu',[],'gTol_neq',[], ...
    'bl',[],'bu',[],'bTol',[]);
p.constraintErrorTol=[epsu epsu epsx epsx epsu epsu];
p.setpoints=struct('states',[],'inputs',[]);
p.functions_unscaled={@running,@terminal,[],[],[],@emptyBoundary};
p.data.functions_unscaled=p.functions_unscaled;
g=struct('states',[zero;.2*one],'inputs',[z;z+.2],'parameters',[.25 .55],'t0',0,'tf',2);
end
function [f,g]=rhs(x,u,p,t,d)
f=x*d.A+.22*u(:,d.owner)-.06*x.^3+(p*d.B).*(1+.12*sin(t*d.scenario));
g=u-(x+.025*x.^2)*d.avg;
end
function y=running(x,~,~,~,~,~,~)
y=.02*sum(x.^2,2)/size(x,2);
end
function y=terminal(~,xf,~,~,p,~,~,~)
y=sum((xf-.33).^2)/numel(xf)+.01*sum(p.^2);
end
function y=emptyBoundary(varargin)
y=[];
end

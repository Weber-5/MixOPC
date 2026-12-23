function [guess,stats]=simulateGuess(problem,guess,normalized,ny)
%SIMULATEGUESS Forward ODE or semi-explicit index-1 DAE initialization.
% First ny input columns and first ny equality rows form the algebraic block.
% All remaining inputs are prescribed by the guess over this smooth phase.
% The physical initial state, parameters and clock must already be supplied.
if nargin<4,ny=0;end
p=problem;nx=numel(p.states.xl);m=numel(p.inputs.ul);
validateattributes(ny,{'numeric'},{'integer','scalar','nonnegative','<=',min(m,p.constraints.ng_eq)});
assert(numel(normalized)>=3 && normalized(1)==0 && normalized(end)==1 && all(diff(normalized)>0), ...
    'hubocp:Mesh','Provide three or more ordered times on [0,1].');
a=hubocp.layout(p,guess,hubocp.options(struct('mesh',normalized,'scheme',"trapezoidal")));
ph=a.parts{1};tt=guess.t0+(guess.tf-guess.t0)*normalized(:);
z0=a.z0(ph.W(:,1));z0=z0(1:nx+ny);
P=guess.parameters(:).';ctrl=a.z0(ph.W(nx+ny+1:end,:));
ctrl=reshape(ctrl,m-ny,numel(tt)).';
if ~isempty(ctrl),schedule=griddedInterpolant(tt,ctrl,'linear','nearest');end
steps=0;
if ny>0
    for steps=1:12
        h=rhs(tt(1),z0);h=h(nx+1:end);
        if norm(h,inf)<1e-10,break;end
        A=zeros(ny,ny);
        for k=1:ny
            d=zeros(size(z0));d(nx+k)=eps^(1/3)*max(1,abs(z0(nx+k)));
            v=(rhs(tt(1),z0+d)-rhs(tt(1),z0-d))/(2*d(nx+k));
            A(:,k)=v(nx+1:end);
        end
        assert(rcond(A)>1e-13,'hubocp:Index','Algebraic projection is singular or badly conditioned.');
        z0(nx+1:end)=z0(nx+1:end)-A\h;
    end
    initial=rhs(tt(1),z0);
    assert(norm(initial(nx+1:end),inf)<1e-8,'hubocp:Projection','Initial algebraic projection did not converge.');
end
o=odeset('RelTol',1e-8,'AbsTol',1e-10);
if ny>0
    mass=blkdiag(speye(nx),sparse(ny,ny));
    o=odeset(o,'Mass',mass,'MassSingular','yes','MStateDependence','none');
end
[t,z]=ode15s(@rhs,tt,z0,o);
assert(numel(t)==numel(tt)&&all(isfinite(z),'all'),'hubocp:Simulation','Initial trajectory incomplete.');
guess.time=t;guess.states=z(:,1:nx);guess.inputs=[z(:,nx+1:end) ctrl];
[~,eq]=hubocp.point(p,guess.states,guess.inputs,repmat(P,numel(t),1),t);
stats=struct('projectionIterations',steps,'algebraicGap',max([0;abs(reshape(eq(:,1:ny),[],1))]));
    function y=rhs(tk,x)
        if isempty(ctrl),u=[];else,u=schedule(tk);end
        [f,c]=hubocp.point(p,x(1:nx).',[x(nx+1:end).' u],P,tk);
        y=[f(:);reshape(c(1:ny),[],1)];
    end
end

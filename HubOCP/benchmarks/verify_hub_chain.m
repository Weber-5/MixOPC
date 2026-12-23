function out=verify_hub_chain(folder,reference,steps)
%VERIFY_HUB_CHAIN Independent check for the default synthetic chain only.
% Reconstruct the difference operator and algebraic group averages directly.
% No optimizer, generated derivatives or HubOCP interpolation are used.
arguments
    folder (1,1) string
    reference (1,1) string=""
    steps (1,1) double {mustBeInteger,mustBePositive}=600
end
assert(mod(steps,2)==0,'hubocp:Check','Use an even number of RK4 steps.');
data=load(fullfile(folder,'solution.mat'),'mesh','z','status');
s=data.status; n=s.nx; m=ceil(n/10); K=s.K; z=data.z;
edges=2*data.mesh(:);
assert(s.ny==m && numel(edges)==K+1 && edges(1)==0 && edges(end)==2 && ...
    all(diff(edges)>0) && numel(z)==4+(n+m)*(2*K+1) && all(isfinite(z)) && ...
    isequal(z(1:2),[0;2]),'hubocp:Check','Unexpected chain solution layout.');
w=reshape(z(5:end),n+m,[]).';
X=w(:,1:n);Y=w(:,n+1:end); p=z(3:4);
t=[edges(1:end-1).';(edges(1:end-1)+diff(edges)/2).']; t=[t(:);2];
idx=1:n; owner=ceil(idx/10); count=10*ones(1,m);count(end)=n-10*(m-1);
decay=1+mod(idx,7)/3;
drive=p(1)*(.55+.25*sin(idx/5))+p(2)*(.4+.18*cos(idx/7));
F=zeros(size(X)); algebraicGap=0;
for j=1:numel(t)
    F(j,:)=flow(X(j,:),Y(j,:),t(j));
    algebraicGap=max(algebraicGap,norm(Y(j,:)-algebraic(X(j,:)),inf));
end
l=1:2:2*K-1; r=l+2; h=diff(edges);
mid=X(l+1,:)-(X(l,:)+X(r,:))/2-h.*(F(l,:)-F(r,:))/8;
gap=X(r,:)-X(l,:)-h.*(F(l,:)+4*F(l+1,:)+F(r,:))/6;
bounds=max([0;abs(X(:))-3;abs(Y(:))-2;-p;p-1;abs(X(1,:).')]);
node=max([bounds;algebraicGap;abs(mid(:));abs(gap(:))]);
stage=.02*mean(X.^2,2);
terminal=@(x)mean((x-.33).^2)+.01*sum(p.^2);
objective=terminal(X(end,:))+sum(h.*(stage(l)+4*stage(l+1)+stage(r))/6);
x=zeros(1,n); coarse=x; dt=2/steps; running=0;
errX=0;errY=0;halfGap=0;
cells=discretize(linspace(0,2,steps+1),edges);
for k=0:steps
    tau=k*dt;
    if k>0
        [x,inc]=step(x,tau-dt,dt);running=running+inc;
        if mod(k,2)==0
            coarse=step(coarse,tau-2*dt,2*dt);
            halfGap=max(halfGap,norm(x-coarse,inf));
        end
    end
    cellId=cells(k+1); i=2*cellId-1;
    a=(tau-edges(cellId))/h(cellId); b=1-a;
    xp=b^2*(1+2*a)*X(i,:)+a^2*(1+2*b)*X(i+2,:) ...
        +h(cellId)*(a*b^2*F(i,:)-a^2*b*F(i+2,:));
    yp=b*(1-2*a)*Y(i,:)+4*a*b*Y(i+1,:)+a*(2*a-1)*Y(i+2,:);
    errX=max(errX,norm(x-xp,inf));errY=max(errY,norm(algebraic(x)-yp,inf));
end
out=struct('nx',n,'intervals',K,'samples',steps+1,'nodeGap',node, ...
    'objectiveCheck',abs(objective-s.objective),'rk4X',errX,'rk4Y',errY, ...
    'rk4Objective',abs(terminal(x)+running-s.objective),'halfStepGap',halfGap, ...
    'sameMesh',false,'parameterGap',NaN,'objectiveGap',NaN,'fullVectorGap',NaN);
out.passed=s.passed && s.status==0 && isfinite(s.objective) && ...
    s.dual<=1e-7 && s.complementarity<=1e-7 && s.localError<=1e-5 && s.offGrid<=1e-5 && ...
    node<=1e-6 && out.objectiveCheck<=1e-8 && errX<=1e-5 && errY<=1e-5 && ...
    out.rk4Objective<=1e-7 && halfGap<=1e-8;
if reference~=""
    b0=load(fullfile(reference,'solution.mat'),'mesh','z','status');
    assert(b0.status.nx==n && b0.status.passed && all(isfinite(b0.z)), ...
        'hubocp:Reference','Expected a passing reference of matching size.');
    out.sameMesh=isequal(data.mesh(:),b0.mesh(:));
    out.parameterGap=norm(p-b0.z(3:4),inf);
    out.objectiveGap=abs(s.objective-b0.status.objective);
    if out.sameMesh
        out.fullVectorGap=norm(z-b0.z,inf);
        out.passed=out.passed && out.fullVectorGap<=1e-5 && out.objectiveGap<=1e-8;
    else
        out.passed=out.passed && out.parameterGap<=1e-5 && out.objectiveGap<=1e-7;
    end
end
    function y=algebraic(v)
        vv=v+.025*v.^2;
        if numel(vv)<10*m,vv(10*m)=0;end
        y=sum(reshape(vv,10,m),1)./count;
    end
    function f=flow(v,y,tk)
        flux=diff(v);
        f=.15*([flux 0]-[0 flux])-decay.*v+.22*y(owner)-.06*v.^3+drive*(1+.12*sin(tk));
    end
    function [next,cost]=step(v,tk,delta)
        k1=flow(v,algebraic(v),tk);
        v2=v+delta/2*k1;k2=flow(v2,algebraic(v2),tk+delta/2);
        v3=v+delta/2*k2;k3=flow(v3,algebraic(v3),tk+delta/2);
        v4=v+delta*k3;k4=flow(v4,algebraic(v4),tk+delta);
        next=v+delta/6*(k1+2*k2+2*k3+k4);
        if nargout>1,cost=.02*delta/6*(mean(v.^2)+2*mean(v2.^2)+2*mean(v3.^2)+mean(v4.^2));end
    end
end

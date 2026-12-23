function [grad,value,margin]=chain_design_gradient(n,p,steps)
%CHAIN_DESIGN_GRADIENT Independent forward sensitivities of the synthetic IVP.
% Row one is x, rows two and three are dx/dp1 and dx/dp2. This diagnostic
% assumes the default nearest-neighbour system, no active path or box limits.
% It measures the reduced continuous objective, not the discrete KKT norm.
arguments
    n (1,1) double {mustBeInteger,mustBeGreaterThan(n,1)}
    p (2,1) double {mustBeReal,mustBeFinite}
    steps (1,1) double {mustBeInteger,mustBePositive}=300
end
i=1:n; group=ceil(i/10); m=ceil(n/10);
count=10*ones(1,m);count(end)=n-10*(m-1);
B=[.55+.25*sin(i/5);.4+.18*cos(i/7)];
decay=1+mod(i,7)/3;
forcing=[p.'*B;B];dt=2/steps;
v=zeros(3,n);integral=zeros(3,1);margin=min([p;1-p]);
for j=0:steps-1
    t=j*dt;
    [a,ca]=rhs(v,t);[b,cb]=rhs(v+dt/2*a,t+dt/2);
    [c,cc]=rhs(v+dt/2*b,t+dt/2);[d,cd]=rhs(v+dt*c,t+dt);
    v=v+dt/6*(a+2*b+2*c+d);
    integral=integral+dt/6*(ca+2*cb+2*cc+cd);
end
residual=v(1,:)-.33;
value=integral(1)+mean(residual.^2)+.01*sum(p.^2);
grad=integral(2:3)+2*mean(v(2:3,:).*residual,2)+.02*p;
assert(all(isfinite([grad;value;margin])),'hubocp:Replay','Nonfinite sensitivity.');
    function [dynamics,stage]=rhs(w,tk)
        x=w(1,:);
        % d(x + 0.025 x^2) / dp = (1 + 0.05 x) dx/dp.
        algebraic=w.*(1+[.025;.05;.05].*x);
        if n<10*m,algebraic(:,10*m)=0;end
        y=reshape(sum(reshape(algebraic,3,10,m),2),3,m)./count;
        flux=diff(w,1,2);z=zeros(3,1);
        dynamics=.15*([flux z]-[z flux])-decay.*w+.22*y(:,group) ...
            -[.06;.18;.18].*x.^2.*w+forcing*(1+.12*sin(tk));
        stage=[.02;.04;.04].*mean(w.*x,2);
        margin=min([margin;3-max(abs(x));2-max(abs(y(1,:)))]);
    end
end

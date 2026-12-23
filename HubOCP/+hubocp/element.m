function y=element(a,v,ab)
%ELEMENT Local defects and objective. Only the left and interior path rows
% belong to this element. The last node belongs to the boundary block.
n=a.n; r=a.r; np=numel(a.params); w=reshape(v(3+np:end),a.d,r+1);
t0=v(1);tf=v(2);
if a.fixed(1),t0=a.fixedValues(1);end
if a.fixed(2),tf=a.fixedValues(2);end
dt=tf-t0;p=v(3:2+np).';
t=t0+ab(1)*dt; h=ab(2)*dt;
x=w(1:n,:);u=w(n+1:end,:);
[f0,g0,l0]=hubocp.point(a.model,x(:,1).',u(:,1).',p,t);
[f1,~,l1]=hubocp.point(a.model,x(:,end).',u(:,end).',p,t+h);
f0=f0(:); f1=f1(:);
if r==2
    q=.5;if a.scheme=="radau3",q=1/3;end
    [fc,gc,lc]=hubocp.point(a.model,x(:,2).',u(:,2).',p,t+q*h); fc=fc(:);
    g=[g0(:);gc(:)];
else
    g=g0(:);
end
xl=x(:,1);xr=x(:,end);
switch a.scheme
    case "hermite"
        mid=x(:,2)-(xl+xr)/2-h*(f0-f1)/8;
        defect=[mid;xr-xl-h*(f0+4*fc+f1)/6];
        cost=h*(l0+4*lc+l1)/6;
    case "radau3"
        % Two-stage, stiffly accurate Radau IIA (order three).
        mid=x(:,2)-xl-h*(5*fc-f1)/12;
        defect=[mid;xr-xl-h*(3*fc+f1)/4];
        cost=h*(3*lc+l1)/4;
    case "trapezoidal"
        defect=xr-xl-h*(f0+f1)/2; cost=h*(l0+l1)/2;
    case "backward-euler"
        defect=xr-xl-h*f1; cost=h*l1;
end
y=[cost;defect;g];
% Optional sufficient box constraints for the entire polynomial. Unlike
% clipping a replay, these are part of the NLP and receive exact derivatives.
if ~isempty(a.ih)
    b=(u(:,2)-(1-q)^2*u(:,1)-q^2*u(:,3))/(2*q*(1-q));
    y=[y;b(a.ih(:))];
end
if ~isempty(a.xh)
    bl=xl+h*f0/3;br=xr-h*f1/3;
    y=[y;bl(a.xh(:));br(a.xh(:))];
end
for zeta=a.fractions
    fs=[f0 f1];if r==2,fs=[f0 fc f1];end
    [xq,uq]=hubocp.interpolate(a,x.',u.',fs.',h,1,r+1,zeta);
    [~,gq]=hubocp.point(a.model,xq,uq,p,t+zeta*h);
    gq=gq(:); y=[y;gq(a.check(:))]; %#ok<AGROW>
end
end

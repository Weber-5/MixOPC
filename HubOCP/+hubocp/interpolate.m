function [state,input,rate]=interpolate(a,x,u,f,h,i,j,s)
%INTERPOLATE Evaluate unmodified polynomials, allowing vector fractions per cell.
xl=x(i,:);xr=x(j,:); fl=f(i,:);fr=f(j,:);
switch a.scheme
    case "hermite"
        state=xl+s.^2.*(3-2*s).*(xr-xl)+h.*s.*(1-s).*((1-s).*fl-s.*fr);
        rate=(6*s.*(1-s)./h).*(xr-xl)+(1-4*s+3*s.^2).*fl+(3*s.^2-2*s).*fr;
    case "radau3"
        state=xl+h.*((1.5*s-.75*s.^2).*f(i+1,:)+(.75*s.^2-.5*s).*fr);
        rate=(1.5-1.5*s).*f(i+1,:)+(1.5*s-.5).*fr;
    case "trapezoidal"
        state=xl+h.*(s.*fl+.5*s.^2.*(fr-fl));rate=fl+s.*(fr-fl);
    case "backward-euler"
        state=xl+s.*(xr-xl);rate=(xr-xl)./h;
end
if ~a.m,input=zeros(numel(i),0);return;end
input=u(i,:)+s.*(u(j,:)-u(i,:));
if a.r==2
    q=.5;if a.scheme=="radau3",q=1/3;end
    input=input+s.*(1-s)./(q*(1-q)).*(u(i+1,:)-(1-q)*u(i,:)-q*u(j,:));
end
end

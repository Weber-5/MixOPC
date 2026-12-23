function [small,big,whereMin,whereMax]=extrema(xl,xr,fl,fr,h,scheme)
%EXTREMA Evaluate every real interior stationary point of the state
% interpolants. Stable quadratic roots including the linear case.
C=h.*fl;
switch scheme
    case "hermite"
        A=2*(xl-xr)+h.*(fl+fr);
        B=3*(xr-xl)-h.*(2*fl+fr);
    case "trapezoidal"
        A=zeros(size(xl));B=.5*h.*(fr-fl);
    case "radau3"
        % fl is the internal stage at 1/3, not the left derivative.
        A=zeros(size(xl));B=.75*h.*(fr-fl);C=h.*(1.5*fl-.5*fr);
    otherwise
        A=zeros(size(xl));B=A;C=xr-xl;
end
disc=B.^2-3*A.*C;sgn=ones(size(B));sgn(B<0)=-1;
q=-B-sgn.*sqrt(max(0,disc));
r1=q./(3*A);r2=C./q;
r1(~isfinite(r1)|r1<=0|r1>=1|disc<0)=0;
r2(~isfinite(r2)|r2<=0|r2>=1|disc<0)=0;
v1=xl+r1.*(C+r1.*(B+r1.*A));v2=xl+r2.*(C+r2.*(B+r2.*A));
small=min(min(xl,xr),min(v1,v2));big=max(max(xl,xr),max(v1,v2));
if nargout>=3
    whereMin=zeros(size(small));whereMin(xr==small)=1;
    whereMin(v1==small)=r1(v1==small);whereMin(v2==small)=r2(v2==small);
    whereMax=zeros(size(big));whereMax(xr==big)=1;
    whereMax(v1==big)=r1(v1==big);whereMax(v2==big)=r2(v2==big);
end
end

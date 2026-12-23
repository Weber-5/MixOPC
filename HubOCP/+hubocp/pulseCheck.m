function result=pulseCheck(problem,sol)
%PULSECHECK A posteriori bounds on the entire interpolant of pulseExample.
% Reference: x*=1-0.5*phi*a, y*=(x*.^2)*S. At t=center, phi=1. The first
% voltage lower bound forces p>=.5; the reference is feasible for p=.5.
% This independent oracle is used only AFTER mesh generation and solving.
% In exact arithmetic:
%   Hermite interpolation remainder <= h^4 sup |x''''| / 384.
%   Quadratic remainder <= h^3 sup |y'''| / (72 sqrt(3)).
% The two endpoint value basis functions are nonnegative and sum to 1.
% The two derivative basis functions have absolute sum s(1-s)<=1/4.
% The quadratic Lobatto basis has Lebesgue constant 5/4.
a=sol.phaseSol{1};d=problem.data;
assert(a.scheme=="hermite"&&strcmp(d.plantmodel,'pulse'),'hubocp:Pulse','Expected pulse benchmark with cubic Hermite states.');
i=(1:2:numel(a.T)-1).';j=i+2;
t=a.T;h=t(j)-t(i);delta=t-d.center;
terms=exp(-(delta./d.width).^2).*d.weight;
phi=(sum(terms,2)-d.initial)/(1-d.initial);
dphi=sum(-2*delta.*terms./(d.width.^2),2)/(1-d.initial);
x=1-(.5*phi)*d.amp; rate=-(.5*dphi)*d.amp; y=x.^2*d.avg;
f=hubocp.point(problem,a.X,a.U,repmat(sol.parameters(:).',numel(t),1),t);
ev=max(abs(a.X-x),[],2);ed=max(abs(f-rate),[],2);ey=max(abs(a.U-y),[],2);
% Upper bounds on the first four physical derivatives over each cell.
M=zeros(numel(h),4);M0=1+.5*max(d.amp)*d.initial/(1-d.initial);
for k=1:numel(d.width)
    w=d.width(k);
    z1=(t(i)-d.center)/w;z2=(t(j)-d.center)/w;
    lo=max(0,max(z1,-z2));hi=max(abs(z1),abs(z2));
    % Repeated derivatives of exp(-z^2) are Hermite polynomials times
    % exp(-z^2). Bound every absolute monomial on the actual cell.
    b=zeros(numel(h),5);
    for power=0:4
        z=min(hi,max(lo,sqrt(power/2)));
        b(:,power+1)=(z.^power).*exp(-z.^2);
    end
    bound=[2*b(:,2),4*b(:,3)+2*b(:,1),8*b(:,4)+12*b(:,2), ...
        16*b(:,5)+48*b(:,3)+12*b(:,1)];
    M=M+(.5*max(d.amp)*d.weight(k)/(1-d.initial))*bound./(w.^(1:4));
end
by=2*M0*M(:,3)+6*M(:,1).*M(:,2);
exBound=max(ev(i),ev(j))+h.*max(ed(i),ed(j))/4+h.^4.*M(:,4)/384;
eyBound=1.25*max([ey(i) ey(i+1) ey(j)],[],2)+h.^3.*by/(72*sqrt(3));
% Find the true minimum of the first state polynomial on every cell.
xl=a.X(i,1);xr=a.X(j,1);fl=f(i,1);fr=f(j,1);
A=2*(xl-xr)+h.*(fl+fr);B=3*(xr-xl)-h.*(2*fl+fr);C=h.*fl;
disc=B.^2-3*A.*C;sgn=ones(size(B));sgn(B<0)=-1;
q=-B-sgn.*sqrt(max(0,disc));
root=[q./(3*A),C./q];
root(~isfinite(root)|root<0|root>1|disc<0)=0;
s=[zeros(numel(i),1) ones(numel(i),1) root];
val=xl+s.*(C+s.*(B+s.*A));
[minimum,idx]=min(val,[],'all','linear');[cellId,~]=ind2sub(size(val),idx);
time=t(i(cellId))+s(idx)*h(cellId);
result=struct('StateBound',max(exBound),'AlgebraicBound',max(eyBound), ...
    'ParameterError',abs(sol.parameters(1)-.5),'Minimum',minimum, ...
    'PeakTimeError',abs(time-d.center),'MinimumError',abs(minimum-.75), ...
    'NodeError',max(ev),'AlgebraicNodeError',max(ey));
end

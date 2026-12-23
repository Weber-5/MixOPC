function y=link(L,v)
%LINK Use the actual phase time indices. The input contains unique symbols,
% including shared times, so the derivative of an identity link is zero.
np=L.np;nt=L.nt;par=v(nt+(1:np)); count=numel(L.parts);
x0=cell(count,1);xf=x0;u0=x0;uf=x0;
pos=nt+np; it=zeros(2,count);
for k=1:count
    a=L.parts{k}; it(:,k)=a.times;
    w=reshape(v(pos+(1:2*a.d)),a.d,2);pos=pos+2*a.d;
    x0{k}=w(1:a.n,1);xf{k}=w(1:a.n,2);
    u0{k}=w(a.n+1:end,1);uf{k}=w(a.n+1:end,2);
end
t0=reshape(v(it(1,:)),count,1);tf=reshape(v(it(2,:)),count,1);
[lin,nonlin]=L.mp.linkfunctions(x0,xf,u0,uf,par,t0,tf,L.mp.data);
y=[0;lin(:);nonlin(:)];
end

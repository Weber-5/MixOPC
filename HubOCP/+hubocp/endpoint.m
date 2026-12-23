function y=endpoint(a,v)
%ENDPOINT Mayer term, last path row, physical endpoint conditions, duration.
p=a.model; np=numel(a.params); w=reshape(v(3+np:end),a.d,2);
t0=v(1);tf=v(2);par=v(3:2+np);
x0=w(1:a.n,1);xf=w(1:a.n,2);u0=w(a.n+1:end,1);uf=w(a.n+1:end,2);
f=p.functions_unscaled;
E=f{2}(x0,xf,u0,uf,par,t0,tf,p.data);
if a.ng
    [~,g]=hubocp.point(p,xf.',uf.',par.',tf);
else
    g=[];
end
if ~isempty(p.constraints.bl)
    B=f{6}(x0,xf,u0,uf,par,t0,tf,p.data,{});
else
    B=[];
end
y=[E;g(:);B(:)];
if a.durationRow,y=[y;tf-t0];end
end

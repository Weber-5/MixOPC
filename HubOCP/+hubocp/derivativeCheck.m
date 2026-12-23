function result=derivativeCheck(nlp,physical,ndirs)
%DERIVATIVECHECK Probe the assembled, scaled NLP, including multipliers.
% Fixed variables are excluded. The FD oracle evaluates the MATLAB model.
if nargin<2||isempty(physical),physical=nlp.layout.z0;end
if nargin<3,ndirs=4;end
scale=nlp.scale;x=(physical-scale.shift)./scale.dx;
f=nlp.funcs;J=f.jacobian(x);grad=f.gradient(x);
s=.731;lambda=sin((1:numel(nlp.cl))'+.403);
exact=isfield(f,'hessian');
if exact
    LT=f.hessian(x,s,lambda);
    assert(nnz(triu(LT,1))==0,'hubocp:Triangle','Expected exact lower triangle.');
    extraH=outside(LT,f.hessianstructure()); H=LT+tril(LT,-1).';
else
    extraH=0;
end
val0=original(nlp,x);
ferr=rel([f.objective(x);f.constraints(x)],val0);
E=zeros(ndirs,4);outsideJ=outside(J,f.jacobianstructure());
for k=1:ndirs
    d=sin((1:numel(x))'*(k+.32)+k*.3).*max(1,abs(x));
    d(nlp.lb==nlp.ub)=0;
    h=eps^(1/3);
    plus=original(nlp,x+h*d);minus=original(nlp,x-h*d);
    col=(plus-minus)/(2*h);
    E(k,1)=rel(col(1),grad(:).'*d);
    E(k,2)=rel(col(2:end),J*d);
    if exact
        gp=s*f.gradient(x+h*d)+f.jacobian(x+h*d).'*lambda;
        gm=s*f.gradient(x-h*d)+f.jacobian(x-h*d).'*lambda;
        E(k,3)=rel((gp-gm)/(2*h),H*d);
        dh=2e-4;
        curvature=[s;lambda].'*((original(nlp,x+dh*d)-val0)+(original(nlp,x-dh*d)-val0))/dh^2;
        E(k,4)=rel(curvature,d.'*(H*d));
    end
end
e=max(E,[],1);
if ~exact,e(3:4)=NaN;end
ok=all(isfinite(E),'all')&&ferr<1e-9&&outsideJ==0&&extraH==0&& ...
    e(1)<1e-5&&e(2)<1e-5&&(~exact||(e(3)<5e-5&&e(4)<2e-3));
result=table(ferr,e(1),e(2),e(3),e(4),outsideJ,extraH,ok, ...
    'VariableNames',{'Model','Gradient','Jv','Hv','Curvature','OutsideJ','OutsideH','Pass'});
end

function val=original(nlp,z)
s=nlp.scale;L=nlp.layout;v=s.dx.*z+s.shift;obj=0;c=zeros(nlp.raw.ns,1);
linkidx=(1:L.nt+L.np).';
for k=1:numel(L.parts)
    a=L.parts{k};prefix=[a.times;a.params];
    for j=1:a.K
        y=hubocp.element(a,v([prefix;a.elem(:,j)]),[a.mesh(j);a.mesh(j+1)-a.mesh(j)]);
        obj=obj+y(1);c(a.defect(:,j))=y(2:end);
    end
    edge=[a.W(:,1);a.W(:,end)];
    y=hubocp.endpoint(a,v([prefix;edge]));
    obj=obj+y(1);c(a.boundary)=y(2:end);
    linkidx=[linkidx;edge]; %#ok<AGROW>
end
if ~isempty(L.links),y=hubocp.link(L,v(linkidx));c(L.links)=y(2:end);end
val=[obj*s.sf;c(nlp.active).*s.dc];
end

function gap=rel(x,y)
gap=norm(x-y,inf)/max([1,norm(x,inf),norm(y,inf)]);
end
function n=outside(A,P)
n=nnz(A-A.*P);
end

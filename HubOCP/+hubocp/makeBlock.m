function [b,cache]=makeBlock(local,vars,mesh,lower,upper,opt,kind,context,cache)
%MAKEBLOCK One local graph for all elements with the same physical equations.
% Output 1 contributes to cost. Other outputs have distinct constraint rows.
n=size(vars,1); K=size(vars,2); m=numel(lower);
assert(size(mesh,1)==2&&size(mesh,2)==K&&numel(upper)==m,'hubocp:Block','Invalid block dimensions.');
assert(numel(unique(vars(:,1)))==n,'hubocp:Block','A block must not alias a variable within a column.');
b.vars=vars; b.mesh=mesh; b.cl=repmat(lower(:),K,1);b.cu=repmat(upper(:),K,1);
b.rows=m;b.native=[];b.codegen=0;b.sx=0;b.eval={};b.ji=[];b.jj=[];b.hi=[];b.hj=[];
b.numeric=local;b.manual=[];
b.profile=zeros(1,5);
if nargin<9,cache=[];end
if ~isempty(cache)
    assert(cache.n==n&&cache.m==m,'hubocp:Cache','Element shape changed.');
    b.ji=cache.ji;b.jj=cache.jj;b.hi=cache.hi;b.hj=cache.hj;b.native=cache.native;
    if isempty(b.native),b.eval=mapped(cache.fn,K,opt.threads);end
    return
end
if opt.derivative=="analytic"
    b.manual=hubocp.manual(opt.provider,kind,context,n,m,opt.hessian=="exact");
    [b.ji,b.jj]=find(b.manual.Jpattern);
    if opt.hessian=="exact",[b.hi,b.hj]=find(b.manual.Hpattern);end
    return
end
if opt.derivative=="fd"
    assert(~opt.native,'hubocp:Derivative','MEX generation requires automatic differentiation.');
    [ri,ci]=ndgrid(1:m+1,1:n);
    b.ji=ri(:);b.jj=ci(:);
    return
end
ticGraph=tic;
if opt.graph=="mx"
    symbol=@casadi.MX.sym;
else
    symbol=@casadi.SX.sym;
end
% A few shared parameters can touch every defect. Discover their columns
% separately so the sparse node graph does not inherit their connectivity.
% Keep the full input vector for the objective and weighted Hessian.
split=opt.separateParameters && kind=="element" && m>0;
if split
    prefix=2+numel(context.params);
    header=symbol('times_parameters',prefix);
    nodes=symbol('node_variables',n-prefix);
    v=[header;nodes];
else
    v=symbol('v',n);
end
ab=symbol('mesh',2);
y=local(v,ab);
if isnumeric(y) || isa(y,'casadi.DM')
    if opt.graph=="mx",y=casadi.MX(y);else,y=casadi.SX(y);end
end
assert(strcmp(class(v),class(y)),'hubocp:GraphType','Callback must preserve the selected graph type.');
assert(isequal(size(y),[m+1 1]),'hubocp:Block','Expected %d outputs, got %d.',m+1,numel(y));
y=densify(y);
mark=toc(ticGraph);b.profile(1)=mark;
% A stage cost can depend on every state. Including that dense row in
% forward coloring makes all otherwise independent columns conflict. Take
% its scalar reverse sweep separately on large elements.
if split
    constraints=y(2:end);
    derivatives=[jacobian(y(1),v);jacobian(constraints,header) jacobian(constraints,nodes)];
elseif n>=64 && m>0
    derivatives=[jacobian(y(1),v);jacobian(y(2:end),v)];
else
    derivatives=jacobian(y,v);
end
[J,b.ji,b.jj]=entries(derivatives,false);
stamp=toc(ticGraph);b.profile(2)=stamp-mark;mark=stamp;
cfg=struct('cse',opt.cse);
fns={casadi.Function('values',{v,ab},{y},cfg),casadi.Function('derivatives',{v,ab},{J},cfg)};
stamp=toc(ticGraph);b.profile(3)=stamp-mark;mark=stamp;
if opt.hessian=="exact"
    lam=symbol('multipliers',m+1);
    [H,b.hi,b.hj]=entries(hessian(lam.'*y,v),true);
    stamp=toc(ticGraph);b.profile(4)=stamp-mark;mark=stamp;
    fns{3}=casadi.Function('curvature',{v,ab,lam},{H},cfg);
    b.profile(5)=toc(ticGraph)-mark;
end
b.sx=toc(ticGraph);
if opt.native
    [b.native,b.codegen]=hubocp.compile(fns,opt);
else
    b.eval=mapped(fns,K,opt.threads);
end
cache=struct('ji',b.ji,'jj',b.jj,'hi',b.hi,'hj',b.hj,'native',b.native,'fn',{fns},'n',n,'m',m);
end

function mappedFns=mapped(fns,K,threads)
mappedFns=fns;
if K==1,return;end
for i=1:numel(fns)
    if threads>1
        mappedFns{i}=fns{i}.map(K,'thread',min(threads,K));
    else
        mappedFns{i}=fns{i}.map(K,'serial');
    end
end
end

function [v,i,j]=entries(A,lower)
pattern=A.sparsity(); [i,j]=pattern.get_triplet();
i=double(i(:))+1; j=double(j(:))+1;
if lower
    keep=i>=j;i=i(keep);j=j(keep);
end
if isempty(i)
    if isa(A,'casadi.MX'),v=casadi.MX.zeros(0,1);else,v=casadi.SX.zeros(0,1);end
else
    v=reshape(densify(A(i+size(A,1)*(j-1))),numel(i),1);
end
end

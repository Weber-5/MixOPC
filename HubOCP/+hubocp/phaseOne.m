function [warm,diagnosis]=phaseOne(nlp,initial)
%PHASEONE Bounded L1 elastic restoration. Never certify softened constraints.
% The only terms added to a row are +positive(i)-negative(i). Keep original
% variable bounds. On return the caller must solve the hard NLP again.
if nargin<2,initial=nlp.layout.z0;end
env=hubocp.initialize(nlp.opt.ipopt.linear_solver);scale=nlp.scale;
q=min(nlp.ub,max(nlp.lb,(initial(:)-scale.shift)./scale.dx));
n=numel(q);m=numel(nlp.cl); F=nlp.funcs;
v=F.constraints(q);
assert(all(isfinite(v)),'hubocp:PhaseI','Nonfinite elasticity start. Check the model domain.');
z=[q;max(0,nlp.cl-v);max(0,v-nlp.cu)];
A=[speye(m) -speye(m)];J=[F.jacobianstructure(),spones(A)];
f=struct('objective',@(t)sum(t(n+1:end)),'gradient',@(~)[zeros(n,1);ones(2*m,1)], ...
    'constraints',@(t)F.constraints(t(1:n))+A*t(n+1:end), ...
    'jacobian',@(t)[F.jacobian(t(1:n)) A],'jacobianstructure',@()J);
if isfield(F,'hessian')
    f.hessianstructure=@()blkdiag(F.hessianstructure(),sparse(2*m,2*m));
    f.hessian=@(t,~,lam)blkdiag(F.hessian(t(1:n),0,lam),sparse(2*m,2*m));
end
o=struct('ipopt',nlp.opt.ipopt,'lb',[nlp.lb;zeros(2*m,1)],'ub',[nlp.ub;inf(2*m,1)],'cl',nlp.cl,'cu',nlp.cu);
[res,info,log,seconds]=hubocp.dispatch(z,f,o,env);
warm.z=scale.shift+scale.dx.*res(1:n);
c=F.constraints(res(1:n));
stretch=max(max(nlp.cl-c,c-nlp.cu),0)./scale.dc;
indices=find(nlp.active);
[peak,where]=max(stretch);
diagnosis=struct('status',info.status,'iterations',info.iter,'seconds',seconds, ...
    'initial',max([0;(nlp.cl-v)./scale.dc;(v-nlp.cu)./scale.dc]), ...
    'maxViolation',peak,'worstRow',indices(where),'L1scaled',sum(res(n+1:end)), ...
    'rowViolations',sparse(indices,ones(m,1),stretch,nlp.raw.ns,1),'log',log);
end

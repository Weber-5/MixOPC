function kernel=manual(provider,kind,context,n,m,exact)
%MANUAL Register an explicit analytic block derivative contract. The factory
% provider(kind,context) supplies Jpattern and jac(v,ab), and optionally
% Hpattern and hess(v,ab,lambda). The first output row is always the cost.
% context is a phase layout for element/endpoint, or full layout for links.
kernel=provider(kind,context);
assert(isfield(kernel,'Jpattern')&&isfield(kernel,'jac')&& ...
    isequal(size(kernel.Jpattern),[m+1,n]),'hubocp:Provider','Expected a (1+m)-by-n Jacobian pattern.');
kernel.Jpattern=spones(sparse(kernel.Jpattern));
if exact
    assert(isfield(kernel,'Hpattern')&&isfield(kernel,'hess')&&isequal(size(kernel.Hpattern),[n,n]), ...
        'hubocp:Provider','Expected a square lower triangular Hessian pattern.');
    kernel.Hpattern=spones(sparse(kernel.Hpattern));
    assert(nnz(triu(kernel.Hpattern,1))==0,'hubocp:Provider','Supply the lower triangle only.');
end
end

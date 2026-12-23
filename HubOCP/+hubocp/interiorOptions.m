function opt=interiorOptions(linearSolver,assembly,graph)
%INTERIOROPTIONS Explicit cold-start preset for a smooth, mostly interior NLP.
% Measured on the synthetic chain. Keep the standard barrier initialization
% for problems with active bounds until checked on the intended model.
if nargin<1,linearSolver='ma57';end
if nargin<2,assembly='matlab';end
if nargin<3,graph='sx';end
solver=hubocp.linearSolver(linearSolver);
ip=struct('linear_solver',solver,'mu_strategy','monotone','mu_init',1e-11, ...
    'bound_mult_init_val',1e-7,'constr_mult_init_max',0, ...
    'dual_inf_tol',1e-7,'compl_inf_tol',1e-7);
switch solver
    case 'ma57'
        ip.ma57_pivot_order=2;
        ip.ma57_pivtol=1e-6;
        ip.ma57_pre_alloc=2.2;
    case 'ma86'
        ip.ma86_order='amd';
    case 'ma97'
        ip.ma97_order='amd';
end
opt=struct('cse',false,'assembly',string(assembly),'graph',string(graph),'ipopt',ip);
end

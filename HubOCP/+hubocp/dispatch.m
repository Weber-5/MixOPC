function [x,info,log,elapsed]=dispatch(z,funcs,options,env)
%DISPATCH Identical mexIPOPT entry and timing boundary for both backends.
assert(strcmpi(options.ipopt.linear_solver,env.linearSolver),'hubocp:WrongSolver', ...
    'The runtime probe and requested linear solver differ.');
if ~isempty(env.hsl), options.ipopt.hsllib=env.hsl;end
ticIP=tic;
% Skip ipopt.m's repeated ver('matlab') only for the tested gateway.
if ispc && ~isempty(env.ipoptMex) && strcmpi(which('ipopt_win_mingw'),env.ipoptMex)
    gateway=@ipopt_win_mingw;
    if isfield(options,'auxdata')
        funcs=withAuxData(funcs,options.auxdata);
        options=rmfield(options,'auxdata');
    end
elseif isfield(options,'auxdata')
    gateway=@ipopt_auxdata;
else
    gateway=@ipopt;
end
log=evalc('[x,info]=gateway(z,funcs,options);');
elapsed=toc(ticIP);
if options.ipopt.print_level>=5
    assert(contains(lower(log),['ipopt version ' env.ipoptVersion ', running with linear solver ' env.linearSolver]), ...
        'hubocp:WrongSolver','Version or linear solver changed after initialization. %s',log(1:min(900,end)));
end
end

function target=withAuxData(f,d)
% Same argument convention as the installed ipopt_auxdata.m.
target=struct('objective',@(x)f.objective(x,d),'gradient',@(x)f.gradient(x,d), ...
    'constraints',@(x)f.constraints(x,d),'jacobian',@(x)f.jacobian(x,d), ...
    'jacobianstructure',@()f.jacobianstructure(d));
if isfield(f,'hessian')
    target.hessian=@(x,s,l)f.hessian(x,s,l,d);
    target.hessianstructure=@()f.hessianstructure(d);
end
if isfield(f,'iterfunc'), target.iterfunc=@(i,v,~)f.iterfunc(i,v,d);end
end

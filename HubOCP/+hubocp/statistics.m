function s=statistics(log)
%STATISTICS IPOPT fields use the wall column, not CPU or system time.
% The interface prints 1 ms resolution. Missing entries stay NaN.
s=struct();
s.version=token(log,'Ipopt version ([^, ]+)');
s.solver=lower(token(log,'running with linear solver (\w+)'));
s.exit=token(log,'EXIT:\s*([^\r\n]+)');
s.jacobianNNZ=number(log,'Number of nonzeros in equality constraint Jacobian\.*:\s*(\d+)') + ...
    number(log,'Number of nonzeros in inequality constraint Jacobian\.*:\s*(\d+)');
s.hessianNNZ=number(log,'Number of nonzeros in Lagrangian Hessian\.*:\s*(\d+)');
s.variables=number(log,'Total number of variables\.*:\s*(\d+)');
s.equalities=number(log,'Total number of equality constraints\.*:\s*(\d+)');
s.inequalities=number(log,'Total number of inequality constraints\.*:\s*(\d+)');
s.primal=number(log,'Constraint violation\.*:\s*\S+\s+(\S+)');
s.dual=number(log,'Dual infeasibility\.*:\s*\S+\s+(\S+)');
s.complementarity=number(log,'Complementarity\.*:\s*\S+\s+(\S+)');
s.kkt=number(log,'Overall NLP error\.*:\s*\S+\s+(\S+)');
s.restoration=numel(regexp(log,'(?m)^\s*\d+r\s+[-+.0-9Ee]','match'));
s.factor=wall(log,'LinearSystemFactorization');
s.augmentedSolve=wall(log,'StdAugSystemSolverMultiSolve');
if s.solver=="mumps" && s.factor==0 && s.augmentedSolve>0
    % Some Ipopt builds do not isolate MUMPS numeric factorization.
    s.factor=NaN;
end
s.scaling=wall(log,'LinearSystemScaling');
s.initialization=wall(log,'InitializeIterates');
s.barrier=wall(log,'UpdateBarrierParameter');
s.convergence=wall(log,'CheckConvergence');
s.reallocations=numel(regexp(log,'Reallocating memory for MA57','match'));
s.symbolic=wall(log,'LinearSystemSymbolicFactorization');
s.backsolve=wall(log,'LinearSystemBackSolve');
s.callbacks=wall(log,'Function Evaluations');
s.objective=wall(log,'Objective function');
s.gradient=wall(log,'Objective function gradient');
s.constraints=wall(log,'Equality constraints')+wall(log,'Inequality constraints');
s.jacobian=wall(log,'Equality constraint Jacobian')+wall(log,'Inequality constraint Jacobian');
s.hessian=wall(log,'Lagrangian Hessian');
end
function x=wall(log,label)
x=number(log,[label '\.*:\s*[^\r\n]*wall:\s*([-.+0-9Ee]+)']);
end
function v=number(log,pattern)
v=str2double(token(log,pattern));
end
function v=token(log,pattern)
a=regexp(log,pattern,'tokens','once');
if isempty(a),v="";else,v=string(strtrim(a{1}));end
end

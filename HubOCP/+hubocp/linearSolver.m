function name=linearSolver(value)
%LINEARSOLVER Normalize the explicitly requested backend. No silent fallback.
name=lower(string(value));
assert(isscalar(name)&&ismember(name,["ma57","ma86","ma97","mumps","pardisomkl"]), ...
    'hubocp:LinearSolver','Expected ma57, ma86, ma97, mumps or pardisomkl.');
name=char(name);
end

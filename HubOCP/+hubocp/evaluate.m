function out=evaluate(b,what,z,varargin)
%EVALUATE Evaluate a batch. Central differences are opt-in, never a fallback.
w=reshape(z(b.vars),size(b.vars));
if ~isempty(b.native)
    out=b.native(what,w,b.mesh,varargin{:});
elseif ~isempty(b.eval)
    fn=b.eval{what};out=full(fn(w,b.mesh,varargin{:}));
else
    K=size(w,2); count=[b.rows+1 numel(b.ji) numel(b.hi)];out=zeros(count(what),K);
    for k=1:K
        x=w(:,k); ab=b.mesh(:,k);
        if what==1
            out(:,k)=b.numeric(x,ab);
        elseif ~isempty(b.manual)
            if what==2
                A=b.manual.jac(x,ab); pattern=b.manual.Jpattern;
            else
                A=b.manual.hess(x,ab,varargin{1}(:,k));pattern=b.manual.Hpattern;
            end
            assert(isequal(size(A),size(pattern))&&nnz(A-A.*pattern)==0, ...
                'hubocp:Support','Manual derivatives outside the declared support.');
            out(:,k)=full(A(logical(pattern)));
        else
            for j=1:numel(x)
                delta=eps^(1/3)*max(1,abs(x(j))); e=zeros(size(x));e(j)=delta;
                out((j-1)*(b.rows+1)+(1:b.rows+1),k)=(b.numeric(x+e,ab)-b.numeric(x-e,ab))/(2*delta);
            end
        end
    end
end
end

function nlp=scaled(L,raw,active,opt)
%SCALED z = shift + dx.*q, c_ipopt = dc .* c_phys, f_ipopt = sf * f_phys.
% Scales are fixed during a solve. Rank is diagnostic, never used to
% delete constraints based on a single point's numerical Jacobian.
sf=opt.objectiveScale; nv=L.nv; nc=nnz(active);
dx=ones(nv,1);dc=ones(nc,1);shift=zeros(nv,1);
rank=struct('structural',NaN,'numerical',NaN,'rows',0);
if opt.scale~="none"
    span=L.ub-L.lb;finite=isfinite(span)&span>0;
    dx(finite)=span(finite);
    shift(finite)=L.lb(finite)+span(finite)/2;
    dx(~finite)=max(1,abs(L.z0(~finite)));
    dx=max(1e-10,min(1e10,dx));
end
if opt.rankCheck || opt.scale~="none"
    [~,J]=raw.derivatives(L.z0);
    eq=raw.cl==raw.cu & active;
    if opt.rankCheck
        sub=J(eq,L.lb~=L.ub);rank.rows=size(sub,1);
        rank.structural=sprank(raw.js(eq,L.lb~=L.ub));
        if numel(sub)<=1e6,rank.numerical=rankSmall(sub);end
    end
    if opt.scale~="none"
        A=J(active,:)*spdiags(dx,0,nv,nv);
        if opt.scale=="ruiz"
            for k=1:opt.ruizIterations
                row=normFactor(A,2);col=normFactor(A,1).';
                row=sqrt(row);col=sqrt(col);
                A=spdiags(row,0,nc,nc)*A*spdiags(col,0,nv,nv);
                dx=dx.*col;dc=dc.*row;
            end
        else
            dc=normFactor(A,2);
        end
    end
end
plain=opt.scale=="none";allRows=all(active);
sx=[];sc=[];
if ~plain,sx=spdiags(dx,0,nv,nv);sc=spdiags(dc,0,nc,nc);end
js=raw.js;hs=raw.hs;
if ~allRows,js=js(active,:);end
nvCalls=zeros(1,3); lastV=[]; lastJ=[];f=[];c=[];g=[];jac=[];
nlp.scale=struct('dx',dx,'dc',dc,'shift',shift,'sf',sf);
nlp.lb=(L.lb-shift)./dx;nlp.ub=(L.ub-shift)./dx;nlp.z0=(L.z0-shift)./dx;
nlp.cl=raw.cl(active).*dc;nlp.cu=raw.cu(active).*dc;
nlp.funcs=struct('objective',@objective,'constraints',@constraints,'gradient',@gradient, ...
    'jacobian',@jacobianValue,'jacobianstructure',@()js);
if opt.hessian=="exact"
    nlp.funcs.hessian=@hessianValue;nlp.funcs.hessianstructure=@()hs;
end
nlp.rank=rank; nlp.counts=@counts;
    function v=counts()
        v=nvCalls;
    end
    function refresh(q)
        if isequal(q,lastV),return;end
        if plain
            [f,c]=raw.values(q);
            if sf~=1,f=f*sf;end
            if ~allRows,c=c(active);end
        else
            [f,c]=raw.values(q.*dx+shift);
            f=f*sf;c=c(active).*dc;
        end
        lastV=q;nvCalls(1)=nvCalls(1)+1;
    end
    function differentiate(q)
        if isequal(q,lastJ),return;end
        if plain
            [g,jac]=raw.derivatives(q);
            if sf~=1,g=g*sf;end
            if ~allRows,jac=jac(active,:);end
        else
            [g,jac]=raw.derivatives(q.*dx+shift);
            g=g.*dx*sf;jac=sc*jac(active,:)*sx;
        end
        lastJ=q;nvCalls(2)=nvCalls(2)+1;
    end
    function out=objective(q)
        refresh(q);out=f;
    end
    function out=constraints(q)
        refresh(q);out=c;
    end
    function out=gradient(q)
        differentiate(q);out=g;
    end
    function out=jacobianValue(q)
        differentiate(q);out=jac;
    end
    function H=hessianValue(q,sigma,lambda)
        if allRows
            lam=lambda;
        else
            lam=zeros(raw.ns,1);lam(active)=lambda;
        end
        if plain
            H=raw.curvature(q,sigma*sf,lam);
        else
            lam(active)=lam(active).*dc;
            H=sx*raw.curvature(q.*dx+shift,sigma*sf,lam)*sx;
        end
        nvCalls(3)=nvCalls(3)+1;
    end
end

function v=normFactor(A,dim)
v=full(max(abs(A),[],dim));
v(v==0)=1;
v=1./max(1e-8,min(1e8,v));
end

function r=rankSmall(A)
r=rank(full(A));
end

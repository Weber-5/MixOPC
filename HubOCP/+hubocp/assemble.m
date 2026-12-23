function raw=assemble(blocks,nv,z0,check,assembly)
%ASSEMBLE Precompute all triplets. An element may contribute to a shared
% parameter many times. sparse() adds duplicate contributions exactly once.
if nargin<5,assembly="matlab";end
fast=assembly=="csc";
nb=numel(blocks); I=cell(nb,1);J=I;A=I;B=I;lo=I;hi=I;
offset=0; nd=0; nh=0;
for k=1:nb
    b=blocks{k}; K=size(b.vars,2); m=b.rows;
    lo{k}=b.cl;hi{k}=b.cu;
    b.cidx=offset+(1:m*K); offset=offset+m*K;
    rows=(b.ji(:)-1)+(offset-m*K+(0:K-1)*m);
    rows(b.ji==1,:)=0; cols=b.vars(b.jj,:);
    I{k}=rows(:); J{k}=cols(:); b.dstart=nd+1; nd=nd+numel(rows);
    ii=b.vars(b.hi,:);jj=b.vars(b.hj,:);
    A{k}=max(ii(:),jj(:));B{k}=min(ii(:),jj(:));
    b.hstart=nh+1; nh=nh+numel(ii);
    if check
        y=hubocp.evaluate(b,1,z0);
        for q=unique([1,ceil(K/2),K])
            ref=b.numeric(z0(b.vars(:,q)),b.mesh(:,q));
            assert(all(isfinite(ref)) && all(isfinite(y(:,q))) && ...
                max(abs(y(:,q)-ref)./max(1,abs(ref)))<=1e-9, ...
                'hubocp:Graph','Graph disagrees with the original MATLAB callback in block %d.',k);
        end
    end
    blocks{k}=b;
end
ni=vertcat(I{:});nj=vertcat(J{:});
gradMask=ni==0;gv=nj(gradMask);
ri=ni(~gradMask);cj=nj(~gradMask);
hiRow=vertcat(A{:});hiCol=vertcat(B{:});
raw.cl=vertcat(lo{:});raw.cu=vertcat(hi{:});
raw.ns=offset;
js=spones(sparse(ri,cj,1,offset,nv));
hs=spones(sparse(hiRow,hiCol,1,nv,nv));
raw.js=js;raw.hs=hs;kernel=[];jplan=[];hplan=[];
if fast
    kernel=hubocp.scatterKernel();
    jplan=kernel(js,ni,nj);hplan=kernel(hs,hiRow,hiCol);
    % The nested callback no longer needs the full triplet arrays.
    ri=[];cj=[];hiRow=[];hiCol=[];gradMask=[];gv=[];
end
raw.values=@values;raw.derivatives=@derivatives;raw.curvature=@curvature;
raw.times=struct('graph',sum(cellfun(@(b)b.sx,blocks)),'compile',sum(cellfun(@(b)b.codegen,blocks)));
profile=zeros(1,5);
for i=1:nb,profile=profile+blocks{i}.profile;end
raw.times.graphStages=cell2struct(num2cell(profile), ...
    {'expressions','jacobian','valueFunctions','hessian','hessianFunction'},2);
    function [cost,c]=values(z)
        cost=0;c=zeros(offset,1);
        for i=1:nb
            block=blocks{i}; yk=hubocp.evaluate(block,1,z);
            cost=cost+sum(yk(1,:)); c(block.cidx)=reshape(yk(2:end,:),[],1);
        end
    end
    function [g,jac]=derivatives(z)
        if fast,vals=cell(nb,1);else,vals=zeros(nd,1);end
        for i=1:nb
            block=blocks{i};
            local=hubocp.evaluate(block,2,z);
            if fast
                vals{i}=local;
            else
                vals(block.dstart:block.dstart+numel(local)-1)=local;
            end
        end
        if fast,[jac,g]=kernel(js,jplan,vals);return;end
        g=full(sparse(gv,1,vals(gradMask),nv,1));
        jac=sparse(ri,cj,vals(~gradMask),offset,nv);
    end
    function H=curvature(z,sigma,lambda)
        if fast,vals=cell(nb,1);else,vals=zeros(nh,1);end
        for i=1:nb
            block=blocks{i};
            if isempty(block.hi),continue;end
            K0=size(block.vars,2);
            mult=[repmat(sigma,1,K0);reshape(lambda(block.cidx),block.rows,K0)];
            local=hubocp.evaluate(block,3,z,mult);
            if fast
                vals{i}=local;
            else
                vals(block.hstart:block.hstart+numel(local)-1)=local;
            end
        end
        if fast,H=kernel(hs,hplan,vals);return;end
        H=sparse(hiRow,hiCol,vals,nv,nv);
    end
end

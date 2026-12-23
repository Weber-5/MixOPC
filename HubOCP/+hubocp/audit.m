function audit=audit(L,sol,samples)
%AUDIT Check unscaled physics directly using the original numeric callbacks.
% No generated kernels, clipping, postprocessing or scaled NLP residuals.
% At internal samples reconstruct cubic Hermite states and quadratic inputs.
if nargin<3,samples=9;end
validateattributes(samples,{'numeric'},{'scalar','integer','>=',1});
z=sol.z; audit.bounds=violation(z,L.lb,L.ub);
audit.defect=0;audit.path=0;audit.boundary=0;audit.link=0;
audit.objective=0;audit.offGrid=0;audit.localError=0;audit.phases=cell(size(L.parts));
for k=1:numel(L.parts)
    a=L.parts{k};p=a.model;C=p.constraints;ph=sol.phaseSol{k};
    t=ph.T(:);x=ph.X;u=ph.U;
    assert(all(diff(t)>0),'hubocp:Duration','A solved phase has nonpositive duration.');
    [f,g,l]=hubocp.point(p,x,u,repmat(sol.parameters(:).',a.M,1),t);
    i=(1:a.r:a.M-1).';j=i+a.r; h=t(j)-t(i);xl=x(i,:);xr=x(j,:);fl=f(i,:);fr=f(j,:);
    switch a.scheme
        case "hermite"
            d=[x(i+1,:)-(xl+xr)/2-h.*(fl-fr)/8, xr-xl-h.*(fl+4*f(i+1,:)+fr)/6];
            stage=sum(h.*(l(i)+4*l(i+1)+l(j))/6);
        case "trapezoidal"
            d=xr-xl-h.*(fl+fr)/2;stage=sum(h.*(l(i)+l(j))/2);
        case "backward-euler"
            d=xr-xl-h.*fr;stage=sum(h.*l(j));
        case "radau3"
            d=[x(i+1,:)-xl-h.*(5*f(i+1,:)-fr)/12, xr-xl-h.*(3*f(i+1,:)+fr)/4];
            stage=sum(h.*(3*l(i+1)+l(j))/4);
    end
    a0={x(1,:).',x(end,:).',u(1,:).',u(end,:).',sol.parameters,t(1),t(end),p.data};
    term=p.functions_unscaled{2}(a0{:});
    if ~isempty(C.bl)
        b=p.functions_unscaled{6}(a0{:},{});
        audit.boundary=max(audit.boundary,violation(b(:),C.bl(:),C.bu(:)));
    end
    audit.objective=audit.objective+stage+term;
    audit.defect=max(audit.defect,absmax(d));
    audit.path=max(audit.path,violation(g,a.gl.',a.gu.'));
    err=zeros(a.K,1); breach=err; mxState=err;mxInput=err;mxPath=err;
    for s=(1:samples)/(samples+1)
        [xs,us,xsDot]=hubocp.interpolate(a,x,u,f,h,i,j,s);
        ts=t(i)+s*h;
        [fs,gs]=hubocp.point(p,xs,us,repmat(sol.parameters(:).',a.K,1),ts);
        err=max(err,h.*max(abs(xsDot-fs),[],2));
        mxState=max(mxState,rowGap(xs,p.states.xl,p.states.xu));
        mxInput=max(mxInput,rowGap(us,p.inputs.ul,p.inputs.uu));
        mxPath=max(mxPath,rowGap(gs,a.gl,a.gu));
    end
    % The sample grid alone misses narrow peaks. Include all stationary
    % points of bounded scalar state and control polynomials.
    limited=isfinite(p.states.xl)|isfinite(p.states.xu);
    peakFraction=zeros(a.K,1);
    if any(limited)
        fl0=fl;if a.scheme=="radau3",fl0=f(i+1,:);end
        [low,high,sLow,sHigh]=hubocp.extrema(xl(:,limited),xr(:,limited),fl0(:,limited),fr(:,limited),h,a.scheme);
        below=reshape(p.states.xl(limited),1,[])-low;
        above=high-reshape(p.states.xu(limited),1,[]);
        [cellGap,idx]=max([below above],[],2);
        where=[sLow sHigh];
        peakFraction=where(sub2ind(size(where),(1:a.K)',idx));
        peakFraction(cellGap<=0)=0;
        mxState=max(mxState,cellGap);
    end
    % Every scalar quadratic input can have one extremum within a cell.
    if a.r==2&&a.m
        q=.5;if a.scheme=="radau3",q=1/3;end
        delta=u(j,:)-u(i,:);aa=(u(i+1,:)-u(i,:)-q*delta)/(q*(q-1));bb=delta-aa;
        zeta=-bb./(2*aa);zeta(~isfinite(zeta) | zeta<=0 | zeta>=1)=0;
        extreme=u(i,:)+zeta.*(bb+zeta.*aa);
        mxInput=max(mxInput,rowGap(extreme,p.inputs.ul,p.inputs.uu));
    end
    breach=max([breach mxState mxInput mxPath],[],2);
    audit.phases{k}=struct('error',err,'breach',breach,'state',mxState,'input',mxInput,'path',mxPath,'peakFraction',peakFraction);
    audit.offGrid=max(audit.offGrid,absmax(breach));audit.localError=max(audit.localError,absmax(err));
end
if ~isempty(L.mp)
    c=L.mp.constraints;lo=[c.bll.linear(:);c.bll.nonlinear(:)];hi=[c.blu.linear(:);c.blu.nonlinear(:)];
    if ~isempty(lo)
        vars=z(1:L.nt+L.np);
        for k=1:numel(L.parts)
            w=L.parts{k}.W;vars=[vars;z(w(:,1));z(w(:,end))]; %#ok<AGROW>
        end
        value=hubocp.link(L,vars);
        audit.link=violation(value(2:end),lo,hi);
    end
end
audit.nodes=max([audit.bounds audit.defect audit.path audit.boundary audit.link]);
audit.costError=abs(sol.cost.J-audit.objective)/max(1,abs(audit.objective));
audit.samples=samples;
audit.valid=all(isfinite([audit.nodes audit.costError audit.localError audit.offGrid]))&&audit.nodes<=1e-6&&audit.costError<=1e-8;
end
function m=absmax(x)
if ~all(isfinite(x),'all'),m=inf;else,m=max([0;abs(x(:))]);end
end
function r=rowGap(x,lo,hi)
if isempty(x),r=zeros(size(x,1),1);return;end
r=max(max(0,max(lo(:).'-x,x-hi(:).')),[],2);
r(any(~isfinite(x),2))=inf;
end
function r=violation(x,lo,hi)
if isempty(x),r=0;elseif ~all(isfinite(x),'all'),r=inf;else,r=max(0,max(max(lo-x,x-hi),[],'all'));end
end

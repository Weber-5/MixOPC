function warm=transfer(from,sol,to,dual)
%TRANSFER Regrid an iterate in each phase separately. Never interpolate
% through an event. Reinitialise multipliers if rows or schemes change.
% from/to are layouts in physical coordinates.
if nargin<4,dual=false;end
assert(from.nt==to.nt && from.np==to.np && numel(from.parts)==numel(to.parts),'hubocp:Transfer','Incompatible phases or shared design.');
z=to.z0; common=1:to.nt+to.np;
z(common)=sol.z(common);
if dual
    assert(isfield(sol,'multipliers')&&numel(from.links)==numel(to.links),'hubocp:Transfer','Dual transfer unavailable.');
    u=sol.multipliers;
    v=struct('zl',zeros(size(z)),'zu',zeros(size(z)),'lambda',zeros(max([to.links(:);to.parts{end}.boundary(:);to.parts{end}.defect(:)]),1));
    v.zl(common)=u.zl(common);v.zu(common)=u.zu(common);
    v.lambda(to.links)=u.lambda(from.links);
end
for k=1:numel(to.parts)
    a=from.parts{k}; b=to.parts{k}; p=sol.phaseSol{k};
    assert(a.d==b.d && a.n==b.n && isequal(a.times,b.times),'hubocp:Transfer','Changed dimensions require a new reset map.');
    bin=discretize(b.tau(:),a.mesh);
    left=1+(bin-1)*a.r;right=left+a.r;
    h=p.T(right)-p.T(left);
    s=(p.t0+(p.tf-p.t0)*b.tau(:)-p.T(left))./h;
    f=hubocp.point(a.model,p.X,p.U,repmat(sol.parameters(:).',a.M,1),p.T);
    [x,c]=hubocp.interpolate(a,p.X,p.U,f,h,left,right,s);
    z(b.W)=[x c].';
    if dual
        assert(a.scheme==b.scheme && size(a.defect,1)==size(b.defect,1) && numel(a.boundary)==numel(b.boundary), ...
            'hubocp:Transfer','Changed constraints or method. Transfer primals only.');
        v.zl(b.W)=interp1(a.tau,reshape(u.zl(a.W),a.d,a.M).',b.tau(:)).';
        v.zu(b.W)=interp1(a.tau,reshape(u.zu(a.W),a.d,a.M).',b.tau(:)).';
        old=reshape(u.lambda(a.defect),size(a.defect));
        centers=(b.mesh(1:end-1)+b.mesh(2:end))/2;
        parent=discretize(centers,a.mesh);
        fresh=old(:,parent);
        % Discrete path multipliers represent mass over the cell. This is
        % an initial estimate only, not a continuous costate reconstruction.
        widths=diff(a.mesh); weights=diff(b.mesh)./widths(parent);
        fresh(a.r*a.n+1:end,:)=fresh(a.r*a.n+1:end,:).*weights;
        v.lambda(b.defect)=fresh;v.lambda(b.boundary)=u.lambda(a.boundary);
    end
end
warm.z=min(to.ub,max(to.lb,z));
if dual,warm.multipliers=v;end
end

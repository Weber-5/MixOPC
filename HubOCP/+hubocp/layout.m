function layout = layout(problem,guess,opt)
%LAYOUT Physical variables [unique times; shared parameters; phase trajectories].
% At each node W = [x;u]. Algebraic variables occupy independent u columns.
multi=isfield(problem,'phases');
if multi
    ps=problem.phases; gs=guess.phases; mp=problem.mp;
    tl=mp.time.t_min(:); tu=mp.time.t_max(:); ti=guess.mp.time(:);
    pp=mp.parameters; pi0=guess.mp.parameters(:);
else
    ps={problem}; gs={guess}; mp=[];
    tl=[problem.time.t0_min;problem.time.tf_min];
    tu=[problem.time.t0_max;problem.time.tf_max];
    ti=[guess.t0;guess.tf]; pp=problem.parameters; pi0=guess.parameters(:);
end
nt=numel(tl); np=numel(pp.pl);
lo=[tl;pp.pl(:)]; hi=[tu;pp.pu(:)]; z=[ti;pi0];
assert(numel(lo)==numel(hi) && numel(ti)==nt && numel(pi0)==np,'hubocp:Size','Time or shared parameter dimension mismatch.');
parts=cell(numel(ps),1);
for j=1:numel(ps)
    p=ps{j}; g=gs{j};
    if multi, it=[p.time.t0_idx;p.time.tf_idx]; else, it=[1;2]; end
    assert(it(1)~=it(2)&&all(it<=nt & it>0),'hubocp:Time','Each phase needs distinct valid time indices.');
    lo(it)=max(lo(it),[p.time.t0_min;p.time.tf_min]);
    hi(it)=min(hi(it),[p.time.t0_max;p.time.tf_max]);
    assert(numel(p.parameters.pl)==np && numel(p.parameters.pu)==np,'hubocp:Parameters','Phases must share a common parameter vector.');
    ip=nt+(1:np)';
    lo(ip)=max(lo(ip),p.parameters.pl(:)); hi(ip)=min(hi(ip),p.parameters.pu(:));
    assert(ti(it(2))>ti(it(1)),'hubocp:Time','Initial phase duration must be positive.');
    s=p.states; u=p.inputs; c=p.constraints;
    assert(~isfield(u,'N')||u.N==0,'hubocp:Controls','Only one input block per collocation node (N=0) is supported.');
    rejectRates(s,'x'); rejectRates(u,'u');
    assert(~isfield(p,'setpoints') || (isempty(p.setpoints.states)&&isempty(p.setpoints.inputs)), ...
        'hubocp:References','Supply time-dependent references in the stage function.');
    assert(~isfield(c,'g_neq_ActiveTime') || all(cellfun('isempty',c.g_neq_ActiveTime)), ...
        'hubocp:Windows','Split time-windowed constraints into phases first.');
    n=numel(s.xl); m=numel(u.ul); d=n+m; ng=c.ng_eq+numel(c.gl);
    assert(numel(s.xu)==n&&numel(u.uu)==m&&numel(c.gu)==numel(c.gl)&&numel(c.bu)==numel(c.bl),'hubocp:Bounds','Inconsistent bound dimensions.');
    scheme=string(perPhase(opt.scheme,j));
    assert(isscalar(scheme)&&ismember(scheme,["hermite","trapezoidal","backward-euler","radau3"]),'hubocp:Scheme','Unsupported scheme.');
    mesh=perPhase(opt.mesh,j);
    if isempty(mesh)
        K=opt.intervals(min(j,numel(opt.intervals)));
        validateattributes(K,{'numeric'},{'scalar','positive','integer'});
        mesh=linspace(0,1,K+1);
    end
    mesh=mesh(:).';
    assert(numel(mesh)>=2&&mesh(1)==0&&mesh(end)==1&&all(diff(mesh)>0),'hubocp:Mesh','Use strictly increasing normalized boundaries [0,...,1].');
    K=numel(mesh)-1;
    switch scheme
        case "hermite", local=[0;.5];
        case "radau3", local=[0;1/3];
        otherwise, local=0;
    end
    tau=[reshape(mesh(1:K)+local.*diff(mesh),1,[]) 1];
    M=numel(tau); r=numel(local);
    lower=repmat([s.xl(:);u.ul(:)],1,M); upper=repmat([s.xu(:);u.uu(:)],1,M);
    lower(:,1)=max(lower(:,1),[s.x0l(:);u.u0l(:)]);
    upper(:,1)=min(upper(:,1),[s.x0u(:);u.u0u(:)]);
    if isfield(s,'x0') && ~isempty(s.x0)
        lower(1:n,1)=max(lower(1:n,1),s.x0(:)); upper(1:n,1)=min(upper(1:n,1),s.x0(:));
    end
    lower(1:n,M)=max(lower(1:n,M),s.xfl(:)); upper(1:n,M)=min(upper(1:n,M),s.xfu(:));
    W=[samples(g,'states',tau,n);samples(g,'inputs',tau,m)];
    idx=reshape(numel(lo)+(1:d*M),d,M);
    lo=[lo;lower(:)]; hi=[hi;upper(:)]; z=[z;W(:)]; %#ok<AGROW>
    a=struct('n',n,'m',m,'d',d,'ng',ng,'scheme',scheme,'M',M,'K',K,'r',r, ...
        'mesh',mesh,'tau',tau,'W',idx,'times',it,'params',ip,'model',p, ...
        'gl',[zeros(c.ng_eq,1); c.gl(:)],'gu',[zeros(c.ng_eq,1); c.gu(:)]);
    a.elem=reshape(idx(:,reshape((0:r)'+(1:r:M-1),1,[])),(r+1)*d,K);
    a.durationRow=tl(it(2))-tu(it(1))<opt.minDuration;
    a.fixed=[p.time.t0_min==p.time.t0_max;p.time.tf_min==p.time.tf_max];
    a.fixedValues=[p.time.t0_min;p.time.tf_min];
    a.ih=[];a.xh=[];a.check=[];a.fractions=[];
    if opt.inputHull && r==2
        a.ih=find((isfinite(u.ul)|isfinite(u.uu))&u.ul~=u.uu);
    end
    if opt.stateHull
        assert(scheme=="hermite",'hubocp:Hull','State hull requires Hermite collocation.');
        a.xh=find((isfinite(s.xl)|isfinite(s.xu))&s.xl~=s.xu);
    end
    if ~isempty(opt.pathSamples) && ~isempty(c.gl)
        a.check=find(a.gl<a.gu);
        a.fractions=setdiff(unique(opt.pathSamples(:).'),local.');
    end
    a.extraLo=[reshape(u.ul(a.ih),[],1);repmat(reshape(s.xl(a.xh),[],1),2,1); ...
        repmat(a.gl(a.check),numel(a.fractions),1)];
    a.extraHi=[reshape(u.uu(a.ih),[],1);repmat(reshape(s.xu(a.xh),[],1),2,1); ...
        repmat(a.gu(a.check),numel(a.fractions),1)];
    parts{j}=a;
end
assert(all(lo<=hi)&&all(lo<inf)&&all(hi>-inf),'hubocp:Bounds','Empty or invalid bound intersection.');
assert(all(isfinite(z)) && numel(z)==numel(lo),'hubocp:Guess','Invalid initial point.');
z(lo==hi)=lo(lo==hi);
layout=struct('parts',{parts},'mp',mp,'nt',nt,'np',np,'lb',lo,'ub',hi,'z0',z,'nv',numel(z));
end

function y=perPhase(x,i)
if iscell(x), y=x{i}; elseif isstring(x)&&~isscalar(x),y=x(i); else,y=x;end
end

function rejectRates(s,key)
for field=[string(key)+"rl",string(key)+"ru"]
    assert(~isfield(s,field)||~any(isfinite(s.(field)),'all'),'hubocp:Rate','Explicit rate bounds need a path-constraint adapter.');
end
end

function v=samples(g,key,tau,n)
if n==0,v=zeros(0,numel(tau));return;end
a=g.(key);
assert(size(a,2)==n && ~isempty(a),'hubocp:Guess','Wrong guess size for %s.',key);
if size(a,1)==1,v=repmat(a.',1,numel(tau));return;end
if isfield(g,'time') && ~isempty(g.time)
    t=g.time(:); t=(t-t(1))/(t(end)-t(1));
else
    t=linspace(0,1,size(a,1)).';
end
assert(numel(t)==size(a,1)&&all(diff(t)>0),'hubocp:Guess','Guess time must match state and input rows.');
v=interp1(t,a,tau(:),'linear','extrap').';
end

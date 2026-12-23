function [nlp,cache]=transcribe(problem,guess,user,cache)
%TRANSCRIBE Sparse physical ICLOCS model -> scaled NLP for mexIPOPT.
% No graph or derivative is cached across problems without its own identity.
if nargin<3,user=struct();end
started=tic;opt=hubocp.options(user);
hubocp.initialize(opt.ipopt.linear_solver);
L=hubocp.layout(problem,guess,opt);
% The optional cache is scoped to this model and explicit caller. Reuse
% local functions only. Mesh indices and all global row maps are rebuilt.
signature=rmfield(opt,{'mesh','intervals','warm'});
nphase=numel(L.parts);
if nargin<4 || isempty(cache)
    cache=struct('problem',problem,'options',signature,'graphs',{cell(1,2*nphase+1)});
else
    assert(isequaln(cache.problem,problem)&&isequaln(cache.options,signature), ...
        'hubocp:Cache','Model or transcription options changed. Discard the mesh cache.');
end
blocks=cell(1,2*nphase); endidx=(1:L.nt+L.np).';offset=0;
for k=1:numel(L.parts)
    a=L.parts{k};p=a.model;c=p.constraints;
    lower=[zeros(a.r*a.n,1);repmat(a.gl,a.r,1);a.extraLo];
    upper=[zeros(a.r*a.n,1);repmat(a.gu,a.r,1);a.extraHi];
    header=[a.times;a.params];
    vars=[repmat(header,1,a.K);a.elem];
    ab=[a.mesh(1:end-1);diff(a.mesh)];
    [b,cache.graphs{2*k-1}]=hubocp.makeBlock(@(v,m)hubocp.element(a,v,m),vars,ab,lower,upper,opt,"element",a,cache.graphs{2*k-1});
    a.defect=reshape(offset+(1:numel(b.cl)),b.rows,a.K);
    offset=offset+numel(b.cl);blocks{2*k-1}=b;
    tail=[a.W(:,1);a.W(:,end)];endidx=[endidx;tail]; %#ok<AGROW>
    lo=[a.gl;c.bl(:)];hi=[a.gu;c.bu(:)];
    if a.durationRow,lo(end+1,1)=opt.minDuration;hi(end+1,1)=inf;end
    [b,cache.graphs{2*k}]=hubocp.makeBlock(@(v,m)hubocp.endpoint(a,v),[header;tail],[0;1],lo,hi,opt,"endpoint",a,cache.graphs{2*k});
    a.boundary=offset+(1:numel(lo));offset=offset+numel(lo);
    blocks{2*k}=b;L.parts{k}=a;
end
L.links=[];
if ~isempty(L.mp)
    c=L.mp.constraints;
    lo=[c.bll.linear(:);c.bll.nonlinear(:)];
    hi=[c.blu.linear(:);c.blu.nonlinear(:)];
    if ~isempty(lo)
        [blocks{end+1},cache.graphs{end}]=hubocp.makeBlock(@(v,m)hubocp.link(L,v),endidx,[0;1],lo,hi,opt,"link",L,cache.graphs{end});
        L.links=offset+(1:numel(lo));
    end
end
setupTime=tic;
raw=hubocp.assemble(blocks,L.nv,L.z0,opt.checkModel,opt.assembly);
raw.times.assembly=toc(setupTime);
active=full(any(raw.js(:,L.lb~=L.ub),2));
assert(all(raw.cl<=raw.cu),'hubocp:Bounds','Invalid constraint bounds.');
if any(~active)
    [~,c0]=raw.values(L.z0);
    assert(all(isfinite(c0(~active)))&&all(c0(~active)>=raw.cl(~active)-1e-10 & c0(~active)<=raw.cu(~active)+1e-10), ...
        'hubocp:ConstantInfeasible','A constraint that depends only on fixed variables is infeasible.');
end
nlp=hubocp.scaled(L,raw,active,opt);
nlp.layout=L;nlp.raw=raw;nlp.opt=opt;nlp.active=active;
nlp.times=raw.times;nlp.times.transcribe=toc(started);
end

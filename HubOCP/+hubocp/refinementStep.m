function nodes=refinementStep(a,measure,locks,cfg)
%REFINEMENTSTEP Predict integer subdivisions from local residual order.
% Preserve the polynomial extrema that actually violated state bounds.
old=a.mesh; widths=diff(old);
eta=measure.error(:).'/cfg.defect; bad=measure.breach(:).'/cfg.violation;
merit=max(eta,bad);
if any(~isfinite(merit)),error('hubocp:Residual','Non-finite off-grid residual.');end
nodes=old;
if cfg.coarsen && numel(old)>4
    idx=find(merit(1:end-1)<.005 & merit(2:end)<.005)+1;
    idx=idx(~ismember(old(idx),locks));
    nodes(idx(mod(idx,2)==0))=[];
end
budget=cfg.maxIntervals-(numel(nodes)-1);
if budget<=0,return;end
if cfg.policy=="bisect"
    want=double(merit>1);priority=merit;
else
    switch a.scheme
        case "hermite", order=4;
        case "radau3", order=3;
        case "trapezoidal", order=3;
        otherwise, order=2;
    end
    priority=max(eta.^(1/order),bad.^(1/min(order,3)));
    want=max(0,min(cfg.maxSplit,ceil(cfg.safety*priority))-1);
    want(merit<=1)=0;
end
% Allocate a finite budget in descending order of residual per subdivision.
if sum(want)>budget
    [level,cellIndex]=find((1:max(want)).'<=want);
    density=reshape(priority(cellIndex),[],1)./level(:);
    [~,rank]=sort(density,'descend');
    want=accumarray(reshape(cellIndex(rank(1:budget)),[],1),1,[numel(want) 1]).';
end
picked=find(want>0 & widths>64*eps);
additional=cell(numel(picked),1);
for j=1:numel(picked)
    i=picked(j);count=want(i);
    fractions=(1:count)/(count+1);
    extremum=measure.peakFraction(i);
    if cfg.policy=="order" && measure.state(i)>cfg.violation && ...
            extremum>.01 && extremum<.99
        [~,near]=min(abs(fractions-extremum));
        fractions(near)=extremum;
    end
    additional{j}=old(i)+fractions.*widths(i);
end
nodes=unique([nodes additional{:} locks]);
end

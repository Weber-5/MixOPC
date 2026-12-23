function [p,g]=scenarios(n,count,connected)
%SCENARIOS Independent synthetic DAEs with one shared parameter vector, or
% physically connected phases with state continuity but independent y.
if nargin<3,connected=false;end
validateattributes(count,{'numeric'},{'scalar','integer','positive'});
if connected,times=linspace(0,2,count+1);else,times=[0 2];end
p.mp.time=struct('t_min',times,'t_max',times);g.mp.time=times;
for k=1:count
    [a,b]=hubocp.chain(n,1+.02*(k-1));
    if connected
        i=k;
        if k>1,a.states.x0=[];a.states.x0l=a.states.xl;a.states.x0u=a.states.xu;end
    else
        i=1;
    end
    a.time.t0_idx=i;a.time.tf_idx=i+1;
    a.time.t0_min=times(i);a.time.t0_max=times(i);
    a.time.tf_min=times(i+1);a.time.tf_max=times(i+1);
    b.t0=times(i);b.tf=times(i+1);
    p.phases{k}=a;g.phases{k}=b;
end
p.mp.parameters=a.parameters;g.mp.parameters=b.parameters;
p.mp.data=struct('connected',connected);
p.mp.constraints.bll=struct('linear',zeros(1,n*(count-1)*double(connected)),'nonlinear',[]);
p.mp.constraints.blu=p.mp.constraints.bll;
p.mp.linkfunctions=@link;
end
function [lin,nl]=link(x0,xf,~,~,~,~,~,d)
lin=[];nl=[];
if d.connected
    links=cell(1,numel(x0)-1);
    for k=1:numel(links),links{k}=xf{k}-x0{k+1};end
    lin=vertcat(links{:});
end
end

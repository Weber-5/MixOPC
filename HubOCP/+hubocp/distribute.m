function mesh=distribute(edges,mass,budget,locks)
%DISTRIBUTE Equidistribute positive monitor mass, exactly retaining locks.
% Independent allocation per locked span avoids almost coincident nodes.
locks=unique([0 locks(:).' 1]);
assert(numel(mass)+1==numel(edges)&&all(isfinite(mass)&mass>0),'hubocp:Monitor','Invalid monitor.');
assert(budget>=numel(locks)-1,'hubocp:MeshBudget','The mesh budget is smaller than the number of locked spans.');
cum=[0 cumsum(mass(:).')];marks=interp1(edges,cum,locks);
ideal=(budget-(numel(locks)-1))*diff(marks)/cum(end);
count=1+floor(ideal);[~,rank]=sort(ideal-floor(ideal),'descend');
extra=rank(1:budget-sum(count));count(extra)=count(extra)+1;
mesh=zeros(1,budget+1);pos=1;
for i=1:numel(count)
    targets=linspace(marks(i),marks(i+1),count(i)+1);
    seq=interp1(cum,edges,targets,'linear');seq([1,end])=locks(i:i+1);
    mesh(pos:pos+count(i))=seq;pos=pos+count(i);
end
assert(all(diff(mesh)>0),'hubocp:Mesh','Collapsed interval during equidistribution.');
end

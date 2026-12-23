function sol=unpack(L,z)
%UNPACK Decode physical variables without relying on upstream global caches.
sol.z=z; sol.times=z(1:L.nt);sol.parameters=z(L.nt+(1:L.np));sol.phaseSol=cell(size(L.parts));
for k=1:numel(L.parts)
    a=L.parts{k}; W=reshape(z(a.W),a.d,a.M); tt=z(a.times);
    r=struct('t0',tt(1),'tf',tt(2),'mesh',a.mesh,'tau',a.tau, ...
        'T',tt(1)+(tt(2)-tt(1))*a.tau(:),'X',W(1:a.n,:).','U',W(a.n+1:end,:).', ...
        'p',sol.parameters,'scheme',a.scheme);
    sol.phaseSol{k}=r;
end
if numel(L.parts)==1
    sol.T=r.T;sol.X=r.X;sol.U=r.U;sol.tf=r.tf;sol.t0=r.t0;
end
end

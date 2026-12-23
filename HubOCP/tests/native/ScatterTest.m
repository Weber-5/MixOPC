classdef ScatterTest < matlab.unittest.TestCase
    % Explicitly requested native suite. Run with a configured C MEX compiler.
    methods (Test)
        function cancellationAndZeroCrossing(tc)
            f=hubocp.scatterKernel();
            S=sparse([1 3 2],[1 1 3],1,4,5);
            plan=f(S,[0 1 3 2 0 1],[5 1 1 3 5 1]);
            [J,g]=f(S,plan,{[4;2;7],[],[0;-2;-2]});
            tc.verifyEqual(g,[0;0;0;0;2]);
            tc.verifyEqual(nnz(J),1);
            tc.verifyEqual(J,sparse(3,1,7,4,5));
            [next,gg]=f(S,plan,{[4;2;7],[3;-4;5]});
            tc.verifyEqual(next,sparse([1 3 2],[1 1 3],[7 7 3],4,5));
            tc.verifyEqual(gg,zeros(5,1));
            tc.verifyEqual(S,sparse([1 3 2],[1 1 3],1,4,5));
            tc.verifyEqual(J,sparse(3,1,7,4,5));
        end
        function rejectBadPlan(tc)
            f=hubocp.scatterKernel();S=speye(3);
            for candidate={@()f(S,[1 2],[1 3]),@()f(S,NaN,2),@()f(S,1.2,1), ...
                    @()f(S,[1 2],2),@()f(S,int32([2 0]),{[1 2]}), ...
                    @()f(S,int32(4),{1}),@()f(S,int32(1),{[]}), ...
                    @()f(S,int32(1),{[1 2]}),@()f(S,int32(1),{sparse(1)})}
                tc.verifyError(@()oneOutput(candidate{1}),'hubocp:Scatter');
            end
        end
        function emptyCoordinates(tc)
            f=hubocp.scatterKernel();S=sparse(0,2);
            plan=f(S,[],[]);[J,g]=f(S,plan,{[],[]});
            tc.verifyEqual(J,S);tc.verifyEqual(g,zeros(2,1));
        end
        function compareDerivativesAndWeights(tc)
            [chain,g1]=hubocp.chain(37);
            [phases,g2]=hubocp.scenarios(20,3,true);
            [hybrid,g3]=hubocp.hybridExample();
            for data={{chain,g1},{phases,g2},{hybrid,g3}}
                p=data{1}{1};guess=data{1}{2};
                settings=struct('mesh',[0 .15 .6 .8 1],'scale',"ruiz",'objectiveScale',.7);
                original=hubocp.transcribe(p,guess,settings);
                settings.assembly="csc";settings.cse=false;settings.threads=2;
                fast=hubocp.transcribe(p,guess,settings);
                tc.verifyEqual(fast.raw.js,original.raw.js);
                tc.verifyEqual(fast.raw.hs,original.raw.hs);
                a=original.funcs;b=fast.funcs;
                for alpha=[0 .35 1]
                    x=original.z0+alpha*.01*sin((1:numel(original.z0)).');
                    lam=cos((1:numel(original.cl)).'*alpha+.01);
                    tc.verifyLessThan(norm(a.gradient(x)-b.gradient(x),inf),1e-10);
                    tc.verifyLessThan(norm(a.jacobian(x)-b.jacobian(x),inf),1e-10);
                    tc.verifyLessThan(norm(a.hessian(x,alpha,lam)-b.hessian(x,alpha,lam),inf),1e-10);
                    tc.verifyLessThan(norm(a.hessian(x,2-alpha,-lam)-b.hessian(x,2-alpha,-lam),inf),1e-10);
                end
                dr=hubocp.derivativeCheck(fast,[],2);
                tc.verifyTrue(dr.Pass,evalc('disp(dr)'));
            end
        end
        function adaptAndReuse(tc)
            [p,g]=hubocp.chain(30);
            settings=struct('intervals',5,'assembly',"csc",'cse',false);
            [s,r,n]=hubocp.refine(p,g,settings,struct('defect',1e-5,'violation',1e-5,'dual',true));
            tc.verifyTrue(r.met);
            tc.verifyGreaterThan(height(r.history),1);
            tc.verifyEqual(n.times.graph,0);
            tc.verifyEqual(r.final.start,"primal-dual");
            q=hubocp.audit(n.layout,s,19);
            tc.verifyTrue(q.valid);
        end
    end
end
function oneOutput(f)
unused=f(); %#ok<NASGU>
end

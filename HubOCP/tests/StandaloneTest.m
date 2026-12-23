classdef StandaloneTest < matlab.unittest.TestCase
    % Tests operate on physical ICLOCS callbacks and the public NLP interface.
    properties (TestParameter)
        method = {'hermite','trapezoidal','backward-euler','radau3'}
        scaling = {'none','bounds','ruiz'}
    end

    methods (TestClassSetup)
        function initialize(tc)
            original=path;
            tc.addTeardown(@()path(original));
            root=fileparts(fileparts(mfilename('fullpath')));
            addpath(root,'-begin');
            env=hubocp.initialize();
            tc.assertEqual(env.linearSolver,'ma57');
        end
    end

    methods (Test)
        function benchmarkContract(tc)
            [p,g,opt,b]=hubocp.benchmarkCase();
            tc.verifyEqual(b.nx,96000);
            tc.verifyEqual(b.ny,9600);
            tc.verifyEqual([numel(p.states.xl) numel(p.inputs.ul)],[96000 9600]);
            tc.verifyEqual(p.constraints.ng_eq,9600);
            tc.verifyEqual(g.parameters,[.25 .55]);
            tc.verifyEqual([opt.intervals,b.adaptiveStart],[30 6]);
            tc.verifyTrue(b.control.pilot);
            tc.verifyEqual(b.control.probes,120);
            cfg=hubocp.options(opt);
            tc.verifyTrue(cfg.separateParameters);
            tc.verifyEqual(cfg.scheme,"hermite");tc.verifyEqual(cfg.hessian,"exact");
            tc.verifyEqual(cfg.ipopt.linear_solver,'ma57');
            tc.verifyLessThanOrEqual(cfg.ipopt.dual_inf_tol,1e-12);
            tc.verifyEmpty(cfg.warm);
        end

        function simulatedGridIsNotAWarmStart(tc)
            [p,g]=hubocp.chain(40);
            project=@(x,par,t,d)(x+.025*x.^2)*d.avg;
            start=struct('intervals',6,'graph','mx','cse',false);
            cfg=struct('pilotInputs',project,'defect',1e-5,'violation',1e-5,'samples',19, ...
                'maxIntervals',50,'dual',true,'locks',.5);
            [~,r,q]=hubocp.refine(p,g,start,cfg);
            tc.verifyTrue(r.met);
            tc.verifyTrue(r.pilot{1}.used);
            tc.verifyGreaterThan(r.pilot{1}.predicted,6);
            tc.verifyTrue(any(q.layout.parts{1}.mesh==.5));
            tc.verifyEqual(q.layout.z0(3:4),g.parameters.');
            tc.verifyEqual(q.layout.z0(q.layout.parts{1}.W(1,end)),g.states(end,1));
            cfg.pilotInputs=@(x,par,t,d)zeros(1,size(d.avg,2));
            tc.verifyError(@()hubocp.refine(p,g,start,cfg),'hubocp:Pilot');
            [p,g]=hubocp.hybridExample();
            tc.verifyError(@()hubocp.refine(p,g,start,cfg),'hubocp:Pilot');
        end

        function adaptiveBenchmarkSavesVerifiedRun(tc)
            tc.assumeTrue(ispc,'The monitored benchmark uses Windows process counters.');
            original=path;tc.addTeardown(@()path(original));
            addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'benchmarks'));
            tmp=tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            directory=tmp.Folder;
            writelines("go",fullfile(directory,'go.flag'));
            job=struct('replay',true,'verifyKKT',true,'control',struct('pilot',true,'probes',120));
            capacity_hub_case(directory,37,6,true,job);
            result=jsondecode(fileread(fullfile(directory,'result.json')));
            tc.verifyTrue(result.passed && result.pilot.used && result.replayPassed);
            tc.verifyGreaterThan(result.pilot_s,0);
            tc.verifyTrue(isfile(fullfile(directory,'solution.mat')));
            tc.verifyTrue(isfile(fullfile(directory,'rounds.csv')));
        end

        function timeAndResetDerivatives(tc,method)
            [p,g]=hubocp.hybridExample();
            o=struct('scheme',method,'intervals',[4 3 5]);
            n=hubocp.transcribe(p,g,o);
            d=hubocp.derivativeCheck(n);
            tc.verifyTrue(d.Pass,evalc('disp(d)'));
        end

        function exactSparseSupport(tc)
            [p,g]=hubocp.chain(20);
            n=hubocp.transcribe(p,g,struct('intervals',8));
            s=hubocp.derivativeCheck(n,[],3);
            tc.verifyTrue(s.Pass,evalc('disp(s)'));
            tc.verifyLessThan(nnz(n.raw.js),.14*numel(n.raw.js));
            tc.verifyEqual(nnz(triu(n.raw.hs,1)),0);
        end

        function matrixGraph(tc)
            [p,g]=hubocp.chain(55);
            [ph,gh]=hubocp.hybridExample();
            [ps,gs]=hubocp.scenarios(25,2,false);
            for pair={{p,g},{ph,gh},{ps,gs}}
                prob=pair{1}{1}; guess=pair{1}{2};
                opts=struct('intervals',7,'cse',false);
                [base,cache]=hubocp.transcribe(prob,guess,opts);
                opts.graph="mx";
                tc.verifyError(@()hubocp.transcribe(prob,guess,opts,cache),'hubocp:Cache');
                fast=hubocp.transcribe(prob,guess,opts);
                x=base.z0;lambda=sin((1:numel(base.cl)).');
                a=base.funcs;b=fast.funcs;
                tc.verifyLessThan(norm(a.constraints(x)-b.constraints(x),inf),1e-10);
                tc.verifyLessThan(norm(a.gradient(x)-b.gradient(x),inf),1e-10);
                tc.verifyLessThan(norm(a.jacobian(x)-b.jacobian(x),inf),1e-10);
                tc.verifyLessThan(norm(a.hessian(x,.3,lambda)-b.hessian(x,.3,lambda),inf),1e-10);
                dr=hubocp.derivativeCheck(fast,[],2);
                tc.verifyTrue(dr.Pass,evalc('disp(dr)'));
                opts.separateParameters=true;
                split=hubocp.transcribe(prob,guess,opts);
                tc.verifyEqual(split.raw.js,fast.raw.js);
                tc.verifyEqual(split.raw.hs,fast.raw.hs);
                tc.verifyLessThan(norm(split.funcs.jacobian(x)-b.jacobian(x),inf),1e-10);
                tc.verifyLessThan(norm(split.funcs.hessian(x,.3,lambda)-b.hessian(x,.3,lambda),inf),1e-10);
                dr=hubocp.derivativeCheck(split,[],2);
                tc.verifyTrue(dr.Pass,evalc('disp(dr)'));
            end
        end

        function scalingAndMultipliers(tc,scaling)
            [p,g]=hubocp.hybridExample();
            o=struct('intervals',12,'scale',scaling,'objectiveScale',.41,'rankCheck',true);
            [s,r,n]=solve_hub_ocp(p,g,o);
            d=hubocp.derivativeCheck(n,[],2);
            check=hubocp.replayHybrid(s);
            [grad,J]=n.raw.derivatives(s.z);
            m=s.multipliers;dual=grad+J.'*m.lambda-m.zl+m.zu;
            tc.verifyTrue(r.success);
            tc.verifyTrue(d.Pass,evalc('disp(d)'));
            tc.verifyTrue(check.sequence);
            tc.verifyLessThan(check.timeError,1e-7);
            tc.verifyLessThan(check.stateError,2e-6);
            tc.verifyLessThan(norm(dual(n.lb<n.ub),inf),2e-6);
            kkt=hubocp.optimality(n,s);
            tc.verifyTrue(kkt.finite);
            tc.verifyLessThan(kkt.maximum,2e-6);
            bad=s;bad.multipliers.zu(1)=-1;
            tc.verifyGreaterThan(hubocp.optimality(n,bad).dualFeasibility,.5);
            tc.verifyEqual(n.rank.structural,n.rank.rows);
        end

        function nonuniformWarmStart(tc)
            [p,g]=hubocp.chain(10);
            [s,r,n]=solve_hub_ocp(p,g,struct('intervals',18));
            m=hubocp.transcribe(p,g,struct('mesh',linspace(0,1,33).^1.1));
            start=hubocp.transfer(n.layout,s,m.layout,true);
            [ss,rr]=hubocp.solve(m,start);[cold,rc]=hubocp.solve(m);
            tc.verifyTrue(r.success&&rr.success&&rc.success);
            tc.verifyEqual(rr.start,"primal-dual");
            tc.verifyEqual(ss.cost.J,cold.cost.J,'AbsTol',1e-7);
            tc.verifyLessThan(norm(ss.z-cold.z,inf),1e-4);
        end

        function limitedMemoryAndFD(tc)
            [p,g]=hubocp.chain(10);
            o=struct('intervals',6,'hessian',"limited-memory",'derivative',"fd");
            n=hubocp.transcribe(p,g,o);
            d=hubocp.derivativeCheck(n,[],2);
            tc.verifyTrue(d.Pass);
            tc.verifyFalse(isfield(n.funcs,'hessian'));
            tc.verifyEqual(nnz(n.raw.hs),0);
        end

        function multiScenarioSeparation(tc)
            [p,g]=hubocp.scenarios(10,3,false);
            [s,r,n]=solve_hub_ocp(p,g,struct('intervals',6));
            first=n.layout.parts{1};third=n.layout.parts{3};
            tc.verifyTrue(r.success);
            tc.verifyEqual(numel(s.parameters),2);
            tc.verifyEqual(nnz(n.raw.js(first.defect(:),third.W(:))),0);
            tc.verifyGreaterThan(nnz(n.raw.js(first.defect(:),first.params)),0);
            tc.verifyTrue(all(isfinite(s.z)));
        end

        function continuation(tc)
            model=@(a)hubocp.hybridExample(.1+.2*a);
            [s,T,done]=hubocp.continuation(model,struct('intervals',5),.5);
            tc.verifyTrue(done);
            tc.verifyTrue(all(T.Accepted));
            tc.verifyEqual(s.times(3)-s.times(2),.3,'AbsTol',1e-7);
        end

        function rejectWrongWarmStart(tc)
            [p,g]=hubocp.chain(10);
            n=hubocp.transcribe(p,g,struct('intervals',6));
            tc.verifyError(@()hubocp.solve(n,ones(4,1)),'hubocp:Warm');
        end

        function rejectUnknownOptions(tc)
            tc.verifyError(@()hubocp.options(struct('bogus',0)),'hubocp:UnknownOption');
            tc.verifyError(@()hubocp.options(struct('derivative','fd')),'hubocp:Derivative');
            tc.verifyError(@()hubocp.options(struct('assembly','invalid')),'hubocp:Assembly');
            tc.verifyError(@()hubocp.options(struct('separateParameters',true)),'hubocp:GraphType');
            tc.verifyError(@()hubocp.options(struct('ipopt',struct('linear_solver','invalid'))),'hubocp:LinearSolver');
        end

        function checkedAcceptance(tc)
            [p,g]=hubocp.chain(75);
            opt=hubocp.interiorOptions();opt.intervals=30;
            n=hubocp.transcribe(p,g,opt);
            retry=struct('mu_strategy','adaptive','bound_mult_init_val',1,'constr_mult_init_max',1000);
            [s,r]=hubocp.solveChecked(n,retry);
            tc.verifyTrue(r.success);
            tc.verifyTrue(r.kkt.finite);
            tc.verifyLessThan(r.kkt.maximum,1e-6);
            tc.verifyTrue(all(isfinite(s.z)));
            tc.verifyError(@()hubocp.solveChecked(n,struct('tol',1)),'hubocp:Retry');
            opt.intervals=3;
            n=hubocp.transcribe(p,g,opt);
            [~,bad]=hubocp.solveChecked(n,retry);
            tc.verifyFalse(bad.success);
            tc.verifyTrue(bad.solverSuccess);
            tc.verifyEqual(numel(bad.history),1);
        end

        function checkedRetry(tc)
            [p,g]=hubocp.chain(100);
            opt=hubocp.interiorOptions();opt.intervals=30;
            opt.ipopt.mu_init=1e-8;
            n=hubocp.transcribe(p,g,opt);
            [~,r]=hubocp.solveChecked(n,struct('mu_init',1e-11),dual=1e-10);
            tc.verifyTrue(r.success);
            tc.verifyEqual([r.history.accepted],[false true]);
            tc.verifyLessThanOrEqual(r.totalIterations,n.opt.ipopt.max_iter);
            n.funcs.iterfunc=@(~,~,~)false;
            [~,stop]=hubocp.solveChecked(n,struct('mu_init',1e-11));
            tc.verifyFalse(stop.success);
            tc.verifyEqual(stop.status,5);
            tc.verifyEqual(numel(stop.history),1);
        end

        function objectiveOnlyScaling(tc)
            [p,g]=hubocp.chain(30);
            a=hubocp.transcribe(p,g,struct('intervals',8));
            b=hubocp.transcribe(p,g,struct('intervals',8,'objectiveScale',1e4));
            q=a.z0;lam=cos((1:numel(a.cl)).');
            tc.verifyEqual(a.funcs.constraints(q),b.funcs.constraints(q));
            tc.verifyEqual(a.funcs.jacobian(q),b.funcs.jacobian(q));
            tc.verifyEqual(a.funcs.objective(q)*1e4,b.funcs.objective(q));
            tc.verifyEqual(a.funcs.gradient(q)*1e4,b.funcs.gradient(q));
            tc.verifyEqual(a.funcs.hessian(q,1e4,lam),b.funcs.hessian(q,1,lam));
        end

        function independentDesignSensitivity(tc)
            original=path;tc.addTeardown(@()path(original));
            addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'benchmarks'));
            p=[.32;.49];h=1e-5;
            [grad,value,margin]=chain_design_gradient(37,p,80);
            tc.verifyGreaterThan(margin,0);
            tc.verifyGreaterThan(value,0);
            for k=1:2
                d=zeros(2,1);d(k)=h;
                [~,a]=chain_design_gradient(37,p+d,80);
                [~,b]=chain_design_gradient(37,p-d,80);
                tc.verifyEqual(grad(k),(a-b)/(2*h),'AbsTol',1e-9);
            end
        end

        function independentReplayRejectsBadNode(tc)
            original=path;tc.addTeardown(@()path(original));
            addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'benchmarks'));
            folder=tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            [p,g]=hubocp.chain(37);[s,r,q]=solve_hub_ocp(p,g,struct('intervals',30));
            a=hubocp.audit(q.layout,s,19);
            status=struct('nx',37,'ny',4,'K',30,'objective',r.cost,'passed',r.success, ...
                'status',r.status,'dual',r.ipopt.dual,'complementarity',r.ipopt.complementarity, ...
                'localError',a.localError,'offGrid',a.offGrid);
            z=s.z;mesh=q.layout.parts{1}.mesh; %#ok<NASGU>
            file=fullfile(folder.Folder,'solution.mat');
            save(file,'status','z','mesh');
            good=verify_hub_chain(folder.Folder);
            tc.verifyTrue(good.passed,evalc('disp(good)'));
            z(46)=z(46)+.1;
            save(file,'status','z','mesh');
            bad=verify_hub_chain(folder.Folder);
            tc.verifyFalse(bad.passed);
            tc.verifyGreaterThan(bad.nodeGap,.09);
        end

        function unsupportedTimer(tc)
            log=sprintf(['This is Ipopt version 3.14.20, running with linear solver MUMPS 5.9.1.\n' ...
                'StdAugSystemSolverMultiSolve...: 2.345 (sys: 0.0 wall: 2.345)\n' ...
                'LinearSystemFactorization...: 0.000 (sys: 0.0 wall: 0.000)\n']);
            stats=hubocp.statistics(log);
            tc.verifyTrue(isnan(stats.factor));
            tc.verifyEqual(stats.augmentedSolve,2.345,'AbsTol',1e-12);
        end

        function pulseMeetsIndependentBounds(tc)
            [p,g]=hubocp.pulseExample(10,.7317,.026);
            o=struct('intervals',14,'ipopt',struct('tol',1e-9,'ma57_pivtol',1e-6));
            cfg=struct('probes',2048,'defect',8e-6,'violation',8e-6,'samples',19);
            [s,r]=hubocp.refine(p,g,o,cfg);
            c=hubocp.pulseCheck(p,s);
            tc.verifyTrue(r.met);
            tc.verifyLessThan(max([c.ParameterError c.StateBound c.AlgebraicBound]),1e-4);
            tc.verifyLessThan(c.MinimumError,5e-5);
            tc.verifyLessThan(c.PeakTimeError,2.5e-4);
        end

        function cacheDoesNotCrossModels(tc)
            [p,g]=hubocp.hybridExample(.23);
            [~,cache]=hubocp.transcribe(p,g,struct('intervals',4));
            [other,guess]=hubocp.hybridExample(.25);
            tc.verifyError(@()hubocp.transcribe(other,guess,struct('intervals',4),cache),'hubocp:Cache');
        end

        function mappedVsFresh(tc)
            [p,g]=hubocp.scenarios(10,2,false);
            [~,cache]=hubocp.transcribe(p,g,struct('intervals',4));
            new=struct('mesh',[0 .125 .16 .46 .91 1]);
            m=hubocp.transcribe(p,g,new,cache);ref=hubocp.transcribe(p,g,new);
            lam=cos((1:numel(m.cl))');
            tc.verifyEqual(m.times.graph,0,'AbsTol',1e-12);
            tc.verifyEqual(m.funcs.jacobian(m.z0),ref.funcs.jacobian(m.z0),'AbsTol',1e-12);
            tc.verifyEqual(m.funcs.hessian(m.z0,1,lam),ref.funcs.hessian(m.z0,1,lam),'AbsTol',1e-12);
        end

        function exactInternalExtrema(tc)
            [v,~,t,~]=hubocp.extrema(.09,.49,-.6,1.4,1,"hermite");
            tc.verifyEqual(t,.3,'AbsTol',1e-12);
            tc.verifyEqual(v,0,'AbsTol',1e-12);
        end

        function overBudgetLocks(tc)
            [p,g]=hubocp.chain(10);
            tc.verifyError(@()hubocp.refine(p,g,struct('intervals',2), ...
                struct('maxIntervals',2,'locks',[.1 .2 .3])), 'hubocp:MeshBudget');
        end

        function handWrittenLocalBlocks(tc)
            [p,g]=scalarOCP();
            manual=struct('intervals',10,'scheme',"trapezoidal",'derivative',"analytic",'provider',@scalarProvider);
            [s,r,n]=solve_hub_ocp(p,g,manual);
            check=hubocp.derivativeCheck(n);
            tc.verifyTrue(r.success&&check.Pass);
            tc.verifyEqual(s.cost.J,.5,'AbsTol',1e-8);
            tc.verifyEqual(s.U,ones(size(s.U)),'AbsTol',1e-6);
        end

        function consistentDAEGuess(tc)
            [p,g]=hubocp.chain(10);
            [candidate,a]=hubocp.simulateGuess(p,g,linspace(0,1,17),1);
            tc.verifyLessThan(a.algebraicGap,1e-7);
            tc.verifySize(candidate.states,[17 10]);
        end

        function mixedSchemes(tc)
            [p,g]=hubocp.hybridExample();
            options=struct('intervals',[8 12 8]);
            options.scheme={"hermite","radau3","trapezoidal"};
            [~,r,n]=solve_hub_ocp(p,g,options);
            d=hubocp.derivativeCheck(n,[],2);
            tc.verifyTrue(r.success&&d.Pass);
        end

        function regularizedComplementarity(tc)
            mu=.01;x=1;y=mu^2/x;
            v=hubocp.smooth('fb',x,y,[],mu);
            c=hubocp.smooth('clip',[-4 0 3],-1,1,1e-5);
            tc.verifyEqual(v,0,'AbsTol',1e-13);
            tc.verifyEqual(c,[-1 0 1],'AbsTol',1e-9);
        end
    end
end

function [p,g]=scalarOCP()
p.time=struct('t0_min',0,'t0_max',0,'tf_min',1,'tf_max',1);
p.parameters=struct('pl',[],'pu',[]);
p.states=struct('xl',-2,'xu',2,'x0',0,'x0l',0,'x0u',0,'xfl',1,'xfu',1);
p.inputs=struct('ul',-3,'uu',3,'N',0,'u0l',-3,'u0u',3);
p.constraints=struct('ng_eq',0,'gl',[],'gu',[],'bl',[],'bu',[]);
p.data=struct('outputCount',1,'InternalDynamics',@(~,u,~,~,~)u);
p.functions_unscaled={@(~,~,u,~,~,~,~)u.^2/2,@(varargin)0};
g=struct('time',[0;1],'t0',0,'tf',1,'parameters',[],'states',[0;1],'inputs',[.85;1.15]);
end

function f=scalarProvider(kind,~)
if kind=="endpoint"
    f=struct('Jpattern',sparse(1,6),'Hpattern',sparse(6,6),'jac',@(~,~)sparse(1,6), ...
        'hess',@(~,~,~)sparse(6,6));
else
    % v = [t0,tf,x0,u0,xf,uf] and both times have fixed bounds.
    f.jac=@(v,a)[0 0 0 a(2)*v(4)/2 0 a(2)*v(6)/2;0 0 -1 -a(2)/2 1 -a(2)/2];
    f.hess=@(~,a,m)diag([0 0 0 a(2)*m(1)/2 0 a(2)*m(1)/2]);
    f.Jpattern=spones(sparse(f.jac(ones(6,1),[0;1])));
    f.Hpattern=sparse(diag([0 0 0 1 0 1]));
end
end

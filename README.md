# MixOPC

[HubOCP](HubOCP) is a standalone MATLAB implementation of sparse direct collocation for optimal control and index-1 differential-algebraic systems. Its numerical backend is Ipopt. The [MixOPC C++ project specification](https://github.com/Weber-5/MixOPC/issues/1) has a separate scope and acceptance criteria.

## Run HubOCP

Use MATLAB with the CasADi MATLAB distribution and a compatible mexIPOPT installation. Both dependencies are external. Set `CASADI_MATLAB` to the directory containing `+casadi` and `casadiMEX`. Set `IPOPT_MATLAB` to the mexIPOPT toolbox root, or put the functions on the MATLAB path. For MA57, MA86 or MA97, provide an authorized HSL installation supported by the loaded Ipopt build. With a dynamically loaded HSL library, `HUB_HSL_DLL` can specify its location.

From the checkout root in a fresh MATLAB session, run

```matlab
cd HubOCP
[problem, guess] = hubocp.chain(100);
options = struct('intervals', 30, 'ipopt', struct('linear_solver', 'ma57'));
[sol, report, nlp] = solve_hub_ocp(problem, guess, options);
check = hubocp.audit(nlp.layout, sol, 19);
assert(report.success && check.valid)
disp([sol.cost.J, check.nodes, check.offGrid, check.localError])
```

The default solver is MA57. To use MUMPS, set `options.ipopt.linear_solver = 'mumps'` before solving. The selected backend must pass a probe. Changing the Ipopt binary requires a new MATLAB process. To run the default MA57 regression suite, use `assertSuccess(runtests('tests'))` inside `HubOCP`.

## Numerical scope

- The input follows a subset of the ICLOCS problem and guess conventions. The synthetic examples run independently of ICLOCS, ADiGator and industry models. See [chain.m](HubOCP/+hubocp/chain.m) and [hybridExample.m](HubOCP/+hubocp/hybridExample.m).
- The default is Hermite–Simpson with explicit midpoints, sparse CasADi derivatives and the exact Lagrangian Hessian. The implementation also includes trapezoidal, backward Euler and two-stage Radau IIA formulas.
- `report.success` covers the NLP exit and node feasibility. Check intersample violations and local dynamical error separately. `hubocp.refine` supports residual-based subdivision and warm starts. For prescribed mode changes, separate the smooth phases and define the reset constraints.
- The 32,000-state chain is a synthetic benchmark with 3,200 algebraic variables. It does not validate the physics or protection logic of a power system.

## Reproduce a single CPU run

On Windows with PowerShell 7.4 or newer, the launcher uses a fresh process and resets the MATLAB path inside that process. Supply the two dependency paths above as environment variables. From the repository root, run

```powershell
./HubOCP/benchmarks/measure_hub_capacity.ps1 -States 32000 -Intervals 30 -Output fixed32k
```

Use a fresh output name for each run. `-Adaptive -Intervals 6` starts residual-driven refinement. `-Options @{ipopt=@{linear_solver='ma97'}} -OmpThreads 4` requests an HSL parallel configuration. `-VTuneExe` accepts the full path to the VTune CLI for user-mode Hotspots sampling. Report unprofiled wall times separately from sampled CPU time. The default output directory is ignored by Git.

## Acknowledgments

HubOCP uses problem conventions from [ICLOCS](https://github.com/ImperialCollegeLondon/ICLOCS) and retains its [MIT notice](HubOCP/ICLOCS-LICENSE.txt). Install [CasADi](https://web.casadi.org/), [Ipopt](https://coin-or.github.io/Ipopt/) and your linear solver separately. No third-party binaries or application data are distributed here.

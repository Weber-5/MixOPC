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

## Checked solves

`hubocp.interiorOptions` is an opt-in cold start for smooth problems whose solutions are predominantly interior. Its small initial barrier and AMD ordering were chosen for a synthetic sparse chain. Check the intended problem before applying this choice to active current limits, protection events or ill-conditioned systems.

```matlab
[problem, guess] = hubocp.chain(100);
opt = hubocp.interiorOptions('ma57','matlab');
opt.intervals = 30;
nlp = hubocp.transcribe(problem,guess,opt);
backup = struct('mu_strategy','adaptive','constr_mult_init_max',1000, ...
    'bound_mult_init_val',1,'ma57_pivot_order',5,'ma57_pre_alloc',1.05);
[sol, report] = hubocp.solveChecked(nlp,backup);
assert(report.success)
disp(report.kkt)
```

The optional backup permits one cold retry with the same linear solver and budgeted iteration count. Cancellation, invalid input and off-grid error requiring refinement are not retried. `report.history` contains each attempt. A KKT check re-evaluates the original unscaled NLP derivatives. It does not substitute for continuous-time validation.

For large problems, set `opt.assembly = "csc"` to build the optional fixed-pattern scatter kernel with the configured MATLAB C MEX compiler. Run `assertSuccess(runtests('tests','IncludeSubfolders',true))` to include the native tests. Use `opt.cse = false` to skip CasADi common subexpression elimination and `opt.threads` to control mapped evaluation. The standard configuration uses MATLAB assembly, SX graphs, common subexpression elimination and one evaluation thread. With `opt.graph = "mx"`, model functions must preserve CasADi MX expressions.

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

- `-VerifyKKT` adds a separately timed physical-coordinate check after the normal audit. `-Replay` adds an offline trajectory check. `-Reference` takes the directory of a previous solution, implies replay, and rejects a mismatched result. The reference is loaded only after the new solution is saved. Pass `-MaxSeconds` for a monitored run limit and `-ReserveGiB` for the host memory reserve.
- `HUB_IPOPT_VERSION` pins the expected version and rejects mismatches. `HUB_RUNTIME_BIN` can point to a Windows runtime directory. `HUB_LINALG_DIR` is optional and accepts a trusted, compatible LP64 pair named `libblas.dll` and `liblapack.dll` in an absolute directory. Use a fresh MATLAB process. Verify ABI compatibility before selecting a pair. No global library or path changes are required.
- Inside `HubOCP`, use `addpath('benchmarks')` and `check = verify_hub_chain(runFolder,referenceFolder)` to replay each solution. The two directories must contain `solution.mat`. The optional reference is used only for post-solve checks. See [the measurement protocol](https://github.com/Weber-5/MixOPC/issues/32) and [baseline hotspot data](HubOCP/benchmarks/vtune-baseline.csv).

## Reproduce the MA57 interior configuration

The following command uses a 30-interval cold start, MX expressions, the compiled scatter kernel, AMD ordering and one thread per evaluation layer. It assumes the tested 64-bit Windows MSYS2 Ipopt 3.14.20 build with HSL, the pinned CasADi 3.7.2 OpenBLAS build and a configured MATLAB C compiler.

```powershell
./HubOCP/benchmarks/measure_hub_capacity.ps1 -States 32000 -Intervals 30 -Output mx32k -Interior -CasadiOpenBlas -VerifyKKT -Reference ./HubOCP/benchmarks/results/fixed32k/n32000_k30
```

`-Interior` selects `hubocp.interiorOptions('ma57','csc','mx')` with a 20-iteration test budget. Explicit `-Options` settings take precedence, subject to the benchmark accuracy requirements. The optional `-CasadiOpenBlas` flag verifies a known SHA-256 digest and stages a private LP64 library pair in MATLAB's preferences directory for the child process. Omit it for the installed BLAS. Independent thread controls are `-BlasThreads`, `-OmpThreads` and `-Options @{threads=4}`.

From MATLAB inside `HubOCP`, check the two runs with

```matlab
addpath('benchmarks')
root = fullfile('benchmarks','results');
ref = fullfile(root,'fixed32k','n32000_k30');
runDir = fullfile(root,'mx32k','n32000_k30');
comparison = verify_hub_chain(runDir,ref);
assert(comparison.passed)
data = load(fullfile(runDir,'solution.mat'),'status');
gradient = chain_design_gradient(32000,data.status.parameters);
```

The [32k measurements](HubOCP/benchmarks/results-32k.csv) use `time_s` for model construction through the final trajectory audit. This includes refinement, if used. MATLAB startup, backend probes, saving the solution, the extra KKT check and offline replay are excluded. `extra_kkt_s` records the extra check. `last_*` columns cover the final Ipopt pass. Stage timers can overlap. Blank cells indicate an unmeasured or inapplicable value. Rows marked `vtune=1` are instrumented. A successful Ipopt exit can still fail when the design or trajectory differs from the reference. See [the verifier](HubOCP/benchmarks/verify_hub_chain.m) for the thresholds.

The run IDs identify individual experiments, not population statistics. `ivp_grad_inf` is an extra diagnostic for selected runs. It measures the infinity norm of the two design derivatives of the continuous objective using forward sensitivities and a 300-step RK4 integration. It is meaningful for this smooth benchmark with inactive box bounds. See [the linear-solver experiments](https://github.com/Weber-5/MixOPC/issues/36).

## Acknowledgments

HubOCP uses problem conventions from [ICLOCS](https://github.com/ImperialCollegeLondon/ICLOCS) and retains its [MIT notice](HubOCP/ICLOCS-LICENSE.txt). Install [CasADi](https://web.casadi.org/), [Ipopt](https://coin-or.github.io/Ipopt/) and your linear solver separately. No third-party binaries or application data are distributed here.

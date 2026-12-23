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
- The current [performance case](HubOCP/%2Bhubocp/benchmark.json) is a synthetic index-1 DAE with **96,000 differential states, 9,600 algebraic variables and two shared design parameters**. It does not validate the physics or protection logic of a power system. The small examples and unit tests remain inexpensive.

## Reproduce the 96k benchmark

The benchmark uses MATLAB R2025b on Windows, PowerShell 7.4 or newer, the MSYS2 Ipopt 3.14.20 build with MA57, a configured MATLAB C MEX compiler and the tested CasADi 3.7.2 distribution. Set `CASADI_MATLAB` and `IPOPT_MATLAB` as described above. The launcher resets the MATLAB search path inside the child process. Run from the checkout root with fresh output names.

```powershell
$bench = './HubOCP/benchmarks/measure_hub_capacity.ps1'
& $bench -Output balanced96
& $bench -Output adaptive_final96 -Adaptive -Reference ./HubOCP/benchmarks/results/balanced96/n96000_k30
```

Omitting `-States` selects the versioned benchmark. Fixed runs use 30 Hermite–Simpson intervals, 61 nodes, 6,345,602 free variables and 6,345,600 equality constraints. The initial design is (0.25, 0.55). A fixed-grid reference is used only after the candidate is saved. `-Adaptive` starts with a six-interval error estimate. It uses a 120-step RK4 pilot at the original guess to select the first optimization grid. The pilot never supplies a warm start or eliminates algebraic variables from the NLP. Only apply this predictor to a smooth initial-value problem with a consistent input policy.

- The baseline enables physical-coordinate KKT checks and independent trajectory replay. Its options are explicit in [benchmark.json](HubOCP/%2Bhubocp/benchmark.json). In MATLAB, `[p,g,opt,cfg] = hubocp.benchmarkCase()` builds the case without starting the solver.
- An explicit `-States N` selects the general runner, preserving custom sizes and the standard numerical defaults. `-Interior`, `-VerifyKKT`, `-Replay` and `-CasadiOpenBlas` are separate opt-ins on that path. Use `-InitialDesign` to change the two initial parameters. Use `-Options` for numerical settings and `-Control` for refinement settings.
- The benchmark pins an OpenBLAS build by SHA-256. It stages a private LP64 pair from the local CasADi distribution in MATLAB's preferences directory. Use `-CasadiOpenBlas:$false` for the installed BLAS. The independent thread controls are `-BlasThreads`, `-OmpThreads` and `-Options @{threads=4}`. `HUB_IPOPT_VERSION` checks the expected Ipopt version. `HUB_RUNTIME_BIN` and `HUB_LINALG_DIR` can point to compatible Windows runtime and BLAS/LAPACK directories. Use a new process when changing libraries.
- The launcher reserves 16 GiB of available memory and commit headroom in addition to the working set. Use `-ReserveGiB` and `-MaxSeconds` to control monitored limits. A fixed 96k run used about 28 GiB of working set on the test host. The full memory commitment can be higher.
- For CPU sampling pass `-VTuneExe` with the path to the VTune CLI. For solver-only profiling use `-VerifyKKT:$false -Replay:$false` and verify the saved solution separately. The launcher starts the 64-bit target paused and resumes sampling after initialization. Do not use instrumented wall time as the speed measurement.

## Validation and measurements

Run the offline checks from MATLAB inside `HubOCP`.

```matlab
addpath('benchmarks')
root = fullfile('benchmarks','results');
ref = fullfile(root,'balanced96','n96000_k30');
runDir = fullfile(root,'adaptive_final96','n96000_k6');
[runs,pair] = compare_hub_runs(ref,runDir);
disp(pair)
data = load(fullfile(runDir,'solution.mat'),'status');
gradient = chain_design_gradient(data.status.nx,data.status.parameters);
```

[96k measurements](HubOCP/benchmarks/results-96k.csv) · [Initial VTune samples](HubOCP/benchmarks/vtune-96k.csv) · [Final VTune samples](HubOCP/benchmarks/vtune-96k-final.csv) · [96k acceptance criteria](https://github.com/Weber-5/MixOPC/issues/40) · [Archived 32k measurements](HubOCP/benchmarks/results-32k.csv)

One measured pair on a 24-core Windows host with RAM of 128 GiB is shown below. Both solves used identical backend settings, the original initial guess and three Ipopt iterations.

| 96k case | Intervals | Free variables | Time including trajectory audit | Extra KKT check | Extra RK4 replay | Peak working set |
|---|---:|---:|---:|---:|---:|---:|
| Fixed reference (`balanced96`) | 30 | 6,345,602 | 127.43 s | 6.57 s | 3.98 s | 27.33 GiB |
| Adaptive (`adaptive_final96`) | 19 | 4,022,402 | 84.27 s | 4.11 s | 3.95 s | 18.05 GiB |

The maximum absolute parameter difference was 1.04e-6 and the objective difference was 7.30e-9. Adaptive mesh selection took 1.49 s and is included in the measured time. The six-interval pilot did not run an NLP. The earlier `fixed96` row in the data file is the initial reference before separating shared parameter columns and adjusting the initial bound multipliers.

Two additional adaptive starts, `-InitialDesign @(0.75,0.20)` and `-InitialDesign @(0.10,0.90)`, also converged in three iterations on 19 intervals. The largest difference among the three final design vectors was 1.98e-8 in the infinity norm. These runs test sensitivity to the initial parameters. They are excluded from the fixed-versus-adaptive timing pair.

The two VTune user-mode profiles cover the same fixed grid. Separating the time and parameter columns from node variables reduced sampled CPU time in CasADi's `uni_coloring` from 10.21 s to 0.025 s. The complete derivative matrix and weighted Hessian retain the original column order. The final profile also includes the initial multiplier adjustment, which reduced the iteration count. Its largest sampled function was `ma57od_` at 30.00 CPU seconds. Profile groups overlap, so do not sum module, function and thread rows.

`time_s` covers model construction through the final trajectory audit, including mesh prediction, refinement and retries. Startup, the solver probe, saving, the extra KKT evaluation and offline replay are excluded. `last_*` columns describe the last Ipopt pass. Timers can overlap. Blank cells indicate an unobserved or inapplicable value. `vtune=1` marks instrumented runs. Each row is one experiment. A successful Ipopt exit can still fail the [independent reference checks](HubOCP/benchmarks/verify_hub_chain.m). The design gradient is an additional diagnostic for this smooth model with inactive box bounds.

Two unsuccessful trials are retained for traceability. Attaching a sampling session to an already slow six-interval solve ended in an access violation without usable samples. A separate pilot trial reached the optimizer exit but failed while exporting timing metadata. Both are excluded from speed claims. The launcher now starts the target under VTune and the export path has a regression test.

## Acknowledgments

HubOCP uses problem conventions from [ICLOCS](https://github.com/ImperialCollegeLondon/ICLOCS) and retains its [MIT notice](HubOCP/ICLOCS-LICENSE.txt). Install [CasADi](https://web.casadi.org/), [Ipopt](https://coin-or.github.io/Ipopt/) and your linear solver separately. No third-party binaries or application data are distributed here.

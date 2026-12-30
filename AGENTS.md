# DCE: notes for AI coding agents

MATLAB package for models of discrete choice experiments (MNL, MXL, GMXL, LC, LCMXL, LML, GWMNL, MIMIC, HMNL, HMXL, HLC, MDCEV, MMDCEV), estimated by maximum likelihood and simulated maximum likelihood. [README.md](README.md) is the user documentation: models, example, options, outputs. This file adds what you need when you are asked to estimate a model with the package or to change its code.

## Layout

- `MNL/`, `MXL/`, `GMXL/`, `LC/`, `LCMXL/`, `LML/`, `GWMNL/`, `MIMIC/`, `HMNL/`, `HMXL/`, `HLC/`, `MDCEV/`, `MMDCEV/`: one model per folder. `<MODEL>.m` is the entry function (options, starting values, optimizer, standard errors, output); the comment at its top documents the options of the model. `LL_<model>.m` is the likelihood with its gradient, `LL_<model>_MATlike.m` the objective given to the optimizer.
- `Hybrid/`: code shared by HMNL, HMXL, MIMIC and HLC, with `README.md`, `ESTIMATION.md`, `VALIDATION.md`. `VCE/`: code shared by MDCEV and MMDCEV, with `README.md`, `VALIDATION.md`.
- `DCE_demo/`: demo scripts and data; `example_output/` has the results files of `DCE_DEMO.m`. `tests/`: `test_*.m`, `run_DCE_tests.m`, fixtures (`hybrid_fixture.m`, `vce_fixture.m`, `mxl_memory_case.m`), benchmarks (`bench_*.m`).
- `README.md`, `DRAWS.md` (simulation draws and how to read the diagnostics), `CHANGELOG.md`, `CITATION.cff`.
- Dependency: the Tools library, <https://github.com/czaj/Tools> (`DataCleanDCE`, `genOutput`, `writeResultsXlsx`, `dceQuasiDraws`, `hessianDiagnostics`, `simDiagnostics` and others). DCE and Tools change together: use versions of the same date. Requirements are in the README.

## Estimating a model

Write a script as in "A minimal example" of the README (`INPUT`, `EstimOpt`, `DataCleanDCE`, then the model) and run it without the desktop:

```
matlab -batch "addpath(genpath('C:\path\to\DCE'),genpath('C:\path\to\Tools')); my_estimation"
```

MATLAB ends with exit code 0 when the script finished and with a non-zero code when it stopped with an error. The package asks no questions and opens no dialogs; LML draws a figure only when `EstimOpt.PlotIndx` is set.

- Set `EstimOpt.OutputDir` (a full path) and `EstimOpt.ProjectName` yourself; the default folder depends on how the script was started. The results file is `OutputDir\<Model>_results_<ProjectName>.xlsx`; an existing file is kept and the new name gets `(1)`, `(2)`, ..., so take the name from `Results.OutputFile` and never assume it (`xlsOverwrite = 1` replaces the file). The name does not show the space, the covariates, the number of classes or `FullCov = 2` (HMXL): change `ProjectName` between such models. `OutputFilePrefix`, when set, is the whole file name for every model called with it.
- Check the data format first: one row per alternative, sorted by respondent, choice task, alternative ("Data and options" in the README, `help DataCleanDCE`). Give `INPUT.ID` when the data have it: data sorted by choice task first cannot be recognised without it, and every model with respondent-level terms is then wrong.
- Option names are case sensitive and a field that nothing reads is ignored. `DataCleanDCE` warns about names that resemble a known one (`DCE:UnknownOption`) and lists the others, but only for fields set before the call and not with `Display = 0`: run a new script once with `Display = 1` and read these lines. Copy the names from the header of the model (`help MXL`).
- `eps`, `FunctionTolerance`, `StepTolerance`, `OptimalityTolerance`, `ConstVarActive`, `Draws`, `OutputDir`, `SaveTxtOutput` and `NoScalingW` must be set before `DataCleanDCE`; model options (`Dist`, `FullCov`, `NRep`, `NumGrad`, `HessEstFix`, `BActive`, ...) and `ProjectName` may be set after it.
- Starting values come from `Results.<NAME>.b0` when given, otherwise from values that the script has put into the global `B_backup`, otherwise from simpler models stored in `Results` under fixed names (table in the README). Keep models in WTP space in a structure of their own, or they start from the preference-space results. What an earlier estimation has left in `B_backup` is used only when the next one is a second run of the same model on the same data and the results of the first run are passed on, and with `EstimOpt.UseBackup = 1`: set this option to go on after an interrupted estimation or in a `try ... catch` that repeats the model. A line of the output says where the starting values come from: read it.
- With `EstimOpt.Display = 0` a model returns its struct but produces no results table and no results file.
- GMXL, LC, LCMXL, HLC, HMNL and HMXL (and MXL with some options) contain `parfor` loops. With MATLAB's default preference such a loop starts a parallel pool by itself. On a shared machine open the pool you want first, or switch the preference off (`ps = parallel.Settings; ps.Pool.AutoCreate = false;`, a saved preference: put it back afterwards).
- MXL, the hybrid models and MDCEV/MMDCEV choose between CPU and GPU themselves (`EstimOpt.GPU = 'auto'`); `EstimOpt.GPU = 'cpu'` keeps them on the CPU.
- Long estimations belong on a machine meant for them; with the default 1024 draws a mixed logit on the demo data (789 respondents) takes minutes, hybrid and latent class mixed models much longer.

## After an estimation: tell the user where the results are

After you estimate a model for the user, always tell the user where the results are: give a link to the results file (the path on the line `Results saved to:` at the end of the output, also in `Results.OutputFile`) and, when the user may want the full screen output, to the log (`Screen output saved to:`, `Results.OutputLog`). Quote estimates from that file or from the returned struct, with standard errors and significance stars (*** p<0.01, ** p<0.05, * p<0.10).

## Before you report a model

Check these, and say which check failed instead of presenting the numbers as final:

1. `Results.exitf`, the exit flag of the optimizer: 1 = gradient below the tolerance; 2, 3, 5 = stopped on a small step, a small change of the likelihood or a small predicted decrease (a local optimum is possible, look at the gradient in point 2); 0 = limit of iterations or evaluations reached, not converged; negative = failed. HMNL and HMXL return `exitf = -999` with `Results.OptimizationError` when the optimizer stopped with an error: `bhat` is then the best point seen, without standard errors and without a results file. The exit flag is not in the printed table.
2. The Hessian block at the end of the printed output, also in `Results.diagnostics`: `MinEigHessian` must be positive, `MaxAbsGradient` and `MaxNewtonStepSE` small, `NNonFiniteSE` zero, and `MedianSERatioBHHH` is expected within 0.8-1.25 (outside it the package warns). `NaN` in `Results.std` for a free parameter means there is no usable standard error: for one parameter, that it has no effect on the likelihood (in `Results.IS` of HMXL also a standard deviation that the data do not tell from zero, row `Random part at zero`); for all, that the Hessian is not positive definite there (no proper maximum, too few draws, or censored coefficients) or, when `Identified` is `false`, that the model is not identified: the warning names the parameters, leave one of them out. Say which Hessian was used: the line `WARNING: Changing EstimOpt.HessEstFix ...` tells when the package replaced the requested one.
3. Simulated models: `Results.diagnostics.Simulator` and the lines "Effective draws", "Respondents <10 draws" and "Shift, other draws". The warning "standard error(s) are smaller than possible" (`dceSEBound:TooSmall`, row "SE / smallest possible") means that the standard errors and stars are not valid: never report them, use more draws or importance sampling (`EstimOpt.ImportanceSampling = 1` in HMXL, `'fixed'` or 1 in MXL). The warnings "fewer than 10 effective draws" and "draw sensitivity exceeds the 1 SE check level" mean that the number of draws is too small for these estimates: increase `NRep`, refit, and compare fits with different `Seed1`.
4. Every warning printed during the estimation; in a batch run read the log.
5. For models with several local optima (latent classes, hybrid models, correlated or non-normal random coefficients) compare several starting points before calling a result the maximum.

Report with each model: the number and type of draws (`NRep`, `Draws`, `Seed1`), the log-likelihood, the number of parameters and which Hessian the standard errors come from.

## Conventions of the package: do not change them silently

- Standard errors are the conventional model-based ones, from the inverse of the observed Hessian; `RobustStd = 0` is the default. Do not report robust (sandwich) or BHHH standard errors unless the user asks for them. The Hessian is calculated at the solution: `HessEstFix = 5` (central differences of the analytical gradient, or of the log-likelihood where a model has none) is the default since December 2026; do not set another value without a reason (3, the numerical Hessian with extrapolation, is slower and more exact than differences of the log-likelihood). Scripts written before that may set `HessEstFix = 0`, the Hessian returned by the optimizer: it is changed to 5 or 3, with a message, where it gives no valid standard errors, but with trust-region and a user-supplied Hessian it gives BHHH standard errors. Weights enter the BHHH matrix once (`bhhhHessian` in Tools) and the middle of the robust covariance matrix squared. The rules that hold in every model (README, "Rules common to all models") are part of the interface: a new or changed model has to follow them.
- Significance stars: `***` p<0.01, `**` p<0.05, `*` p<0.10. Report estimates that are not significant as well.
- Do not change defaults, option names, the order of parameters in `bhat`, the layout of the printed table and of the results file, or file names without the owner's decision: users' scripts and stored results depend on them. Propose such changes instead.
- Every change of behaviour gets an entry in the section "Unreleased" of `CHANGELOG.md`: a defect that changed results is one line of table A (estimate again) or B (recompute) with the model, the exact condition, since when (date of the public commit) and the size of the effect; the correction goes to section C under its model, new errors to D, how it was checked to the commit message.
- A fix comes with a test in `tests/` that fails on the old code; add it to the list in `tests/run_DCE_tests.m`. Compare the results of unaffected settings before and after (they should be identical).
- Keep changes minimal and in the style of the file; no reformatting or renaming. The files are UTF-8 and several headers contain non-ASCII characters (bullets, dashes): keep the encoding. The header comment of an entry function is the documentation of its options: when an option changes, change the header and the README table too.
- Commit messages: `<Part>: <what changed>`, then what was wrong, since when, who is affected and how it was checked.

## Pitfalls

- Draws. The defaults are scrambled Sobol draws (`Draws = 6`), `NRep = 1024`, fixed seeds. Too few draws bias the estimates and the standard errors and can produce effects that are not there (the header of `MXL` shows this for `Spike`). A log-likelihood computed on one set of draws is not comparable with one computed on another. Read `DRAWS.md` before choosing or changing draws, and before reproducing results of an older version (the default layout of the draws changed).
- The same field can mean different things in different models: `Dist` codes of MXL (-1 fixed, 0 normal, 1 lognormal, 2-7, 9-17) are not those of LML (type of approximation), 5 is Weibull in GMXL and sinh-arcsinh in MXL, and GMXL, LCMXL, HMNL and HMXL stop at codes they do not have. For a lognormal coefficient the table shows the mean and the standard deviation of the logarithm: do not report the p-value of that mean as the significance of the attribute. `Sigma` and `Theta` of the hybrid models are logarithms too. `WTP_space` is the number of monetary attributes (the last columns of `Xa`), not a switch. Always read the header of the model you call.
- `BActive`: 1 is free, 0 is held (headers of MNL and MXL said the opposite until December 2026). It has one entry per element of the parameter vector the optimizer works on (0 = held at the starting value), and that vector depends on the options (`FullCov`, `Dist`, covariates). Estimate the unrestricted model first and take the length and order from the "Initial values" it prints or from its `bhat` (in GMXL with gamma fixed `bhat` has one element more; both lengths are accepted). Always give the starting values with it (`Results.<NAME>.b0`): a parameter is held at whatever value the model starts from.
- A model estimated again under the same name overwrites `Results.<NAME>`. The results file of the first run stays, except when the second run only continues it with other settings of the optimizer (a line says so).
- Estimators read the global `B_backup` only through `startFromBackup`, write it only through `outputf` and `keepBackup`, and call auxiliary models through `dceWithoutBackup` (all in Tools).
- Stored results of earlier versions: look them up in tables A and B of `CHANGELOG.md` before you compare with them or cite them. GMXL estimated with the default draws between March 2017 and December 2026 has to be estimated again.
- `Dist = 2` (censored coefficients) usually has no standard errors with the observed Hessian; `HessEstFix = 1` gives BHHH ones. Say so when you report them.

## Tests

```
matlab -batch "addpath('C:\path\to\DCE\tests'); run_DCE_tests"
```

runs the fast tests (20 to 30 minutes), prints `PASS`/`FAIL` for each and ends with exit code 1 when one fails. `run_DCE_tests('all')` adds the slow tests, `run_DCE_tests('mxl')` selects by name, `run_DCE_tests('list')` shows all tests, including those that need a GPU, an earlier version of the code or saved results and are not run from there. Tools must be on the path or in a folder `Tools` next to `DCE`. Run the tests that cover the code you changed before you commit.

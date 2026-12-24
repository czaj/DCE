# DCE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133496.svg)](https://doi.org/10.5281/zenodo.25133496)

Models for Discrete Choice Experiments

This is a package of Matlab scripts and functions that allow for the estimation of models for Discrete Choice Experiments (i.e., conditional multinomial logit models) by maximum likelihood and simulated maximum likelihood.

Contents: [Models](#models) | [Requirements](#requirements) | [Installation](#installation) | [A minimal example](#a-minimal-example) | [Data and options](#data-and-options) | [What an estimation produces](#what-an-estimation-produces) | [Running in batch mode and with AI agents](#running-in-batch-mode-and-with-ai-agents) | [Tests](#tests) | [More documentation](#more-documentation) | [Recent changes worth knowing](#recent-changes-worth-knowing) | [Licence and acknowledgements](#licence-and-acknowledgements) | [How to cite](#how-to-cite)

## Models

| Model | Function | |
|---|---|---|
| MNL | `MNL` | Multinomial (conditional) logit |
| MXL | `MXL` | Mixed (random parameters) logit, with uncorrelated or correlated coefficients |
| GMXL | `GMXL` | Generalized multinomial logit (scale and taste heterogeneity) |
| LC | `LC` | Latent class |
| LCMXL | `LCMXL` | Latent class mixed logit |
| LML | `LML` | Mixed logit with a flexible mixing distribution |
| GWMNL | `GWMNL` | Geographically weighted multinomial logit |
| MIMIC | `MIMIC` | Multiple indicators multiple causes |
| HMNL | `HMNL` | Hybrid multinomial logit |
| HMXL | `HMXL` | Hybrid mixed logit |
| HLC | `HLC` | Hybrid latent class |
| MDCEV | `MDCEV`, `MDCEV_demand` | Multiple discrete-continuous extreme value; predicted demand |
| MMDCEV | `MMDCEV`, `MMDCEV_demand` | Mixed multiple discrete-continuous extreme value; predicted demand |

Each model has its own folder. The comment at the top of its function (for example `MXL/MXL.m`) lists the options of that model.

The models work with the following specifications:
- preference or WTP space
- multiple distribution types (for random parameters)
- non-linear transformations of explanatory variables
- covariates of means, scale, and scale variance (where applicable)
- impose equality restrictions or constraints
- flexible data types (panel structure, non-constant number of choice tasks or alternatives per respondent, and missing data)
- various estimation and numerical optimization algorithms and options
- parallel computing

and more.

## Requirements

- MATLAB R2022a or newer: the code uses `pagemtimes` (R2020b) and `anynan` (R2022a). The current version is developed and tested on R2026b.
- Optimization Toolbox and Statistics and Machine Learning Toolbox.
- Parallel Computing Toolbox for parallel pools and GPU computing; the tests need it.
- The Tools library, <https://github.com/czaj/Tools>. Update **both DCE and Tools** together.
- Excel is not needed: the results file is written directly.

## Installation

Download or clone both repositories and add them to the MATLAB path with their subfolders:

```matlab
addpath(genpath('C:\path\to\DCE'));
addpath(genpath('C:\path\to\Tools'));
```

## A minimal example

The example uses the demo data shipped in `DCE_demo` (789 respondents, 12 choice tasks, 3 alternatives; see the last reference below). It estimates a multinomial logit and a mixed logit with uncorrelated coefficients. The multinomial logit takes about a second; the mixed logit, with the default 1024 draws, took one to two and a half minutes on a desktop computer.

```matlab
DATA = load('NEWFOREX_DCE_demo1.mat');              % demo data, in DCE_demo

INPUT.Y  = DATA.Choice;                              % 1 for the chosen alternative, 0 otherwise
INPUT.Xa = [DATA.SQ, DATA.GOS, DATA.CEN, DATA.VIS==2, DATA.VIS==1, -DATA.FEE/4/10];

EstimOpt.NamesA = {'Status quo';'Passive protection, commercial forests'; ...
    'Passive protection, natural regeneration';'Visitors limited to 7500 a day'; ...
    'Visitors limited to 5000 a day';'-Cost (10 EUR)'};
EstimOpt.NCT  = 12;                                  % choice tasks per respondent
EstimOpt.NAlt = 3;                                   % alternatives per choice task
EstimOpt.NP   = numel(INPUT.Y)/EstimOpt.NCT/EstimOpt.NAlt;   % respondents (789)
EstimOpt.ProjectName = 'demo';                       % part of the names of the result files
EstimOpt.OutputDir   = fullfile(pwd,'output');       % where the result files and the log go

[INPUT,Results,EstimOpt,OptimOpt] = DataCleanDCE(INPUT,EstimOpt);

Results.MNL = MNL(INPUT,Results,EstimOpt,OptimOpt);

EstimOpt.Dist = [0;0;0;0;0;1];                       % normal coefficients, lognormal cost
EstimOpt.HessEstFix = 5;                             % standard errors from a newly computed Hessian
Results.MXL_d = MXL(INPUT,Results,EstimOpt,OptimOpt);
```

`DataCleanDCE` (in Tools) checks the data, fills in the default options, creates the optimizer options `OptimOpt` and estimates the constants-only model `Results.MNL0`. Every model is then called in the same way, `Results.NAME = MODEL(INPUT,Results,EstimOpt,OptimOpt)`; the earlier results in `Results` supply starting values where they fit.

The multinomial logit prints, among other things:

```
MNL in preference-space

var.                                             coef.    st.err.  p-value
Status quo                                      0.1600***  0.0537   0.0029
Passive protection, commercial forests          0.4866***  0.0289   0.0000
Passive protection, natural regeneration        0.6091***  0.0301   0.0000
Visitors limited to 7500 a day                  0.1883***  0.0372   0.0000
Visitors limited to 5000 a day                  0.0682*    0.0400   0.0883
-Cost (10 EUR)                                  0.5699***  0.0256   0.0000

LL at convergence:              -9718.5907
```

and the mixed logit ends with LL at convergence -6927.0729. Significance stars: `***` p < 0.01, `**` p < 0.05, `*` p < 0.10.

`DCE_demo/DCE_DEMO.m` estimates all the main models on the same data (MNL, MXL, GMXL, LC, LCMXL, MIMIC, HMNL, HLC, HMXL) and `DCE_demo/DCE_DEMO_bactive_example.m` shows covariates of the means and parameters fixed with `BActive`. With the default 1024 draws the first of them runs for a long time (the two mixed logits alone took 2.5 and 3.5 minutes on three threads); set `EstimOpt.NRep` after `DataCleanDCE` to try it with fewer draws. `MDCEV/Demo_mdcev.m` simulates data and estimates an MDCEV model. For the codes that accompany our papers see <http://czaj.org/research/supplementary-materials>.

## Data and options

`INPUT` holds the data, one row for each alternative of each choice task of each respondent (alternatives within choice tasks within respondents), so every matrix has `NP*NCT*NAlt` rows:

| Field | Content |
|---|---|
| `Y` | choice indicator: 1 for the chosen alternative, 0 otherwise |
| `Xa` | attributes of the alternatives |
| `Xm` | covariates of the means of the coefficients |
| `Xs` | covariates of scale |
| `Xt` | covariates of the scale variance (GMXL) |
| `Xc` | covariates of class membership (latent class models) |
| `Xmea`, `Xmea_exp`, `Xstr` | hybrid models: indicators (measurement equations), their additional covariates, covariates of the latent variables (structural equations) |
| `MissingInd` | 1 for rows to skip (choice tasks without an answer, alternatives that were not available) |
| `W` | weights; one weight per respondent is used and the weights are scaled to mean 1 unless `EstimOpt.NoScalingW = 1` |

All respondents must have the same number of rows; missing choice tasks and alternatives are marked with `MissingInd` (or with `NaN` in `Y`).

Options are fields of `EstimOpt`. **A field with a misspelt name is ignored without a message** (MATLAB is case sensitive: `EstimOpt`, not `Estimopt`), so copy the names from the header of the model. The main ones:

| Option | Default | Meaning |
|---|---|---|
| `NCT`, `NAlt`, `NP` | required | choice tasks per respondent, alternatives per choice task, respondents |
| `NamesA` (`NamesM`, `NamesS`, ...) | | names of the columns of `Xa` (`Xm`, `Xs`, ...) used in the output |
| `WTP_space` | 0 | 0 = preference space; otherwise the number of monetary attributes, which come last in `Xa` |
| `Dist` | 0 for every attribute | distribution of each random coefficient in MXL and related models: -1 fixed, 0 normal, 1 lognormal, others in the header of `MXL` |
| `FullCov` | 0 | 1 = correlated random coefficients |
| `NClass` | 2 | number of classes (LC, LCMXL, HLC) |
| `NLatent` | 1 | number of latent variables (hybrid models) |
| `NRep` | 1024 for Sobol draws, 1000 otherwise | number of draws per respondent |
| `Draws` | 6 | 1 pseudo-random, 2 Latin hypercube, 3 Halton, 4 Halton with reverse-radix scrambling, 5 Sobol, 6 scrambled Sobol, 7 modified Latin hypercube (MLHS) |
| `Seed1`, `Seed2` | 179424673, 7521436817 | seeds of the draws |
| `NumGrad` | 0 | 1 = numerical instead of analytical gradient |
| `HessEstFix` | 0 | Hessian for the standard errors: 0 as returned by the optimizer, 1 BHHH, 2 high-precision BHHH, 3 numerical, 4 analytical, 5 central differences of the analytical gradient. A model that does not have 4 or 5 uses 3 and says so |
| `RobustStd` | 0 | 1 = robust (sandwich) standard errors |
| `BActive` | 1 for every parameter | 0 holds that parameter at its starting value |
| `Display` | 1 | 0 = no settings, results table or results file; the iterations of the optimizer are still printed (see below) |
| `ProjectName` | | used in the name of the results file |
| `OutputDir` | folder `output` next to the calling script | folder for the results files and the log |
| `OutputFilePrefix` | | when set, it is the whole name of the results file (without `.xlsx`), for every model called with it |
| `xlsOverwrite` | 1 | 1 = replace a results file with the same name; 0 = keep it and add `(1)`, `(2)`, ... to the new name |
| `SaveTxtOutput` | 1 | 0 = do not save the screen output to a text file |
| `XlsxEngine` | `'native'` | `'excel'` writes the file through Excel (Windows with Excel only) |
| `eps` | | one value for the three optimizer tolerances; or `FunctionTolerance`, `StepTolerance`, `OptimalityTolerance` separately |

`eps` and the three tolerances, `OutputDir`, `SaveTxtOutput` and `NoScalingW` are read by `DataCleanDCE`: set them before that call. The model options (`Dist`, `FullCov`, `NRep`, `Draws`, `NumGrad`, `HessEstFix`, `BActive`, ...) can be set or changed after it, between the models.

`OptimOpt`, returned by `DataCleanDCE`, holds the options of the optimizer (`fminunc`, quasi-newton, at most 10000 iterations) and can be changed in the usual way, for example `OptimOpt.MaxIter = 500`. For a run that prints nothing, set `EstimOpt.Display = 0`, `OptimOpt.Display = 'off'` and `OptimOpt.OutputFcn = []` (checked for MNL; the output function is also what keeps `B_backup`, described below, up to date).

Starting values: `Results.NAME.b0 = [...]` before calling the model stored as `NAME` (as in `DCE_demo/DCE_DEMO.m`). Otherwise a model starts from the estimates of simpler models found in `Results`, or from the global variable `B_backup` when its length fits. `B_backup` is updated at every iteration of every estimation, so that an interrupted estimation can be continued; clear it (`global B_backup; B_backup = [];`) before a model that should not start from the previous one.

The number and type of draws matter for the estimates, the standard errors and the tests: read [DRAWS.md](DRAWS.md) before choosing them.

## What an estimation produces

**On the screen:** the settings, the iterations of the optimizer, the table of estimates with standard errors, significance stars and p-values, the fit statistics, a block that describes the estimation (method, draws, optimizer, gradient, Hessian) with the diagnostics of the Hessian and, for simulated models, of the simulation, and the time taken.

**The returned struct.** All models except GWMNL return these fields, and others of their own:

| Field | Content |
|---|---|
| `bhat`, `std` | estimates and their standard errors, in the order of the parameter vector |
| `ihess`, `hess` | covariance matrix of the estimates and the Hessian it comes from |
| `LL` | log-likelihood at the estimates |
| `exitf`, `output` | exit flag and output structure of the optimizer |
| `stats` | LL, LL of the constants-only model, McFadden's pseudo-R², Ben-Akiva-Lerman's pseudo-R², AIC/n, BIC/n, observations, respondents, parameters |
| `DetailsA`, `DetailsV`, ... | in most models, the blocks of the table (means, standard deviations, ...): estimate, an unused column, standard error, p-value |
| `R_out` | the whole results table as a cell array, as it is written to the results file |
| `diagnostics` | checks of the Hessian (`MedianSERatioBHHH`, `MinEigHessian`, `MaxAbsGradient`, `MaxNewtonStepSE`, `NNonFiniteSE`) and, in `diagnostics.Simulator`, of the draws (effective draws per respondent, sensitivity of the estimates to the draws); see [DRAWS.md](DRAWS.md) |
| `EstimOpt`, `OptimOpt`, `INPUT` | the options and the data the model was estimated with |

**The results file** (`.xlsx`, written without Excel) is `OutputDir\<Model>_results_<ProjectName>.xlsx`, for example `MNL_results_demo.xlsx`, `GMXL_d_results_demo.xlsx` (uncorrelated coefficients) and `GMXL_results_demo.xlsx` (correlated); for MXL the names are `MXL (no correlations)_results_demo.xlsx` and `MXL (with correlations)_results_demo.xlsx`. Its sheets: `Results` (the table, the fit statistics and the description of the estimation), `Script` (the text of the calling script), `Log` (the screen output so far), `Word 2dp` and `Word 4dp` (each estimate with its stars and standard error in one cell, for pasting into a document). A model estimated again under the same name replaces the file unless `xlsOverwrite = 0`. GWMNL does not write a results file. With `Display = 0` no table and no file are produced; the struct is returned as usual.

**The log.** `DataCleanDCE` starts saving the screen output (MATLAB `diary`) to `OutputDir\<calling script>_<date>_<time>.txt` and says so in its first line. An already running diary is kept. `EstimOpt.SaveTxtOutput = 0` switches this off; `EstimOpt.OutputLogFile` names the file.

An estimation ends with the two lines

```
Results saved to: C:\full\path\output\MNL_results_demo.xlsx
Screen output saved to: C:\full\path\output\myscript_20261224_141500.txt
```

(in the MATLAB desktop the paths are links that open the files), and the same paths are returned in `Results.OutputFile` and `Results.OutputLog`. The two lines and the two fields need Tools of 24 December 2026 or later; with an older Tools the estimators work as before, without them.

## Running in batch mode and with AI agents

The package does not ask questions, open dialogs or need the desktop, so a script can be run from the command line:

```
matlab -batch "addpath(genpath('C:\path\to\DCE'),genpath('C:\path\to\Tools')); my_estimation"
```

MATLAB ends with exit code 0 when the script finished and with a non-zero code when it stopped with an error. For such runs:

- Set `EstimOpt.OutputDir` and `EstimOpt.ProjectName` yourself. The default folder depends on how the script was started.
- Take the location of the results from the last lines of the output (`Results saved to:`, `Screen output saved to:`) or from `Results.OutputFile` and `Results.OutputLog`, and the numbers from the returned struct or the results file.
- Before using a model check `Results.exitf` (1: converged on the gradient; 2, 3 and 5: the optimizer stopped on a small step or a small change of the likelihood; 0: the limit of iterations was reached; negative: failed) and `Results.diagnostics`. HMNL and HMXL return `exitf = -999` and `Results.OptimizationError`, without standard errors and without a results file, when the optimizer stopped with an error.
- Some likelihoods and post-estimation steps use `parfor` (GMXL, LC, LCMXL, HLC, HMNL, HMXL). With MATLAB's default preference a parallel pool is then started automatically, which takes time and memory; open the pool you want beforehand, or switch the preference off (`ps = parallel.Settings; ps.Pool.AutoCreate = false;`, a saved preference).
- MXL, the hybrid models and MDCEV/MMDCEV choose between CPU and GPU themselves (`EstimOpt.GPU = 'auto'`); `EstimOpt.GPU = 'cpu'` keeps them on the CPU.
- Clear `B_backup` between unrelated estimations (see above), so that the result does not depend on what was estimated before.

[AGENTS.md](AGENTS.md) has the rules for AI coding agents (Claude Code, Codex and others) that estimate models with the package or change its code.

## Tests

```matlab
addpath('C:\path\to\DCE\tests');   % Tools must be on the path, or in a folder Tools next to DCE
run_DCE_tests                      % the fast tests
run_DCE_tests('all')               % the fast and the slow tests
run_DCE_tests('list')              % every test with its group
run_DCE_tests('mxl')               % the tests with 'mxl' in the name
```

or `matlab -batch "addpath('C:\path\to\DCE\tests'); run_DCE_tests"`, which ends with exit code 1 when a test fails. Each test prints `PASS` or `FAIL` with its time, and a summary follows. The fast tests (19) take four to ten minutes together on three threads, depending on what else the computer is doing, the slow ones (5) from two minutes to more than a quarter of an hour each. Twelve more tests compare with earlier versions of the code, need a GPU or need saved results that are not in the repository; `run_DCE_tests('list')` names them with the reason, and their headers and the validation notes say how to run them. The tests check numerical paths and options on small synthetic data and on the demo data, not the statistical adequacy of a model.

## More documentation

- [DRAWS.md](DRAWS.md): simulation draws, their defaults, the diagnostics and how to reproduce older results.
- [CHANGELOG.md](CHANGELOG.md): what changed, and which earlier results need re-estimation.
- [Hybrid/README.md](Hybrid/README.md), [Hybrid/ESTIMATION.md](Hybrid/ESTIMATION.md), [Hybrid/VALIDATION.md](Hybrid/VALIDATION.md): hybrid models (HMXL, HMNL, MIMIC, HLC): options, how to estimate them reliably, validation and benchmarks.
- [VCE/README.md](VCE/README.md), [VCE/VALIDATION.md](VCE/VALIDATION.md): MDCEV and MMDCEV.
- `DCE_demo/DCE Manual & Walkthrough.pdf`: an older walkthrough of the demo.
- [AGENTS.md](AGENTS.md): rules for AI coding agents.

## Recent changes worth knowing

Scrambled Sobol defaults use skip 0, 1024 draws and respondent-specific nested
randomizations. Explicit draw counts remain unchanged. Update DCE and Tools
together; see [draw settings and historical replication](DRAWS.md).
MXL supports an [optional frozen-draw refit with diagonal or full covariance and an adaptive diagonal refit](DRAWS.md#optional-importance-sampling-after-ordinary-mxl) with its own observed-Hessian standard errors.
`EstimOpt.Spike` adds a separately estimated probability mass at zero, or at another given point, to chosen normal and lognormal coefficients of MXL; see the options in `MXL/MXL.m`.

Hybrid likelihoods (HMXL, HMNL, MIMIC and HLC) now use bounded respondent
blocks with global latent normalization and automatic double-precision GPU
selection. Update **both DCE and Tools**; see the [options](Hybrid/README.md)
and [validation/benchmarks](Hybrid/VALIDATION.md). For starts, staged draws,
optimizers and inference, see the [hybrid estimation guide](Hybrid/ESTIMATION.md).

MDCEV and MMDCEV also use blocked CPU/GPU likelihoods, analytical gradients
and gradient-based Hessians. Demand prediction uses bounded CPU blocks.
Update both toolboxes; see the [VCE options and validation](VCE/README.md).

## Licence and acknowledgements

The codes are published under a Creative Commons Attribution 4.0 License. This means that you are free to use, share, or modify these codes for any purpose, even commercially. See the citation guidance in this README for the software and the methods you used.

We provide these codes for two reasons:
- Evolution - feel free to study, apply, extend, and build upon what we have accomplished.
- Efficiency - we have put considerable effort into making the codes fast and efficient. We hope to receive feedback; if you have any suggestions for improving these codes or simply making them more elegant – please let us know

The codes come with no warranty – we try to make them error free and as researcher friendly as possible; however, certain errors may remain. The documentation of the individual models is in the headers of their functions; if you want to use these codes, be prepared to spend some time understanding them.

We gratefully acknowledge the help of (in alphabetical order and in addition to registered GitHub contributors): Danny Campbell, Richard Carson, Marek Giergiczny, William Greene, Arnie Hole, Klaus Moeltner, Nada Wasi, Maciej Wilamowski, and Kenneth Train, whose examples, comments or suggestions we followed when working on these codes.

## How to cite

Mikołaj Czajkowski, Wiktor Budziński, Mateusz Buczyński, DCE contributors. *DCE: models for discrete choice experiments in MATLAB*. Zenodo, [doi:10.5281/zenodo.25133496](https://doi.org/10.5281/zenodo.25133496). Source code: [czaj/DCE](https://github.com/czaj/DCE). This DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Cite the release you used, or give the commit permalink if you used code between releases.

- **Simulated maximum likelihood: assessing draw sequences and simulation error.** Czajkowski & Budziński (2019). [Simulation error in maximum likelihood estimation of discrete choice models](https://doi.org/10.1016/j.jocm.2019.04.003).

- **Hybrid choice models: measurement bias and endogenous indicators.** Budziński & Czajkowski (2022). [Endogeneity and Measurement Bias of the Indicator Variables in Hybrid Choice Models: A Monte Carlo Investigation](https://doi.org/10.1007/s10640-022-00702-0).

- **Geographically weighted choice models.** Budziński et al. (2018). [Using Geographically Weighted Choice Models to Account for the Spatial Heterogeneity of Preferences](https://doi.org/10.1111/1477-9552.12260).

- **Multiple discrete–continuous extreme value models (MDCEV).** Bhat (2008). [The multiple discrete-continuous extreme value (MDCEV) model: Role of utility function parameters, identification considerations, and model extensions](https://doi.org/10.1016/j.trb.2007.06.002).

- **Public forest management data used in the DCE demonstration.** Czajkowski et al. (2016). [Preference and WTP stability for public forest management](https://doi.org/10.1016/j.forpol.2016.06.027).

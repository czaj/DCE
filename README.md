# DCE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133496.svg)](https://doi.org/10.5281/zenodo.25133496)

Models for Discrete Choice Experiments

This is a package of Matlab scripts and functions that allow for the estimation of models for Discrete Choice Experiments (i.e., conditional multinomial logit models) by maximum likelihood and simulated maximum likelihood.

**DCE is for power users:** researchers who estimate choice models regularly and want full control over the specification, the simulation draws, the optimizer and the standard errors. You write models as short scripts, nearly every step has an option, and the output tells you how far to trust the estimates. If this is your first model, start with [the minimal example](#a-minimal-example), which uses the default options.

Contents: [Models](#models) | [Requirements](#requirements) | [Installation](#installation) | [A minimal example](#a-minimal-example) | [Data and options](#data-and-options) | [Rules common to all models](#rules-common-to-all-models) | [What an estimation produces](#what-an-estimation-produces) | [Checks before reporting a model](#checks-before-reporting-a-model) | [Running in batch mode and with AI agents](#running-in-batch-mode-and-with-ai-agents) | [Tests](#tests) | [More documentation](#more-documentation) | [Recent changes worth knowing](#recent-changes-worth-knowing) | [Licence and acknowledgements](#licence-and-acknowledgements) | [How to cite](#how-to-cite)

**Results from earlier versions.** Several models were corrected in December 2026. Every GMXL estimated with the default (quasi-random) draws since March 2017 should be estimated again, and so should some specifications of the other models. The two tables at the top of [CHANGELOG.md](CHANGELOG.md) say which results are affected.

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
- The Tools library, <https://github.com/czaj/Tools>. Update **both DCE and Tools** together: a model that stops at once with the error `DCE:ToolsVersion` or `Unrecognized function or variable 'startFromBackup'` has an older Tools.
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

`DCE_demo/DCE_DEMO.m` estimates all the main models on the same data (MNL, MXL, GMXL, LC, LCMXL, MIMIC, HMNL, HLC, HMXL); the workbooks it writes are in [DCE_demo/example_output](DCE_demo/example_output). `DCE_demo/DCE_DEMO_bactive_example.m` shows covariates of the means and parameters fixed with `BActive`. With the default 1024 draws the 13 estimations of the first script take three quarters of an hour or more on three threads, although they start from given solutions: seconds for MNL and LC, two to five minutes for most of the others, more than a quarter of an hour for LCMXL with correlated coefficients. To try a script quickly, set `EstimOpt.NRep = 100` after `DataCleanDCE`; so few draws are enough to see that it runs, not for results. `MDCEV/Demo_mdcev.m` simulates data and estimates an MDCEV model. For the codes that accompany our papers see <http://czaj.org/research/supplementary-materials>.

## Data and options

`INPUT` holds the data in the long format: **one row for each alternative of each choice task of each respondent, sorted by respondent, then by choice task, then by alternative.** Every respondent has `NCT` choice tasks and every choice task `NAlt` alternatives, so every field has `NP*NCT*NAlt` rows. The models take the respondent and the choice task of a row from its position and from nothing else. Two respondents with two choice tasks of three alternatives and one attribute, where the second respondent did not answer the second task:

```
respondent  task  alternative    Y    Xa
    1         1        1         0    10
    1         1        2         1     5
    1         1        3         0     0
    1         2        1         1     5
    1         2        2         0    10
    1         2        3         0     0
    2         1        1         0    10
    2         1        2         0     5
    2         1        3         1     0
    2         2        1       NaN     5
    2         2        2       NaN    10
    2         2        3       NaN     0
```

| Field | Content |
|---|---|
| `Y` | choice indicator: 1 for the chosen alternative, 0 otherwise |
| `Xa` | attributes of the alternatives, one column for each coefficient; nothing is added, so a constant of an alternative is a column |
| `Xm` | covariates of the means of the coefficients |
| `Xs` | covariates of scale |
| `Xt` | covariates of the scale variance (GMXL), one value per respondent |
| `Xc` | covariates of class membership (latent class models) |
| `Xmea`, `Xmea_exp`, `Xstr` | hybrid models: indicators (measurement equations), their additional covariates, covariates of the latent variables (structural equations) |
| `MissingInd` | 1 for rows to skip (choice tasks without an answer, alternatives that were not available) |
| `W` | weights; one weight per respondent is used and the weights are scaled to mean 1 unless `EstimOpt.NoScalingW = 1` |
| `ID`, `CT`, `ALT` | optional identifiers of the respondent, the choice task and the alternative of each row; they serve only to check the order of the rows |

Missing choice tasks and alternatives keep their rows and are marked with `MissingInd` (or with `NaN` in `Y`). Variables that describe the respondent (`Xt`, `Xc`, `Xmea`, `Xmea_exp`, `Xstr`, `W`) are repeated in all rows of the respondent and read from the first choice task that has an answer.

`DataCleanDCE` stops with an error (`DCE:Data:...`) when the data cannot have this format, for example when `Y` holds the number of the chosen alternative or a choice task has two chosen alternatives. **It cannot see that the rows are sorted by choice task first unless you give `INPUT.ID`**: MNL is then right, all models with respondent-level terms are wrong. `help DataCleanDCE` has the full description, and [Tools](https://github.com/czaj/Tools#format-of-the-data) lists the checks. MDCEV and MMDCEV have quantities in `Y`: see [VCE/README.md](VCE/README.md).

Options are fields of `EstimOpt`; `help MXL` (or another model) lists those of a model. A field that no function knows is ignored. `DataCleanDCE` warns about a name that resembles a known one (`EstimOpt.HesEstFix is not an option of the package - did you mean HessEstFix?`) and about values that are not allowed, but only for fields that are set before it is called, and not with `Display = 0`. It cannot see an option in another structure (`Estimopt`: MATLAB is case sensitive). The main options:

| Option | Default | Meaning |
|---|---|---|
| `NCT`, `NAlt`, `NP` | required | choice tasks per respondent, alternatives per choice task, respondents |
| `NamesA` (`NamesM`, `NamesS`, `NamesC`, ...) | | names of the columns of `Xa` (`Xm`, `Xs`, `Xc`, ...) used in the output |
| `WTP_space` | 0 | 0 = preference space; otherwise the number of monetary attributes, which come last in `Xa` |
| `Dist` | 0 for every attribute | distribution of each random coefficient: -1 fixed, 0 normal, 1 lognormal; MXL has many others, GMXL, LCMXL, HMNL and HMXL a few (a code that a model does not have is an error); in LML the type of approximation |
| `FullCov` | 0 | 1 = correlated random coefficients |
| `Correlated` | `[]` | with `FullCov = 1` in MXL and HMXL: the numbers of the random coefficients that are correlated with each other, for example `[1 2 5]`; the others are independent. `[]` = all are correlated, 0 = none |
| `CorrelationCheck` | 1 | with `FullCov = 1` in MXL and HMXL: a warning [before the estimation](DRAWS.md#before-correlated-coefficients) when the data are probably not enough for the correlations; 2 = the model is then estimated without those that they cannot determine; 0 = no check |
| `NClass` | 2 | number of classes (LC, LCMXL, HLC) |
| `NLatent` | 1 | number of latent variables (hybrid models) |
| `NRep` | 1024 for Sobol draws, 1000 otherwise | number of draws per respondent |
| `AlignDraws` | 1 in MXL with `Draws = 6`, `SobolLayout = 'respondent'` and 7 or more random coefficients, otherwise 0 | 1 = the draws of every respondent are [turned towards the directions](DRAWS.md#aligned-draws-in-mxl) on which his or her choices depend most; 0 = the draws of versions up to 1.2.0 |
| `Draws` | 6 | 1 pseudo-random, 2 Latin hypercube, 3 Halton, 4 Halton with reverse-radix scrambling, 5 Sobol, 6 scrambled Sobol, 7 modified Latin hypercube (MLHS) |
| `Seed1` | 179424673 | seed of the draws (`Seed2`: of the errors in the demand functions of MDCEV and MMDCEV) |
| `NumGrad` | 0 | 1 = numerical instead of analytical gradient |
| `HessEstFix` | 5 | Hessian for the standard errors: 5 central differences at the solution, of the analytical gradient or, where a model has none, of the log-likelihood; 3 numerical, with extrapolation (slow); 4 analytical (MNL and MXL, some specifications); 0 as returned by the optimizer (the default until December 2026); 1 BHHH, 2 high-precision BHHH. A model that does not have 4 changes it and says so; see also the [rules](#rules-common-to-all-models) |
| `RobustStd` | 0 | 1 = robust (sandwich) standard errors |
| `BActive` | 1 for every parameter | one entry per parameter, in the order of `Results.bhat`; 0 holds that parameter at its starting value |
| `Display` | 1 | 0 = no results table **and no results file**; the iterations of the optimizer are still printed (see below). MNL, LC, MDCEV and MMDCEV then do not print their settings either; the other models still do (HMXL about 30 lines) |
| `ProjectName` | | used in the name of the results file |
| `OutputDir` | folder `output` next to the calling script | folder for the results files and the log; it is created if necessary |
| `OutputFilePrefix` | | when set, it is the whole name of the results file (without `.xlsx`), for every model called with it |
| `xlsOverwrite` | 0 | 0 = keep a results file with the same name and add `(1)`, `(2)`, ... to the new name; 1 = replace it (the default until December 2026) |
| `SaveTxtOutput` | 1 | 0 = do not save the screen output to a text file |
| `XlsxEngine` | `'native'` | `'excel'` writes the file through Excel (Windows with Excel only) |
| `UseBackup` | | 1 = start from the parameters that an estimation has left in the global `B_backup`, for example an interrupted one; 0 = never (see "Starting values" below) |
| `eps` | | one value for the three optimizer tolerances; or `FunctionTolerance`, `StepTolerance`, `OptimalityTolerance` separately |

`eps` and the three tolerances, `OutputDir`, `SaveTxtOutput` and `NoScalingW` are read by `DataCleanDCE`: set them before that call. So are `ConstVarActive = 1` and `Draws`: the defaults of `NRep` and `HaltonSkip` depend on the type of draws. The model options (`Dist`, `FullCov`, `NRep`, `NumGrad`, `HessEstFix`, `BActive`, ...) and `ProjectName` can be set or changed after it, between the models.

`OptimOpt`, returned by `DataCleanDCE`, holds the options of the optimizer (`fminunc`, quasi-newton, at most 10000 iterations) and can be changed in the usual way, for example `OptimOpt.MaxIter = 500`. For a quiet run set `EstimOpt.Display = 0`, `OptimOpt.Display = 'off'` and `OptimOpt.OutputFcn = []`: MNL then prints nothing but warnings, the other models a few lines on their settings. (The output function is also what keeps `B_backup`, described below, up to date.)

**Starting values.** Give them as `Results.NAME.b0 = [...]` before calling the model stored as `NAME` (as in `DCE_demo/DCE_DEMO.m`); `NAME` is `MXL_d`, `GMXL_d`, `LCMXL_d`, `LML_d`, `HMXL_d` or `MMDCEV_d` with `FullCov = 0`, the name of the model otherwise (`HMXL_e` for HMXL with `FullCov = 2`). Without them a model takes the values that you have put into the global variable `B_backup`, if there are as many as it has parameters (`global B_backup; B_backup = [...];`), and otherwise the results of simpler models that it finds in `Results` under these names:

| Model | takes starting values from the first of these that exists |
|---|---|
| `MNL` | a linear regression |
| `MDCEV` | 0 for the coefficients, see [VCE/README.md](VCE/README.md) |
| `MXL_d`; `MXL` | `MNL` (estimated if missing); `MXL_d`, `MNL` |
| `GMXL_d`; `GMXL` | `MXL_d`, `MNL`; `MXL`, `GMXL_d`, `MXL_d`, `MNL` |
| `LC` | `MNL` |
| `LCMXL_d`; `LCMXL` | `LC`, `MXL_d`, `MNL`; `LCMXL_d`, `LC`, `MXL`, `MNL` |
| `HMNL` | `MIMIC`, `MNL` |
| `HMXL_d`; `HMXL`; `HMXL_e` | `HMNL` with `MXL_d`; `HMXL_d`, `HMNL`; `HMXL` |
| `HLC` | `MIMIC`, `HMNL` |
| `GWMNL` | `MNL` |
| `MMDCEV_d`; `MMDCEV` | `MDCEV`; `MMDCEV_d` |

The output says which were used, and most models return them as `Results.NAME.b0_old`. The names in `Results` do not say how a model was estimated: keep the models in WTP space in a structure of their own (with its `MNL0`), or a model in WTP space starts from the preference-space `MXL_d`.

**Interrupted estimations and second runs.** Every iteration of every estimation is kept in `B_backup`. What an estimation has left there is not used by the next model, unless

- you ask for it with `EstimOpt.UseBackup = 1`. This is how to go on after an interruption (ctrl-c, an error): call the same model again with this option, and take the option out before the next model (`EstimOpt = rmfield(EstimOpt,'UseBackup');`), which would otherwise start from the parameters of this one if it has as many. A script that catches an error and tries again from the last iteration needs it, too;
- or the next estimation is a second run of the same model on the same data with the same specification, and `Results` with the first run is passed on. The second run then continues from the first one, and the output says so. This is the usual way to combine two algorithms:

```matlab
OptimOpt.Algorithm = 'trust-region'; OptimOpt.Hessian = 'user-supplied';
Results.MXL_d = MXL(INPUT,Results,EstimOpt,OptimOpt);
OptimOpt.Algorithm = 'quasi-newton'; OptimOpt.Hessian = 'off';
Results.MXL_d = MXL(INPUT,Results,EstimOpt,OptimOpt);     % continues from the first run
```

In all other cases a line says that the values in `B_backup` would fit and are not used. Until December 2026 every model with the same number of parameters started from them, so that its starting values, and sometimes its solution, depended on what had been estimated before. `help startFromBackup` has the details.

The number and type of draws matter for the estimates, the standard errors and the tests: read [DRAWS.md](DRAWS.md) before choosing them.

## Rules common to all models

- **Standard errors** come from the inverse of the observed Hessian, which is calculated at the solution (`HessEstFix = 5`): from central differences of the analytical gradient, two evaluations for each parameter, or, where there is none, of the log-likelihood, about K²+4K evaluations for K parameters. The second is the case in HLC, for `Dist` 3, 5 to 7 and `ExpB` in MXL, and with `NumGrad = 1` in MNL, GMXL, LC, LCMXL and LML; the output says so (`central differences of the log-likelihood (hessianFromValues)`; the function is in Tools). When they have a negative curvature, the model changes the option to 3 with a message. `HessEstFix = 3`, the numerical Hessian with extrapolation, is the slow and more exact alternative in these models: it takes ten to twenty times as many evaluations. GWMNL takes the formula of Dekker (1) with a numerical gradient. A value that you give is kept. With `HessEstFix = 0` the models take the Hessian that the optimizer returns; when it gives no valid standard errors, they change the option to 5 or 3 (GWMNL to 1) and print `WARNING: Changing EstimOpt.HessEstFix from 0 to 5 - ...`. That is the case with a numerical gradient (`NumGrad = 1`), with `ConstVarActive = 1`, with L-BFGS, when an `OutputFcn` stops the optimization, when a free parameter is exactly 0 at the solution, when the last line search failed (exit flag 5) and the optimizer returned the Hessian of another point, and with weights and `OptimOpt.Hessian = 'user-supplied'`. Without weights the user-supplied Hessian is the BHHH matrix, and with `HessEstFix = 0` so are the standard errors, as the output says.
- **Weights** enter the log-likelihood and the BHHH matrix (`HessEstFix` 1 and 2) once: a respondent with the weight 2 counts as two respondents. They are scaled to the mean 1, so that the standard errors refer to the number of respondents in the data, not to the sum of the weights (`EstimOpt.NoScalingW = 1` keeps the weights as given). The middle of the robust covariance matrix (`RobustStd = 1`) has them squared. This is right for sampling weights, which restore the composition of the population; when a row stands for several respondents with the same answers (frequencies), it makes the robust standard errors too large.
- **A parameter without effect on the likelihood**, for example that of an attribute that is 0 for everybody in a subsample, is reported without a standard error (`NaN`); the others keep theirs. It counts in k, AIC and BIC, and in the row "Parameters without SE". Take the variable out, or hold the parameter with `BActive = 0`.
- **A model that is not identified** has no standard errors at all, and a warning names the parameters: a constant for every alternative, dummies for all levels or categories, the same variable in two units. `Results.diagnostics.Identified` is `false` when the scores show it. Without an analytical gradient (`NumGrad = 1`, HLC) there are no scores and only a singular Hessian is recognised; GWMNL does not check it. Leave out one category.
- **A latent variable with one indicator** (hybrid models): no data can tell its loading and the size of its interactions apart. The loading is held, a warning says so, and the output has a table of what the data tell, the effects of one standard deviation of the answer: [How many indicators](Hybrid/README.md#how-many-indicators).
- **`BActive = 0` holds a parameter at its starting value** with every algorithm of the optimizer. Give the starting values yourself: otherwise the parameter is held at whatever value the model starts from.
- **Random numbers.** The draws depend only on `Seed1`. The models put MATLAB's global random stream back after drawing, so data that you simulate in a loop around a model differ between the replications. LC, LCMXL and HLC multiply starting values that they take from simpler models by random numbers from that stream, and LC uses it for the standard errors of the average class probabilities: call `rng` before them for identical results.
- **Starting values** that contain `NaN` or `Inf`, or at which the likelihood is not finite, are the error `<MODEL>:NonFiniteStart`. During the search such points are rejected and counted in `Results.RejectedEvaluations`; a warning says when the optimizer stopped at them.
- **Censored coefficients** (`Dist = 2`, `max(b,0)`): the simulated likelihood has a kink wherever a draw crosses zero, so the observed Hessian usually gives no standard errors (all models change 5 to 3 and say so). Use `HessEstFix = 1` for them.

## What an estimation produces

**On the screen:** the settings, the iterations of the optimizer, the table of estimates with standard errors, significance stars and p-values, the fit statistics, a block that describes the estimation (method, draws, optimizer, gradient, Hessian) with the diagnostics of the Hessian and, for simulated models, of the simulation, and the time taken.

**The returned struct.** All models except GWMNL return these fields, and others of their own:

| Field | Content |
|---|---|
| `bhat`, `std` | estimates and their standard errors, in the order of the parameter vector (first the means of all coefficients, then standard deviations or Cholesky factor, then the other blocks of the table) |
| `ihess`, `hess` | covariance matrix of the estimates and the Hessian it comes from |
| `LL` | log-likelihood at the estimates |
| `exitf`, `output` | exit flag and output structure of the optimizer |
| `stats` | LL, LL of the constants-only model, McFadden's pseudo-R², Ben-Akiva-Lerman's pseudo-R², AIC/n, BIC/n, observations, respondents, parameters. In MDCEV and MMDCEV the LL of the constants-only model and McFadden's pseudo-R² are `NaN`: their likelihood is a density |
| `DetailsA`, `DetailsV`, ... | in most models, the blocks of the table (means, standard deviations, ...): estimate, an unused column, standard error, p-value |
| `R_out` | the whole results table as a cell array, as it is written to the results file |
| `diagnostics` | checks of the Hessian (`MedianSERatioBHHH`, `MinEigHessian`, `MaxAbsGradient`, `MaxNewtonStepSE`, `NNonFiniteSE`, `Identified`) and, in `diagnostics.Simulator`, of the draws (effective draws per respondent, sensitivity of the estimates to the draws), and in `diagnostics.SEBound` whether a standard error is smaller than possible; see [DRAWS.md](DRAWS.md) |
| `EstimOpt`, `OptimOpt`, `INPUT` | the options and the data the model was estimated with |
| `OutputFile`, `OutputLog` | full paths of the results file and of the log (not with `Display = 0`) |

For a lognormal coefficient `bhat` and the table hold the mean and the standard deviation of its logarithm: a p-value of the mean tests whether the median coefficient is 1, not whether the attribute matters. In the hybrid models the rows `Sigma` and `Theta` are logarithms as well ([Hybrid/README.md](Hybrid/README.md)). "LL at constant(s) only" is `Results.MNL0.LL`, a model with one constant for each alternative; HMNL, HMXL and HLC add the constants-only model of the indicators.

**The results file** (`.xlsx`, written without Excel) is `OutputDir\<Model>_results_<ProjectName>.xlsx`, for example `MNL_results_demo.xlsx`, `GMXL_d_results_demo.xlsx` (uncorrelated coefficients) and `GMXL_results_demo.xlsx` (correlated); `MXL_d_results_demo.xlsx` and `MXL_results_demo.xlsx` are those of MXL, with `_spike` after the model for estimated probability masses and `_IS` for the refit of `ImportanceSampling`, also in HMXL (between 26 June and December 2026 the names were `MXL (no correlations)_results_demo.xlsx`, `MXL (with correlations)_results_demo.xlsx`). Its sheets: `Results` (the table, the fit statistics and the description of the estimation), `Script` (the text of the calling script), `Log` (the screen output so far), `Word 2dp` and `Word 4dp` (each estimate with its stars and standard error in one cell, for pasting into a document). MMDCEV writes `Mixed MDCEV_d_results_demo.xlsx` and `Mixed MDCEV_results_demo.xlsx`. GWMNL does not write a results file. With `Display = 0` no table and no file are produced; the struct is returned as usual.

**Several models in one project.** The name of the results file has only the model and `ProjectName`: the same model in WTP space, with other covariates, another number of classes or `FullCov = 2` instead of 1 (HMXL) has the same one. **The file of the previous model is kept**: the new one gets `(1)`, `(2)`, ... in its name, and the last lines of the output name both. Change `EstimOpt.ProjectName` between the models, for example to `demo_WTP`, to see from the name what is in a file, and store the results under different names: `Results.NAME` is replaced. In a loop set `EstimOpt.xlsOverwrite = 1`, or `EstimOpt.Display = 0` for no files. A second run that continues from the first one (see "Interrupted estimations and second runs") and differs from it only in settings of the optimizer replaces the file of the first run and says so; with `EstimOpt.xlsOverwrite = 0`, set by you, both stay.

**The log.** `DataCleanDCE` starts saving the screen output (MATLAB `diary`) to `OutputDir\<calling script>_<date>_<time>.txt` and says so in its first line. An already running diary is kept. `EstimOpt.SaveTxtOutput = 0` switches this off; `EstimOpt.OutputLogFile` names the file.

An estimation ends with the two lines

```
Results saved to: C:\full\path\output\MNL_results_demo.xlsx
Screen output saved to: C:\full\path\output\myscript_20261224_141500.txt
```

(in the MATLAB desktop the paths are links that open the files), and the same paths are returned in `Results.OutputFile` and `Results.OutputLog`. If an existing file was kept or replaced, the line above them names it.

## Checks before reporting a model

1. **Did it converge?** `Results.exitf`: 1 the gradient is below the tolerance; 2, 3, 5 the optimizer stopped on a small step or a small change of the likelihood (look at the next point); 0 the limit of iterations was reached; negative: failed. It is not printed in the table.
2. **Is it a maximum?** `Results.diagnostics`, also at the end of the table: `MinEigHessian` positive, `MaxNewtonStepSE` well below 0.1 (a larger step means that the optimizer stopped before the maximum: rescale attributes in very different units), no `NaN` in `Results.std` of a free parameter, and the ratio of BHHH to Hessian standard errors within 0.8 to 1.25.
3. **Are there enough draws?** (simulated models) "SE / smallest possible" is not below 1 (if it is, the standard errors are not valid and a warning says so); "Respondents <10 draws" and "Shift, other draws"; a fit with another `Seed1`: [DRAWS.md](DRAWS.md).
4. **Is it the best maximum?** Latent class models, hybrid models, and correlated or non-normal coefficients often have several: compare several starting points.
5. **Is it the model you meant?** Read the settings at the top of the output, every warning, and the held parameters in the table (they have no standard error).

Report with each model the type and number of draws, the seed, the log-likelihood, the number of parameters and the Hessian the standard errors come from.

## Running in batch mode and with AI agents

The package does not ask questions, open dialogs or need the desktop, so a script can be run from the command line:

```
matlab -batch "addpath(genpath('C:\path\to\DCE'),genpath('C:\path\to\Tools')); my_estimation"
```

MATLAB ends with exit code 0 when the script finished and with a non-zero code when it stopped with an error. For such runs:

- Set `EstimOpt.OutputDir` and `EstimOpt.ProjectName` yourself. The default folder is `output` next to the script that was started, or in the current folder when there is no script (commands given to `matlab -batch`).
- Take the location of the results from the last lines of the output (`Results saved to:`, `Screen output saved to:`) or from `Results.OutputFile` and `Results.OutputLog`, and the numbers from the returned struct or the results file.
- Do the [checks above](#checks-before-reporting-a-model) in the script, and test `Results.exitf`: a model that did not converge is not an error. HMNL and HMXL return `exitf = -999` and `Results.OptimizationError`, without standard errors and without a results file, when the optimizer stopped with an error after a first valid evaluation.
- Errors and most warnings have identifiers (`DCE:Data:...`, `DCE:UnknownOption`, `<MODEL>:NonFiniteStart`, ...); the list is in section D of the [CHANGELOG](CHANGELOG.md#d-new-errors-warnings-and-messages). Printed warnings start with `WARNING:`. Run a new script once with `Display = 1`: the check of the option names is silent with 0.
- Some likelihoods and post-estimation steps use `parfor` (GMXL, LC, LCMXL, HLC, HMNL, HMXL). With MATLAB's default preference a parallel pool is then started automatically, which takes time and memory; open the pool you want beforehand, or switch the preference off (`ps = parallel.Settings; ps.Pool.AutoCreate = false;`, a saved preference).
- MXL, the hybrid models and MDCEV/MMDCEV choose between CPU and GPU themselves (`EstimOpt.GPU = 'auto'`); `EstimOpt.GPU = 'cpu'` keeps them on the CPU.
- To go on with an estimation that was interrupted in the same session, set `EstimOpt.UseBackup = 1`; after the end of a session `B_backup` is gone. A run that is repeated writes new results files next to the old ones: take the names from `Results.OutputFile`, or set `EstimOpt.xlsOverwrite = 1`.

[AGENTS.md](AGENTS.md) has the rules for AI coding agents (Claude Code, Codex and others) that estimate models with the package or change its code.

## Tests

```matlab
addpath('C:\path\to\DCE\tests');   % Tools must be on the path, or in a folder Tools next to DCE
run_DCE_tests                      % the fast tests
run_DCE_tests('all')               % the fast and the slow tests
run_DCE_tests('list')              % every test with its group
run_DCE_tests('mxl')               % the tests with 'mxl' in the name
```

or `matlab -batch "addpath('C:\path\to\DCE\tests'); run_DCE_tests"`, which ends with exit code 1 when a test fails. Each test prints `PASS` or `FAIL` with its time, and a summary follows. The fast tests (53) take 35 minutes or more together on three threads, depending on what else the computer is doing, the slow ones (5) from two minutes to more than a quarter of an hour each. Twelve more tests compare with earlier versions of the code, need a GPU or need saved results that are not in the repository; `run_DCE_tests('list')` names them with the reason, and their headers and the validation notes say how to run them. The tests check numerical paths and options on small synthetic data and on the demo data, not the statistical adequacy of a model.

## More documentation

- [DRAWS.md](DRAWS.md): simulation draws, their defaults, the diagnostics and how to reproduce older results.
- [CHANGELOG.md](CHANGELOG.md): which earlier results should be estimated again or recomputed (tables A and B), and what changed in each model.
- [Hybrid/README.md](Hybrid/README.md), [Hybrid/ESTIMATION.md](Hybrid/ESTIMATION.md), [Hybrid/VALIDATION.md](Hybrid/VALIDATION.md): hybrid models (HMXL, HMNL, MIMIC, HLC): options, how to estimate them reliably, validation and benchmarks.
- [VCE/README.md](VCE/README.md), [VCE/VALIDATION.md](VCE/VALIDATION.md): MDCEV and MMDCEV.
- `DCE_demo/DCE Manual & Walkthrough.pdf`: a walkthrough of the demo from 2022. Where it differs from this file or from the headers of the models, they are right.
- [DCE_demo/example_output](DCE_demo/example_output): the results files of the demo.
- [AGENTS.md](AGENTS.md): rules for AI coding agents.

## Recent changes worth knowing

Scrambled Sobol defaults use skip 0, 1024 draws and respondent-specific nested
randomizations. Explicit draw counts remain unchanged. Update DCE and Tools
together; see [draw settings and historical replication](DRAWS.md).
MXL and HMXL can be estimated once more [with draws made for each respondent](DRAWS.md#importance-sampling-after-mxl) (`EstimOpt.ImportanceSampling = 1`): use it for the models that you report, above all with correlated coefficients, when few draws count for some respondents, and when the output says that standard errors are smaller than possible. [How many draws](DRAWS.md#choosing-a-draw-budget) says what to do in other models.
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

Czajkowski, M., & Budziński, W. (2027). *DCE: models for discrete choice experiments in MATLAB* (Version v1.4.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25133496](https://doi.org/10.5281/zenodo.25133496)

Give the version you used and the year of its release. The DOI above covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. If you used code between releases, give the commit permalink. Source code: [czaj/DCE](https://github.com/czaj/DCE).

- **Simulated maximum likelihood: assessing draw sequences and simulation error.** Czajkowski & Budziński (2019). [Simulation error in maximum likelihood estimation of discrete choice models](https://doi.org/10.1016/j.jocm.2019.04.003).

- **Hybrid choice models: measurement bias and endogenous indicators.** Budziński & Czajkowski (2022). [Endogeneity and Measurement Bias of the Indicator Variables in Hybrid Choice Models: A Monte Carlo Investigation](https://doi.org/10.1007/s10640-022-00702-0).

- **Geographically weighted choice models.** Budziński et al. (2018). [Using Geographically Weighted Choice Models to Account for the Spatial Heterogeneity of Preferences](https://doi.org/10.1111/1477-9552.12260).

- **Multiple discrete–continuous extreme value models (MDCEV).** Bhat (2008). [The multiple discrete-continuous extreme value (MDCEV) model: Role of utility function parameters, identification considerations, and model extensions](https://doi.org/10.1016/j.trb.2007.06.002).

- **Public forest management data used in the DCE demonstration.** Czajkowski et al. (2016). [Preference and WTP stability for public forest management](https://doi.org/10.1016/j.forpol.2016.06.027).

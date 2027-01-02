# Changelog

## Unreleased

Update DCE together with Tools.

- **MIMIC, HMNL, HMXL and HLC with a latent variable that has one indicator: a loading that no data can tell is held**, with the warning `<MODEL>:OneIndicator` (`EstimOpt.IndicatorReliability`,
  by default 0.5, which is a loading of 1 for an ordered indicator). Until now it was estimated, and because the noise of the draws looks like information the output showed a loading and interactions with
  small standard errors that depended on the starting values and the draws. **Check earlier HMXL results with such a latent variable** and no covariates in `Xstr`, when it enters one coefficient or the coefficients
  are correlated (`FullCov = 1`): the log-likelihood and the signs of the interactions are right; of the sizes only the products `g*l/sqrt(1+l^2)` can be used, the effects of one standard deviation of the answer
  (`l/sqrt(l^2+sigma^2)` for an OLS indicator).
  `IndicatorReliability = 0` estimates as before. Parameters that no data can tell for other reasons get the warning `<MODEL>:NotIdentified`. Why, and what to report:
  [Hybrid/README.md](Hybrid/README.md#how-many-indicators). `Results.Identification` has the details. Test: `tests/test_hybrid_identification.m`.
- **New table `Effects of one SD of the answer` in the output of HMNL and HMXL**, also with importance sampling, for every latent variable with one indicator: by how much a coefficient is higher among
  respondents whose answer is one standard deviation higher, with standard errors (`Results.AnswerEffects`). It does not depend on the assumed reliability. The row `One indicator` has the factor between
  the interactions and these effects, calculated from the estimates; in HLC it turns the effects on the classes into those of one standard deviation of the answer.

## 1.4.0 (2 January 2027)

Update DCE together with Tools 1.4.0.

- **MXL and HMXL with `FullCov = 1`: a check before the estimation whether the data are enough for the correlations** (`EstimOpt.CorrelationCheck = 1`,
  the default). It makes a rough estimate of the covariance matrix of the coefficients from the choices (`MXL/mxl_fast_estimate.m`, a few seconds) and counts the
  directions in it that the choices leave undetermined. When there are too many, a warning says so before the estimation begins, and names the coefficients whose
  correlations the data can probably determine. The model is estimated as specified all the same; with `CorrelationCheck = 2` the other correlations are left
  out, 0 turns the check off. The result is in `Results.CorrelationCheck` and in the row `Correlation check` of the results file. `mxl_correlation_check` can also be called
  directly when a survey is planned, with the attributes and assumed means and standard deviations. How it works, and how often it was right in simulated data:
  [DRAWS.md](DRAWS.md#before-correlated-coefficients). Test: `tests/test_mxl_correlation_check.m`.
- **New option `EstimOpt.Correlated`: correlations among some of the random coefficients only** (MXL and HMXL with `FullCov = 1`). `EstimOpt.Correlated = [1 2 5]`
  correlates these three with each other; the other random coefficients are independent. It works with ordinary draws and with importance sampling. Until
  now this needed starting values and `BActive` for the elements of the Cholesky factor.
- **MXL with `ImportanceSampling = 1` and correlated coefficients: fewer models without any standard error.** The estimation can end at a point where the likelihood is
  nearly flat in one direction of the covariance matrix and its curvature there is a little below zero. Until now nothing had a standard error then. Now the likelihood is
  calculated along this direction. If it rises by 0.5 or more, the estimation goes on from the higher point. If not, the data do not determine the direction, and only the parameters
  that depend on it have no standard error (row `Weakly determined`). Other results do not change.
- HMXL with `ImportanceSampling = 1` and without `INPUT.Xstr` (no variables that explain the latent variables) could stop with the error `Replication factors must be a row
  vector of integers or integer scalars`, in 1.2.0 and 1.3.0. Estimates from models that did not stop are not affected.
- HMXL with `FullCov = 1` starts from the standard deviations in the results of `HMXL_d`; before, from their squares. The likelihood was right, but the
  optimizer had further to go, and it can now end in another local maximum.

## 1.3.0 (1 January 2027)

Update DCE together with Tools 1.3.0.

- **MXL: `EstimOpt.ImportanceSampling = 1` is now the importance sampling of HMXL.** The model is estimated once more, from the first estimates, with
  draws made for each respondent. It works with constant, normal and lognormal coefficients, independent or correlated, with covariates
  of the means and of the scale, weights, missing answers, parameters held by `BActive` and in WTP space; before, 1 was for independent random
  coefficients only, without covariates, constant or held parameters and partly missing choice sets. `Results.IS` has the fields of `Results` and a
  results file of its own. `ISNRep` has to be a multiple of 4, and `ISNRepMax` limits the mean number of draws of a set. A parameter whose variance comes
  by more than a tenth from directions that the data do not determine has no standard error, nor have the moments of a lognormal coefficient that depend on
  it (`EffectiveMoments = 1`). How it works, when to use it, what it reports: [DRAWS.md](DRAWS.md#importance-sampling-after-mxl). Tests:
  `tests/test_mxl_is_respondent.m`, `tests/bench_mxl_importance_sampling.m`.
- **The method that 1 (`'adaptive'`) was until now is called `'diagonal'`. It and `'fixed'` can give wrong results when a standard deviation is close to
  zero.** Within a round the coefficient values are fixed; when the distribution of a coefficient gets narrow, only a few of them count, the likelihood can
  gain from the noise, the standard deviation shrinks further, and its standard error and that of the mean of the same coefficient come out too small,
  sometimes by a factor of a hundred or more. In 40 simulated data sets with six coefficients, two of them with a standard deviation of zero, `'diagonal'`
  gave no estimates in 7, and in the other 33 the 95% intervals of the means of these two contained the true value in 14 of 66 cases (the new method: 77 of
  80). `'fixed'` was not in this study; in two other data sets its standard errors go down to 4% and 14% of the reference. Look at the standard
  deviations in `Results.IS`: where one of them is a small part of that in the ordinary results, estimate the model again with `ImportanceSampling = 1`.
- **HMXL with `ImportanceSampling = 1`:** respondents of whose draws fewer than a tenth count get their proposals from Markov chains
  (`Hybrid/hybrid_is_chains.m`); before, they could stay with draws that miss their posterior, with a likelihood that is too low. With correlated
  coefficients the estimation begins with steps of the EM algorithm. Directions in the covariance matrix whose curvature is not told from its simulation error
  no longer leave the whole model without standard errors: only the parameters that depend on them have none (row `Weakly determined`, `Results.IS.Weak`,
  instead of `Not determined` and `Results.IS.Flat`). Where many more draws are needed, the last steps are Newton steps with up to 128 sets of draws. A model
  counts as settled only when the last maximization has converged. Standard deviations held by the user are no longer listed under `Random part at zero`. The
  progress lines show the time.
- **MXL: the draws of every respondent are aligned with his or her choices** (`EstimOpt.AlignDraws = 1`, the default with `Draws = 6`,
  `SobolLayout = 'respondent'` and 7 or more random coefficients). The first Sobol dimensions are turned towards the directions on which the choices of the
  respondent depend most. The model stays the same and the simulation error of the estimates gets smaller, on average by 7 to 11% with 7 to 10 random
  coefficients and by 17% with 20 (one Newton step from the true parameters in simulated data; worse in 17 of 90 data sets). It takes about a second for
  2000 respondents and 20 coefficients. Results of such models with the default settings therefore differ a little from those of 1.2.0, as with another
  seed: `AlignDraws = 0` gives the earlier ones. [DRAWS.md](DRAWS.md#aligned-draws-in-mxl), `MXL/mxl_align_draws.m`, test
  `tests/test_mxl_align_draws.m`. Tools 1.3.0 know the name of the option
  (`startFromBackup` treats it like `Draws`); the results with Tools 1.2.0 are the same.
- **MXL with `EffectiveMoments = 1` (off by default): the standard errors of the mean and of the standard deviation of a lognormal coefficient were
  too large**, and their p-values with them, since 15 March 2017 (e76483a); until 14 September 2017 (bf0ab0a) in every MXL with a lognormal
  coefficient. The mean and the standard deviation themselves are right. For the cost in the demo (789 respondents, `NSdSim = 1e4`) the standard
  error of the standard deviation was 8 to 11% too large and that of the mean about 2%; with standard errors of the parameters 2.5 times smaller, as
  in a larger sample, 44% and 11%. With fewer draws (`NSdSim`) the error is larger. The standard errors are now the standard deviations of the two
  formulas, `exp(b+s^2/2)` and `exp(b+s^2/2)*sqrt(exp(s^2)-1)`, over the `NSdSim` draws of the parameters. In every such draw the moments were
  calculated from `NSdSim` simulated coefficients, whose own variance was added to that of the estimates. To recompute, call the model again with
  `Results.<NAME>.b0` set to the saved `bhat`. Only the table and columns 1 and 3 of `Results.DistStats_Std` change: `DistStats_Coef`,
  `DistStats_Q025`, `DistStats_Q975` and the effects of the covariates are still simulated and are the same. A lognormal coefficient that is held
  (`BActive`) has no standard errors here either (before, they were those of the simulation). Test: the part `'moments'` of
  `tests/test_mxl_options.m`.

## 1.2.0 (31 December 2026)

Update DCE together with Tools 1.2.0.

- **HMXL: importance sampling** (`EstimOpt.ImportanceSampling = 1`). After the ordinary estimation the model is estimated once more, from the
  first estimates, with draws made for each respondent, around the posterior distribution of his or her coefficients and latent variables.
  `Results.IS` has the estimates, standard errors, a table and a results file of their own (`HMXL_d_IS_results_...`); the ordinary results are
  unchanged. Use it when few draws count for some respondents or when standard errors are smaller than possible (next point): in such models they
  can be several times too small. Options `ISNRep`, `ISNRepMax` and `ISSeed`; `Dist` -1, 0 and 1, `FullCov` 0 and 1. With correlated coefficients
  the elements of the covariance factor that the data do not determine, because one coefficient hardly varies, are kept without standard errors (row
  `Not determined`); the standard deviations and the other parameters have theirs. Standard deviations that the data do not tell from zero are kept
  without standard errors as well (row `Random part at zero`). How it works and what it reports:
  [DRAWS.md](DRAWS.md#importance-sampling-after-hmxl). New errors and warnings: `HMXL:ISSpecification` (settings that it does not support, before
  the estimation), `HMXL:ISFit` (the second estimation failed; the ordinary results are returned), `HMXL:ISDrawSensitivity` (more draws are needed)
  and `HMXL:ISNotSettled` (the estimates are not final). In 200 simulated data sets with a large standard deviation of the scale the 95% confidence
  intervals contain the true values in 94 to 96% of the cases, those from 1024 ordinary draws in 77 to 85%. Test:
  `tests/test_hmxl_importance_sampling.m`; the simulated data sets: `tests/bench_hmxl_importance_sampling.m`.
- **Standard errors that are smaller than possible** (MXL, GMXL, LCMXL, HMXL, HMNL, MIMIC). The mean of a normal coefficient with standard
  deviation SD cannot have a standard error below SD/√N with N respondents. The models now compare the standard errors with this bound (and those of
  the structural equations of the hybrid models with a similar one): the block of diagnostics at the end of the table has the new row
  `SE / smallest possible`, `Results.diagnostics.SEBound` has the ratio of every parameter, and the warning `dceSEBound:TooSmall` is given when one is
  below the bound. The draws are then too few for the model: its standard errors and significance stars are not valid, and the estimates may be at a
  false maximum. The estimates and standard errors themselves do not change. To check a stored result: `dceSEBound(R,R.EstimOpt,R.INPUT.W,'MXL')`,
  and in the hybrid models with `R.INPUT.Xstr` as the fifth argument (Tools, with the test `tests/test_se_bound.m`). See
  [DRAWS.md](DRAWS.md#reading-the-diagnostics). These models need the function `dceSEBound` of Tools: with an older Tools they stop at once, with the
  error `DCE:ToolsVersion`.
- **MNL with `Xm` that describe the respondent (gender, age), in WTP-space or with `NLTVariables`, has to be estimated again when it was
  estimated with a version from 5 September 2022 (e867667) to 8 July 2026 (7dd3ecd).** Most respondents had the covariates of others. This was
  corrected on 27 August 2026 (984f68e), but this file did not say so. See the first line of MNL in
  [table A](#a-results-that-should-be-estimated-again) and [section C](#mnl) of version 1.1.0, which says how to recognise a saved result.
  The code is unchanged.
- Regression tests: the part `'respondent'` of `tests/test_mnl_options.m` compares MNL in WTP-space with the same model in preference
  space, and the part `'estimate'` of `tests/test_mnl_transformations.m` compares the log-likelihood with a direct computation. Both fail
  when the step that takes one row of `Xm` for each respondent is left out.

## 1.1.0 (26 December 2026)

This section covers the changes since 2 October 2026, among them an audit of the whole
package in December 2026. Versions 1.0.0 and 1.0.1 are of 12 December 2026: they have the
defects listed here that were not corrected before that day. **To find out whether a stored result is affected, look for its
model in the tables A and B**: a line applies only if every part of its condition holds.
In the checks of the audit all other settings gave the results they gave before, except
that models whose starting values were corrected (section C) can end at another local
maximum.
Update DCE and [Tools](https://github.com/czaj/Tools) together.

- [Changed defaults and file names](#changed-defaults-and-file-names)
- [A. Results that should be estimated again](#a-results-that-should-be-estimated-again)
- [B. Standard errors and reported numbers to recompute](#b-standard-errors-and-reported-numbers-to-recompute)
- [C. What was corrected or added, by model](#c-what-was-corrected-or-added-by-model)
- [D. New errors, warnings and messages](#d-new-errors-warnings-and-messages)
- [E. Documentation and tests](#e-documentation-and-tests)

### Changed defaults and file names

Since 25 December 2026. **With the same starting values the estimates are the same**, bit for bit in the checks. Scripts run as before, with the
exceptions named below.

| | Until then | Now | The old behaviour |
|---|---|---|---|
| **Standard errors**: `HessEstFix`, when you do not set it | 0, the Hessian that the optimizer returns | 5, the observed Hessian calculated at the solution by central differences: of the analytical gradient or, where a model has none (HLC, `Dist` 3, 5 to 7 in MXL, ...), of the log-likelihood (`hessianFromValues` in Tools) | `EstimOpt.HessEstFix = 0` |
| **Results files**, when there is a file of the same name | it was replaced without a word | it is kept, and the new file gets `(1)`, `(2)`, ... | `EstimOpt.xlsOverwrite = 1` |
| **Starting values**: what an earlier estimation has left in the global `B_backup` | every model with as many parameters started from it | not used, and a line says so, except in a second run of the same model | `EstimOpt.UseBackup = 1` |
| **Names** of the results files of MXL | `MXL (no correlations)_results_<project>.xlsx` and three more | `MXL_d_results_<project>.xlsx`, ... (table below) | `EstimOpt.OutputFilePrefix` sets the whole name |
| **Weights** in the BHHH matrix (`HessEstFix` 1 and 2) | squared | once, see table B | |

**Standard errors.** With the default algorithm (quasi-newton) and an analytical gradient they are the same as before to six digits. They are
different where table B says that the old ones were wrong, with a trust-region algorithm and `OptimOpt.Hessian = 'user-supplied'`, which
gave BHHH standard errors, and in models without an analytical gradient: the differences of the log-likelihood are now those of `hessianFromValues` (Tools), whose
steps follow its curvature, whatever the units of the variables (table B); the output names the function. The Hessian takes two evaluations of the gradient for each parameter, one more than
before (for MXL with 12 parameters on the demo data 14 s), or about K²+4K evaluations of the log-likelihood for K parameters. When these have a
negative curvature, and always with `Dist = 2`, whose likelihood has kinks, the model takes the numerical Hessian and says so. `HessEstFix = 3`, the numerical Hessian with extrapolation, is the slow
and more exact alternative in these models: about 2300 evaluations for 12 parameters, 4000 for 17, 9000 for 28.

**Starting values from `B_backup`.** Every iteration of every estimation is still kept there. What is used, and when (`help startFromBackup`, README, "Interrupted estimations and second runs"):

- Values that you put there are used as before: `B_backup = [0.16;0.49;0.61]`, `B_backup = Results.MXL_d.bhat` or a changed copy of
  what was in it. `Results.<NAME>.b0` comes first.
- The same model estimated twice in a row on the same data, for example with trust-region and then with quasi-newton: the second run
  continues from the first one as before, if `Results` with the first run is passed on (`Results.MXL_d = MXL(INPUT,Results,...)`). The
  output says `This run continues from the previous run of the same model: ...`. The optimizer, the draws, the standard errors and the
  output may be different, but not the data or the specification.
- In every other case the values stay where they are, and the output says that they would fit and how to use them. The starting values of a
  model, and with several maxima its solution, no longer depend on what was estimated before it in the session.
- **A script needs `EstimOpt.UseBackup = 1` when it catches an error and calls the model again to go on from the last iteration ("catch,
  try again with the last B_backup").** So does everybody who goes on after an interruption, and a script that estimates MDCEV twice
  with three arguments (`MDCEV(INPUT,EstimOpt,OptimOpt)`), because no results are passed on. `EstimOpt.UseBackup = 0` never uses what an
  estimation has left.

**Results files.** The last lines of the output name the file that was written and the one that was kept; `Results.OutputFile` has the new
name. In a loop set `EstimOpt.xlsOverwrite = 1`, or `EstimOpt.Display = 0` for no files at all. One file is still replaced without a request:
that of the previous stage, when a second run only continues the first one with other settings of the optimizer (algorithm, tolerances, limits,
`Display`). The output says `This run replaces the file of the previous stage: ...`; `EstimOpt.xlsOverwrite = 0`, set by you, keeps it, too.
When the draws, the seed, `HessEstFix`, `RobustStd` or any other option differs, both files stay. The text log is never replaced, also one that
you name with `EstimOpt.OutputLogFile`.

Scripts that read the results files of MXL by name have to look for the new names:

| MXL with | 26 June to 25 December 2026 | now; the first two also before 26 June 2026 |
|---|---|---|
| `FullCov = 0` | `MXL (no correlations)_results_<project>.xlsx` | `MXL_d_results_<project>.xlsx` |
| `FullCov = 1` | `MXL (with correlations)_results_<project>.xlsx` | `MXL_results_<project>.xlsx` |
| `Spike` (probability masses) | `MXL (no correlations, probability masses)_...`, `MXL (with correlations, probability masses)_...` | `MXL_d_spike_...`, `MXL_spike_...` |
| `ImportanceSampling`, the refit | `MXL IS (underlying means and SDs)_...` | `MXL_d_IS_...`, `MXL_IS_...` |

The title in the table is the same as before ("MXL (no correlations) in preference-space").

### A. Results that should be estimated again

"Since" is the date of the public version that brought the defect ("first version": 2 November 2015; "not dated": not
traced). The last column has the largest effects seen in the examples that were run, mostly simulated data; other data can
differ. "Points" are log-likelihood points between the solution that was reported and the right one. "Not with
`NumGrad = 1`": results obtained with a numerical gradient are right.

| Model | Affected results | Since | Effect |
|---|---|---|---|
| **GMXL** | every model with quasi-random draws: `Draws` 3 to 7, **the default 6 included** | 6 March 2017 | the scale term was log-uniform instead of log-normal: `tau` 3 to 5 times too large and not convertible, coefficients up to 25% too small; WTP off by up to 5% with normal coefficients, by up to 17% (simulated) and 36% (demo data) with a lognormal cost |
| GMXL | Halton draws, `Draws` 3 and 4, above all when `NRep` is divisible by the prime number that belongs to the scale term: 5 for two attributes, 7 for three, 11 for four, 13 for five, ... Such results are also in the line above | first version | the scale was divided by its mean over the respondents separately for each draw number, but in a Halton sequence the draws of the respondents with the same number are then nearly equal, so that the heterogeneity was divided out and `tau` grew without need: 70.2 instead of 0.8 with two attributes and `NRep = 1000`; 0.78 with 1001. Sobol draws, the default, are not affected |
| GMXL | `Draws = 5` | 27 October 2026 | the same draws for all respondents: no scale heterogeneity, `tau` stays at its starting value |
| GMXL | choice tasks of a respondent with different numbers of available alternatives | February 2016 | alternatives of different tasks were mixed (LL -144.75 instead of -136.83 at the same parameters), or the model stopped |
| GMXL | `Dist = -1` with `Draws` 1 or 2, or with `FullCov = 1` unless started from an MXL with the same `Dist` | first version | the "constant" stayed random |
| GMXL | `Xs` that vary within a respondent, between choice tasks or alternatives; not with `NumGrad = 1` | May 2016 | up to 2.8 points; effect of `Xs` 0.13 to 0.41 instead of 0.29 to 0.47 |
| GMXL | `Dist = 5` (Weibull) in one model with a constant, which was zero, or with `Dist` 1 or 2, which made it normal | not dated | LL off by 1.8 at the same parameters |
| GMXL | a lognormal coefficient (`Dist = 1`) together with `Gamma0` above 0 (type I, or gamma estimated). Not with the default `Gamma0 = 0` | first version | the scale multiplied the logarithm of the coefficient instead of the coefficient, so that the results depended on the units of the attribute. On simulated data (`tau` 0.7, cost coefficient 0.05 per euro) type I gave `tau` 0.06 with the cost in euros and 0.53 with the same cost in hundreds of euros, log-likelihoods 3.1 points apart; now 0.61 and the same log-likelihood |
| GMXL | a lognormal coefficient with an MNL coefficient in the hundreds (a cost in thousands), started from MNL results (no MXL_d in `Results`) | first version | up to 73 points in 6 of 12 samples with a coefficient of 400 to 900; none with one of 10 to 30 |
| **MNL** | **`Xm` that do not vary within any respondent (gender, age), in WTP-space, or with `NLTVariables` in either space**; also with `NumGrad = 1`. Not in preference space without `NLTVariables`, and not when at least one `Xm` varies between the choice tasks or alternatives of a respondent. How to recognise a saved result: [section C](#mnl) | 5 September 2022 (e867667) to 8 July 2026 (7dd3ecd), corrected on 27 August 2026 (984f68e) | most respondents had the covariates of others, without a warning: other coefficients, standard errors and log-likelihood. In one application -9014.81 instead of -8817.05, and an interaction of -1.22 (s.e. 0.83) instead of -3.00*** (0.69) |
| MNL | `Xs` with `SCEXP = 0`, or `Xs` that vary between the alternatives of a task; not with `NumGrad = 1` | March 2017 | up to 1.0 and 3.6 points |
| MNL | `Xs` in WTP-space with `Xm` that vary between alternatives; not with `NumGrad = 1` | 6 July 2026 | up to 0.03 points, 0.2 standard errors |
| MNL | `NLTVariables` with `Xm`; not with `NumGrad = 1` or with `Xs` | April 2016; `Xm` that vary within a respondent: 6 July 2026 | 71 and 148 points with task-level `Xm` in preference space, else up to 0.26 |
| MNL | `ExpB` with a parameter held by `BActive` | January 2017 | the held parameter was estimated (0.87 instead of 0.3) |
| **MXL** | `Dist = 5` (sinh-arcsinh) | March 2017 | the parameters did not describe the estimated distribution |
| MXL | `Dist` 4 or 9 to 17; not with `NumGrad = 1` | September 2021 (`FullCov = 1`: not dated) | up to 45 points, with `FullCov = 1` up to 120 |
| MXL | `NLTVariables` with `Xs`; not with `NumGrad = 1` | February 2016 | up to 1.0 point; 25 to 60 with `FullCov = 1` started from MNL |
| MXL | `Xs` that vary between the alternatives of a task, with `Dist` 4, 9 to 17 or `NLTVariables`; not with `NumGrad = 1` | March 2017 | up to 4.2 points |
| MXL | a lognormal coefficient with an MNL coefficient well above 1 in absolute value (a cost in small units, a WTP in large ones), without starting values of your own; also HMXL and MXL with `FullCov = 1` that started from such a model | 8 March 2016, milder before | the standard deviation of the logarithm started at the size of the coefficient. With a cost coefficient of about 12, 31 to 89 points too low in 10 of 12 samples, in WTP-space 95 to 157 in all 12, with exit flags 2 and 5. To check, estimate again with the attribute divided or multiplied by a constant so that its coefficient is about 1: the log-likelihood has to be the same |
| MXL | `ConstVarActive = 1` with zeros in `BActive` | first version | these parameters were forced to zero instead of staying at their starting values |
| MXL | `ApproxHess = 0` with `FullCov = 0`, all coefficients normal, preference space, no covariates, weights or missing data | March 2016 | stopped 15 to 84 points early from bad starting values |
| MXL | a coefficient close to 1000 in absolute value (`EstimOpt.MaxAbsB`) | 26 June 2026 | stopped at the limit: 985 instead of 1200, 4.1 points |
| MXL | the refit `Results.IS` of `ImportanceSampling = 'fixed'` after `Draws = 5` | 18 November 2026 | LL -589.6 instead of -626.6, standard deviations 0.90 instead of 0.57 |
| **LML** | choice tasks of a respondent with different numbers of available alternatives | August 2018 | as in GMXL |
| LML | no `EstimOpt.Bounds` given and: `FullCov = 1` without MXL or MXL_d results at hand; or MXL results of the other space (preference, WTP); or MXL results with a lognormal coefficient; or `BActive`; or, without MXL results of the same data at hand, `INPUT.Xm`, `INPUT.Xs` or `NLTVariables` | November 2017 | wrong default bounds: [1.26 2.36] instead of [-0.78 3.63], 10.6 points. Compare the bounds in the output with mean +/- 2 standard deviations of the MXL_d |
| **GWMNL** | WTP-space with `BandSearch = 1` | June 2018 | the bandwidth minimised a wrong criterion |
| GWMNL | WTP-space with the default `StartMatFull = 0`, also with a given bandwidth or with `BStrap`, when the cost coefficient of a local model is close to zero or negative (few respondents within the bandwidth). To check: nearly the same huge WTP in many neighbouring places, or `Results.LL3` below that of the model in preference space | June 2018 | every place after such a one started from its estimates and stopped there: WTP of 1e4 to 1e6 with exit flag 1 or 2, up to 57 points of the weighted log-likelihood of a local model |
| GWMNL | `BandSearch = 1` with an attribute without effect on the likelihood (0 for everybody) | June 2018 | the bandwidth was arbitrary: 1.27 instead of 0.20 |
| GWMNL | `INPUT.Crds2` without one row for each respondent | June 2018 | the additional weights were left out |
| **LC** | `Xs` with `BActiveClass` | August 2016 | another function was maximised: 9 to 49 points |
| LC | `Xs` that vary between the alternatives of a task, complete data; not with `NumGrad = 1` | August 2016 | 2.0 and 4.6 points |
| LC | `BActive` together with `BActiveClass` | first version | the held parameter was estimated (0.50 became 0.92) |
| LC | `EM = 1` with `BActive`, and either `EMPolishMaxIter` or trust-region with the Hessian of the optimizer | March 2025 | other coefficients were held as well, or the held one moved |
| **LCMXL** | `Dist` 3 to 7 | first version | these distributions did not exist in LCMXL: the coefficient was mean + sd*u with uniform u, or normal with `Draws = 1` |
| LCMXL | `Dist = 2` with different numbers of available alternatives in the tasks of a respondent | `Draws = 1`: June 2026, others: 23 December 2026 | 55 to 80 points |
| LCMXL | `Dist = 2` with `Draws = 1` and a lognormal coefficient in the same class, results from before June 2026 | first version | the coefficient was normal, not censored at zero |
| LCMXL | `Dist = -1` with `Draws` 1 or 2, or with `FullCov = 1` and loadings of the constant in the given `b0` | first version | the "constant" was random: 0.1 to 0.4 points |
| LC, LCMXL | `Xc` that does not hold the respondent's own values (but zeros, for example) in the rows of an unanswered first choice task | first version | 1 point at the same parameters |
| **HLC** | WTP-space, started from HMNL results (no `b0`, no MIMIC results) | first version | 65 to 67 points with a cost coefficient of about 0.01, none with one near 1; mostly with an exit flag that reports convergence |
| **HMNL, HMXL, MIMIC** | a parameter left out through `LVMatrix` or `StrMatrix`, without starting values of your own, **that is not 0 in `Results.bhat`** (it has no standard error) | `StrMatrix` April 2016, `LVMatrix` April 2017 | it was held at a starting value; after the unrestricted model in the same session at its estimate, so that the "restricted" model was the unrestricted one (5 to 7 points, the test of the restriction gives 0) |
| HMNL, HMXL | `LVMatrix`: HMNL with `Xm`; HMXL with `Xm` or with `FullCov` 1 or 2 | 12 April 2017 to 27 October 2026 | other parameters were held (effects of `Xm`, Cholesky elements) and the interactions meant to be left out were estimated: they have standard errors in the table |
| HMXL | `FullCov = 2`, one latent variable, only OLS indicators, analytical gradient | 23 March 2018 to 22 October 2026 | wrong gradient of the covariances between the coefficients and the latent variable: 0.7 to 2.7 points, another parameter off by 0.5 to 3.2 standard errors, no standard errors for these covariances |
| HMXL | `StrMatrix` with `FullCov = 2` | April 2016 | another parameter was held (with one latent variable the first of the measurement equations), the covariate stayed in the model |
| MIMIC | `StrMatrix` as one column or of a wrong size | April 2016 | ignored: the unrestricted model |
| HMNL, HMXL, MIMIC | `Xstr`, `Xmea` or `Xmea_exp` that do not hold the respondent's own values (but zeros, for example) in the rows of an unanswered first choice task; OLS and count indicators (others stopped) | first version | 0.6 to 5.6 points at the same parameters |
| HMNL, HMXL, MIMIC | `NaN` in `Xmea` in the rows of any unanswered choice task; OLS and ordered indicators (others stopped) | 26 June 2026 | the indicator was dropped for these respondents. In HLC (since the first version, `NaN` in the first task) too: right, but less precise |
| HMNL, HMXL, MIMIC | an indicator of type MNL with codes other than 1, 2, ..., C, when the first choice task of some respondents is unanswered | 26 June 2026 | mostly a stop; otherwise wrong categories |
| HMXL | `Dist = -1` with `FullCov` 1 or 2, started from a model in which that coefficient was random | not dated | it stayed random |
| HMNL, HMXL | `Dist` 3 to 7, or any code other than -1, 0, 1, 2 | not dated | these are results of `Dist = 0` |
| MIMIC, HMNL | `Draws = 5` without starting values of your own (HMNL: started from MNL results) | 27 October 2026 | the model without latent variables: loadings of 0.0000, no standard errors |
| MIMIC, HMNL, HMXL, HLC | `EstimOpt.MeaExpMatrix` given as a matrix (covariates x indicators), as the manual says | not dated | the covariates entered other measurement equations than asked for. It is a vector with one 0 or 1 for each indicator |
| MIMIC, HMNL, HMXL, HLC | negative binomial and zero-inflated negative binomial indicators (`MeaSpecMatrix` 4, 6) with `RealMin = 1` (HLC: any `RealMin`), when theta plus the largest count is above 171.6; to check: exp of the row `Theta`, or a log-likelihood of about -708 per respondent | results from before 22 October 2026; later only with `Dist = 2` or `HybridBlockSize = 0` | the likelihood was wrong there |
| HMNL, HMXL, MIMIC, HLC | numeric codes (such as -99) for missing answers in `Xmea`, marked in `EstimOpt.MissingIndMea`, when the data had respondents without any answered choice task | not dated | the codes entered as answers: LL -951.76 instead of -236.05 |
| **MDCEV, MMDCEV** | MDCEV without starting values of your own on quantities in the tens and more (minutes, grams, money), and MMDCEV started from it. **How to see it: a very large scale, very large negative alphas, no or few standard errors** | November 2021 | the optimizer stopped far from the maximum with exit flag 1, or with an error. Simulated data: wrong in all samples with quantities of about 30 and more in the alpha profile (up to 200 points at 100, 1100 at 1000) and of 1000 in the gamma and mixed profiles; right in all samples with smaller quantities. Estimate again from the output of the DataClean function, without old results in `Results.MDCEV`, `MMDCEV_d` or `MMDCEV`: their `b0_old` would be the starting values again |
| MDCEV, MMDCEV | `EstimOpt.Profile = 2` or `EstimOpt.Draws` set before `DataCleanDCE_MDCEV` or `DataCleanVCE` | not dated | replaced by the default without a message: alpha instead of gamma profile |
| MDCEV, MMDCEV | a parameter held by `BActive` with `OptimOpt.GradObj = 'off'`, or with trust-region without a user-supplied Hessian | not dated | it moved (scale 1 became 0.80, 9 points) and was still shown as held |
| MMDCEV | `FullCov = 1` with a fixed coefficient (`Dist = -1`) and non-zero loadings of it in the given `b0` | not dated | the coefficient was random: 0.7 points |
| **All others** | a parameter held by `BActive` with `OptimOpt.Algorithm = 'trust-region'` and the Hessian of the optimizer, **if its value in `Results.bhat` is not the one you gave** | first versions (GMXL, LML, HMNL, HMXL, MIMIC: not dated) | it moved (in MXL from 0.7 to values between -0.77 and 0.77, in MNL up to 104 points) and was still shown as held. The default, quasi-newton, was right |
| **All with weights** | an unanswered first choice task in whose rows `INPUT.W` is 0 | not dated | these respondents got the weight 0 |
| **All with weights** | weights made with `rakeWeights` (Tools) from two or more margins | 26 June 2026 | raking stopped after one round, so only the last margin matched the population |
| **Simulation studies** | programs that draw data from MATLAB's global random stream between calls of MXL, GMXL, LML, LCMXL, HLC, MIMIC, HMNL, HMXL, MMDCEV or the demand functions | first version of each model (MMDCEV May 2022; demand functions not dated) | the models left the stream at `Seed1`: the data were identical from the second replication on |

### B. Standard errors and reported numbers to recompute

Here the estimates are right. `HessEstFix = 0` was the default in all these versions. To recompute, call the model again with
`Results.<NAME>.b0` set to the saved `bhat` and the new default, `EstimOpt.HessEstFix = 5`. The other columns are those of table A.

| Model | Affected numbers | Since | Effect |
|---|---|---|---|
| **All** | standard errors with `HessEstFix = 0`, the old default, and a numerical gradient: `NumGrad = 1`, or set by the model itself (LC with `BActive` and missing data; HLC with `BActive`; HMNL, HMXL, LCMXL with `Dist = 2`; LCMXL also with unavailable alternatives, `WTP_space` of 2 or more or `Dist` that differs between classes; MXL with a held parameter and `Dist` 2, 3, 5 to 7 or `ExpB`) | first versions | mostly none, otherwise wrong: 0.7 to 1.6 times the right ones in MNL and MXL, 1.5 to 24 in LC, a factor of ten in GWMNL, noise in HLC. Tables made before 18 November 2026 can show such numbers without a warning |
| **All** | standard errors with `HessEstFix = 0`, the old default, and `ConstVarActive = 1` | first versions | MNL, MXL within 3% in 18 of 20 samples, otherwise up to 1.46 times; HMNL, HMXL, MIMIC 2 to 11 times too large when the estimation started at or next to the maximum |
| **All** (not HLC) | standard errors with `HessEstFix = 0`, the old default, in estimations that ended with **exit flag 5** (`Results.exitf`); not with `NumGrad = 1` | not dated (seen with MATLAB R2026b) | after a failed line search `fminunc` can return the Hessian of another point. Mostly right: in simulated MNL 5 of 42 estimations with exit flag 5 had no standard errors or wrong ones, in small samples up to 49% too large; none of 1558 with exit flags 1 and 2 |
| **All** | standard errors of parameters that are not identified: a constant for every alternative, dummies for all levels or categories, the same variable in two units, MDCEV with equal prices | 18 November 2026 | in the hundreds or thousands, usually without a warning. Those of the other parameters, and of differences between such constants, are right. Leave out one category |
| **MXL, GMXL, LCMXL, HMXL, MMDCEV** | **the standard deviations of correlated coefficients (`FullCov = 1`) in the table and in `DetailsV`, their standard errors, p-values and stars**; the means, `bhat`, `std` and LL are right | first versions (MMDCEV: 22 March 2022) to 18 November 2026; HMXL with `FullCov = 2`: to May 2016 | the mean and the standard deviation of 10,000 draws from the asymptotic distribution of the Cholesky factor in place of the value at the estimate and its standard error. Too large, above all for small and imprecise standard deviations: 0.276 instead of 0.093, 0.406** instead of 0.192 (not significant). **No new estimation is needed: see below the table** |
| **All with weights** (not GWMNL) | standard errors with `HessEstFix` 1 or 2 (BHHH), and with `HessEstFix = 0`, trust-region and `OptimOpt.Hessian = 'user-supplied'`; the row SE(BHHH)/SE(H). Not those of the observed Hessian or the robust ones | since weights are supported: March 2016, LML November 2017, MDCEV November 2021, MMDCEV October 2022 | the weights entered the matrix squared. Mostly too small: with simulated weights of 0.4, 1 and 1.6 the right ones are 0.8 to 1.16 times the old ones, typically 1.03 to 1.10 times; in general about sqrt(mean(W.^2)) times, for weights with the mean 1 |
| **All** (not HLC) | standard errors with `HessEstFix = 5` of the coefficients of variables with very large values (a cost in thousands of a small currency unit), not divided before the estimation | October 2026 | the step of the differences was too long: up to 0.02% off with values of about 1e4, 1 to 2% with 1e5, more than 100% with 1e6 |
| HLC; MXL with `Dist` 3, 5 to 7 or `ExpB` | standard errors with `HessEstFix = 0`, the old default | first versions | the optimizer differences the log-likelihood there with steps that do not depend on the units of the variables: in HLC with an attribute of about 1e4 up to 3.7 times too large, with 1e6 none, and up to 0.8% off in the demo; in MXL with a triangular coefficient up to 11% too small, also with ordinary units |
| LC, LCMXL, HLC | standard errors with `HessEstFix = 2` (in MXL, HMNL, HMXL and MIMIC only with `RealMin = 1`, below 2%) | not dated | off by up to 76% (LC), 9% (LCMXL), 41% (HLC) |
| HMNL, HMXL, MIMIC, HLC | standard errors with `HessEstFix = 3` and `RealMin` 1 or 2, and an OLS indicator with a mean of three or more residual standard deviations | not dated | too small by up to 5%, 4%, 13% and 41% |
| **All** | "LL at constant(s) only" and McFadden's pseudo-R2, when an unavailable alternative is not the last one of its choice task, or when `EstimOpt.ExpB` was set before `DataCleanDCE` | not dated | LL0 -206.13 instead of -202.17 |
| GMXL, LCMXL, HLC, HMNL, HMXL, MIMIC | k, AIC and BIC, when a parameter has no effect on the likelihood (it was not counted) | GMXL 18 November 2026, others first version | k 11 instead of 15 |
| GMXL, LCMXL, HMXL | the standard deviation shown for a constant coefficient (`Dist = -1`) | first version, HMXL not dated | the starting value instead of 0 |
| **MNL** | standard errors with `NLTVariables` in WTP-space without `Xm`, `HessEstFix` 0 or 5; not with `NumGrad = 1` | first version | 9 to 45% too large for the transformation parameter, or none |
| MNL | `RobustStd = 1` with a numerical gradient (`NumGrad = 1`, `ExpB`) | March 2016 | of the order of 1e7 |
| MNL | the field `Results.WTP` in WTP-space with `Xm`, `Xs` or `NLTVariables` (the table is right) | first version | cost coefficient and interactions in place of WTP |
| MNL, MXL | tables of models with `ExpB` | January 2017 | logarithms instead of the parameters; in MXL the standard deviations and correlations came from them (0.29 for 0.75) |
| **MXL** | `HessEstFix = 4` with `FullCov = 0`, all coefficients normal, preference space, no covariates, weights or missing data | March 2016 | standard errors of the standard deviations divided by twice the standard deviation |
| MXL | `HessEstFix = 4` with `ExpB` | January 2017 | half the standard errors |
| MXL, LML | `HessEstFix = 1` with weights and a numerical gradient | MXL March 2016, LML not dated | none, or 10 to 50% too small |
| MXL | `RobustStd = 1` with `Dist` 2, 3, 5 to 7 or `ExpB` | November 2016 | up to 250 times the right ones |
| MXL | `EffectiveMoments = 1` with `Xm` and a lognormal coefficient: effects of `Xm` | August 2018 | standard errors 3 to 20 times too small |
| MXL | `Results.Scores` for every `Dist` other than 0 and -1 | 26 June 2026 | posterior means of the logarithm or of the underlying normal; cannot be converted |
| MXL | the transformation parameters shown with `NLTVariables`, `FullCov = 1` and `Xm` | first version | other elements of `bhat` and `std` |
| MXL, HMNL | `HessEstFix = 5` with `Dist = 2` | not dated | from a wrong gradient |
| **LML** | the table of parameters with `FullCov = 1`, different kinds of `Dist` or `StepFun`; standard errors of held parameters | not dated | rows shifted, correlation terms missing; 0 with three stars. `bhat` is right |
| LML | the sheets `Word 2dp` and `Word 4dp` of the results file | 8 July 2026 | with the default `NOrder` one cell for each attribute that is not an estimate. Compare with the sheet `Results` |
| LC, LML | Ben-Akiva-Lerman's pseudo-R2 with unanswered choice tasks | LC first version, LML not dated | 0.505 instead of 0.426 |
| **GWMNL** | standard errors of places with few respondents within the bandwidth, with the default `Clustered = 1` | June 2018 | practically zero (1e-8 to 1e-6) for a respondent alone in the local model, 0.5 and 0.7 times the right ones with 2 and 3 effective respondents. Their number: `sum(Results.Weights).^2./sum(Results.Weights.^2)` |
| GWMNL | WTP-space: standard errors with `HessEstFix = 1`, AIC, effective number of parameters | June 2018 | standard errors off by up to a factor of two |
| GWMNL | standard errors and AIC with trust-region, `OptimOpt.Hessian = 'user-supplied'` and `HessEstFix = 0` | June 2018 | standard errors 1.3 to 2 times too large, up to 3.7; AIC 2.033 instead of 1.997 |
| GWMNL | bootstrap standard errors with `INPUT.Crds2` | June 2018 | local models of other respondents of the same place |
| **LC** | `Results.bhat` with `BActiveClass` | first version | only the first class (the table is right) |
| **LCMXL** | `Results.PClass` | May 2017 | zeros in place of standard errors and p-values |
| LCMXL | the label of the distribution on the screen and in the log, classes 2, 3, ... (the `.xlsx` is right) | not dated | the label of the first attribute |
| **HLC** | **the average class probabilities**, their standard errors, p-values and interval | shares: first version; the rest: 1 July 2017 | too high for the larger class, by up to 33 percentage points with structural covariates that are not standardised (`StrNorm = 0`); in the demo 67.9 (s.e. 25.2) instead of 60.5 (1.8) |
| HLC | "LL at constant(s) only" and McFadden's pseudo-R2 | 1 July 2017 | often negative. From saved results: `1 - Results.LL/Results.LL0` |
| **HMNL, HMXL, MIMIC** | "LL at constant(s) only" and McFadden's pseudo-R2: with weights; (HMNL, HMXL) with an unanswered first choice task; (HMXL) with an HMNL or HMXL_d of other indicators in `Results` | first version; 26 June 2026; May 2016 | pseudo-R2 -0.08 instead of 0.09 in the last case |
| HMNL, HMXL | the same two statistics in results of versions between these dates (HMXL when it took them from an HMNL in `Results`) | 7 August 2021 to 27 June 2026 | the constants-only model of the indicators was left out: pseudo-R2 0.198 instead of 0.277 for the HMNL of the demo |
| HMXL | `Results.Scores` when the number of available alternatives differs between tasks | December 2018 | off by up to 51%, or a stop |
| HMXL | `FullCov = 2`: `Results.chol`, `DetailsVcov`, `DetailsVcor`, Ben-Akiva-Lerman's pseudo-R2 | not dated | mixed elements; 0.406 instead of 0.424 |
| HMNL, HMXL, MIMIC, HLC | the count part of a zero-inflated indicator, with 21 or more indicators | not dated | replaced by the results of another indicator |
| HMNL, HMXL, MIMIC, HLC | the field `Results.DetailsOP` (cutoffs of ordered indicators; the table is right) | not dated | untransformed parameters, in HLC empty. Scripts that transformed the field themselves have to stop doing so |
| **MDCEV, MMDCEV** | **standard errors, p-values and stars with `HessEstFix = 0`, the old default** (the table says `off, retained from optimization` in the row Hessian and `numerical` in the row Gradient) | MDCEV 8 January 2022 to 22 October 2026, MMDCEV 22 March 2022 to 8 February 2026 | rounding noise: both models switched to a numerical gradient by themselves. In simulated data 11 to 24 of 54 (MDCEV) and 10 to 24 of 39 (MMDCEV) were missing, the others 0.1 to 4 times the right ones. Those with `HessEstFix` 1, 2 or 3 are right, except that MMDCEV gave none with 3 from 9 February to 22 October 2026 |
| MDCEV | standard errors with `EstimOpt.ClusterSE = 1` and `HessEstFix = 1` | 27 August 2026 | too small where the tasks of a respondent are correlated: 0.027 instead of 0.078 |
| MMDCEV | **predictions of `MMDCEV_demand`** with taste draws of types 3 to 6 (6 is the default) | October 2022 | 13% per choice task (root mean square), up to 47%; totals by up to 2%, whatever `NSim` |
| MMDCEV | `FullCov = 1` with a fixed coefficient (`Dist = -1`): `DetailsV`, `DetailsVcov`, `DetailsVcor`, predictions | not dated | a standard deviation for the fixed coefficient |
| `DataCleanDCE2` | number of choices of each alternative, "always choosing alternative" and the histogram, when alternatives are unavailable in some choice tasks | not dated | [169 79 52] instead of [137 61 102] |
| Files | `MNL_results_<project>.xlsx` after HMNL or HLC, and `LC_results_<project>.xlsx` after HLC, started from MIMIC results; `MXL_d_results_<project>.xlsx` (since 26 June 2026 `MXL (no correlations)_results_<project>.xlsx`) after LML without `Bounds` | first version (HLC), others not dated | they may hold the auxiliary models that were estimated for starting values |

**Standard deviations of correlated coefficients from saved results** (MXL, GMXL, HMXL and MMDCEV with `FullCov = 1`), with the present Tools:

```matlab
R = Results.MXL; K = R.EstimOpt.NVarA;       % or Results.GMXL, HMXL, MMDCEV; K: number of attributes
i = K+1:K*(K+3)/2;                           % the elements of the Cholesky factor in bhat
SD = sdtri(R.bhat(i),full(R.ihess(i,i)),struct('Dist',R.EstimOpt.Dist(end-K+1:end)))   % standard deviation, standard error, p-value
```

In LCMXL with C classes the factor of class c is at `i = K*C+(c-1)*K*(K+1)/2+(1:K*(K+1)/2)`, with the `Dist` of that class.

### C. What was corrected or added, by model

Defects that are in the tables A and B are explained here only where the table is not enough. "Stopped" means that the
model ended with an error, in most cases after the estimation, and returned nothing.

#### All models

- **The same rules hold in every model** (README, "Rules common to all models"):
  - `HessEstFix = 0`, the old default, is changed to 5, or to 3 without an analytical gradient (in GWMNL to 1), with a
    message, when the optimizer keeps no usable observed Hessian: with a numerical gradient, with
    `ConstVarActive = 1`, with weights and a user-supplied Hessian (table B), with L-BFGS (the models stopped), when your `OptimOpt.OutputFcn` ends the optimization, for
    example at a time limit (they stopped), and when a free parameter is exactly 0 at the solution (no parameter had a
    standard error). The same when the last line search of `fminunc` failed and it returned the Hessian of another point
    (table B): the gradient it returns is compared with that at the solution (`MXL/hessian_at_solution.m`; GWMNL then
    calculates the Hessian of that location again). Estimates are the same.
  - A parameter without effect on the likelihood, such as that of an attribute that is 0 for everybody, has no
    standard error and the others keep theirs, whatever `HessEstFix`. Before, it could take the standard errors of all
    parameters with it. It counts in k, AIC and BIC, and in the row "Parameters without SE".
  - A model whose scores show that it is not identified (a constant for every alternative, dummies for all categories)
    has no standard errors, and the warning names the parameters (`Results.diagnostics.Identified` is `false`). Before,
    such parameters could have standard errors in the hundreds or thousands. Not with a numerical gradient and not in HLC,
    which have no scores: there only a singular Hessian tells.
  - A parameter with `BActive = 0` stays at its starting value with every algorithm of the optimizer.
  - The models put MATLAB's global random stream back after their draws, also a stream object of your own with substreams.
    A script that relied on the reset to `Seed1` has to seed the stream itself.
  - Starting values that contain `NaN` or `Inf` are an error with every `RealMin`. With `RealMin` above 0 some models returned
    them as a converged solution.
- The call with three arguments, `MODEL(INPUT,EstimOpt,OptimOpt)`, works as the headers say; the models finish when
  `Results_old` has no `MNL0` (the statistics that need it are `NaN`). The global `B_backup` is used for starting values only
  when it is a vector with as many elements as the model has parameters: a matrix, as GWMNL leaves it, was taken by some
  models and stopped others.
- An auxiliary model that a model estimates for its own starting values (MNL for MXL, HMNL and HLC, LC for HLC, MNL in preference space before an
  MNL in WTP-space, MXL for the bounds of LML) neither reads `B_backup` nor counts as the previous run.
- MIMIC, HMNL, HMXL, HLC, MDCEV and MMDCEV run where the Parallel Computing Toolbox is licensed but not installed.
- Variables that describe the respondent (`Xc`, `Xt`, `Xstr`, `Xmea`, `Xmea_exp`, `W`) are read from the first choice
  task that has an answer, so the rows of unanswered tasks may hold anything.
- Tools of December 2026:
  - The DataClean functions check the format of the data and the names of the options (section D).
  - `Results.MNL0`, the constants-only model, keeps one constant for each alternative when alternatives are sorted (table B), is
    not affected by `EstimOpt.ExpB`, and no longer starts from the `B_backup` of an earlier model, from which it could end far
    from its maximum.
  - Unavailable alternatives may be marked by `NaN` in `INPUT.Y` alone. When a respondent without any answered choice task is
    removed, `INPUT.Crds` and `Crds2` (GWMNL) and `EstimOpt.MissingIndMea` lose the same respondent; before, wrong rows of
    `Crds` were deleted or the function stopped.
  - Numerical derivatives (`HessEstFix` 2 and 3) of likelihoods that are flat far from the estimate, table B.
  - Names of variables (`NamesA`, `NamesLV`, ...) may be a string array; before, the models stopped when they wrote the table.
  - Standard errors are reported also when the coefficients differ in size by a factor of 1e8 and more; they were refused with
    "free curvature is not numerically positive definite".
  - The pseudo-R2 of HLC with unavailable alternatives is not `NaN`; HMXL with `Xm` that vary between choice tasks no
    longer stops after the estimation.
  - `checkDCESeparation` finds parameters that are not identified because of the differences between the alternatives,
    for example with a constant for every alternative.

*Entries from October to 24 December 2026:*

- **Every estimator reports the files it wrote.** Unless `Display = 0`, the last
  lines of the screen output are `Results saved to: <full path of the .xlsx>` and
  `Screen output saved to: <full path of the log>`, and the same paths are returned
  in `Results.OutputFile` and `Results.OutputLog` (in `Results.IS` for the
  importance-sampling refit of MXL). File names and the rest of the output are
  unchanged. See "What an estimation produces" in the README; tested in
  `tests/test_output_fields.m`. The lines and the fields need Tools of 24 December 2026
  or later; with an older Tools the estimators work as before, without them.
- Tools: a script started with `matlab -batch "run('script.m')"` is recognised as
  the calling script. Before, MATLAB's own `run.m` was taken for it: without
  `OutputDir`, `DataCleanDCE` stopped with "Access is denied" (it tried to create
  `output` inside the MATLAB installation); with `OutputDir` the log was named
  `run_<time>.txt` and the `Script` sheet held `run.m`.
- Tools: an output folder that cannot be created or written to, or a log that
  cannot be started, no longer stops an estimation (before, the model function
  stopped after the estimation and the results were lost); a warning says where
  the output goes instead. A relative `OutputDir` with the name of a folder on
  the MATLAB path works.
- Tools: logs are no longer lost. A log started in the same second as another
  one (several `DataCleanDCE` calls in a loop) is continued instead of deleted;
  options returned by `DataCleanDCE` and used again after `diary off` start a
  new log instead of deleting the earlier one (or your own diary); two sessions
  that start the same script at the same moment get separate logs and, with
  `xlsOverwrite = 0`, separate workbooks. With `SaveTxtOutput = 0` the `Log`
  sheet is no longer filled from another text file of the output folder.
- GMXL, HMNL, HMXL and LCMXL treat trial points without a finite likelihood as MXL
  does. In draws in which a lognormal coefficient overflows the panel
  probability is set to its limit, 0 or 1, where it is certain (`mxl_choice`,
  used through the new `mxl_panel_limit`) and its score to 0; at a point that is
  still not finite the likelihood is NaN, and the optimizer rejects the step and
  shortens it. Before, GMXL and LCMXL aborted with "Supplied function ... returned
  NaN", and HMNL and HMXL stopped with `exitf = -999` and returned the last finite
  point. The common part is `MXL/trial_points.m`: `Results.RejectedEvaluations`,
  the warnings, and the errors `<model>:NonFiniteStart` and
  `<model>:NonFiniteSolution`. In HMNL and HMXL a trial point with a parameter
  above `EstimOpt.MaxAbsB` is now rejected in the same way, unless
  `EstimOpt.RealMin >= 2` asks for finite penalties; the penalty of 1e50 could
  keep the line search from ending. Finite likelihoods, gradients, estimates and
  the meaning of `EstimOpt.RealMin` are unchanged. LCMXL no longer replaces an
  undefined (NaN) probability of a respondent by `realmin`, a log-likelihood of
  -708.4 that looked finite; a probability of zero still has this limit.
  Its covariance scores no longer become NaN in draws whose panel probability is
  zero, which alone aborted some estimations.
  Regression test: `tests/test_nonfinite_points.m` (fails on the previous code).
- DCE and Tools now withhold inference for indefinite or singular free
  curvature. A free parameter with an all-zero Hessian column is still
  skipped: it is reported without an SE and the remaining block is inverted.
  Marginal SDs from a Cholesky factor use its fitted row norms and
  delta-method SEs; they and the SDs of diagonal models keep their Wald
  p-values and significance stars. ESS reports the missing count;
  only a paired score change can trigger the rotation warning.
- MXL, GMXL, LCMXL, HMNL, HMXL, HLC and MIMIC report draw diagnostics in their
  output and in `Results.diagnostics.Simulator`. Where supported, ESS measures
  respondent weight concentration. The rotated score gives a local Newton step.
  The paired score change subtracts the original score to isolate the effect of
  changing draws. Identical draw blocks and unusable curvature are reported
  explicitly. Warnings prompt full independent refits and comparisons of SEs.
  `ISCeiling` and `DrawsSuggested` remain available as legacy descriptive fields.
  See [the draw comparisons](DRAWS.md#earlier-simulator-comparisons) and
  `tests/test_sim_diagnostics.m`.
- Report the quality of the covariance matrix automatically. MNL, MXL, LC,
  LCMXL, HMNL, HMXL, GMXL, HLC, MIMIC, LML, MDCEV and MMDCEV now print, next to
  the existing `Hessian` row and into the `.xlsx` output, the median
  `SE(BHHH)/SE(H)`, the smallest eigenvalue of the observed Hessian,
  `max |gradient|`, the largest Newton step in standard errors and the number
  of free parameters without a finite standard error; the same numbers are in
  `Results.diagnostics`. A median ratio outside `[0.8, 1.25]` prompts a check of convergence,
  curvature and, for simulated models, sensitivity to independent draws.
  Where the comparison cannot be made
  - the reported standard errors are the BHHH ones, the gradient is numerical,
  or the outer product is singular - the output says so instead of showing a
  healthy ratio. The implementation is `Tools/hessianDiagnostics.m`, with the
  bookkeeping the modules share in `Tools/dceHessDiagnostics.m`; it only reads
  matrices the modules have already computed, costs at most one extra gradient
  evaluation (`HessEstFix` 3 and 4, where no jacobian is at hand), and leaves
  estimates and standard errors unchanged. The count data models in
  [CDM](https://github.com/czaj/CDM) report the same diagnostics. Test:
  `DCE/tests/test_hessian_diagnostics.m`.
- Changed behaviour: the Hessian settings are no longer overridden silently.
  Weights together with the analytical Hessian raise an error instead of
  resetting every weight to 1. Each compatibility override in MXL (WTP space,
  covariates of means or scale, non-normal distributions, non-linear
  transformations, missing data, numerical gradient) names the setting it
  changes and both values, and keeps the ex-post estimator the user asked for:
  it turns off `EstimOpt.ApproxHess`, which only concerns what the optimizer is
  given, and changes `EstimOpt.HessEstFix` only when it is 4 - the analytical
  Hessian that those specifications do not have - which becomes 5 with an
  analytical gradient and 0 without one (since 25 December 2026 always 5). Standard errors requested with
  `EstimOpt.ApproxHess = 0` and `HessEstFix` 3 or 5 in those specifications
  therefore change: they now come from the requested estimator instead of
  silently from the optimization Hessian. `HessEstFix = 5` works in LC and
  LCMXL, where it used to fail, and `HessEstFix = 4` falls back there to 3 with
  an explicit warning. In HLC the numerical Hessian of `HessEstFix = 3` was
  assigned to `Results.jacobian`, which left `Results.hess` unset and failed
  after the whole estimation; it goes into `Results.hess` now.
- HMNL, HMXL, MIMIC, MDCEV, MMDCEV and LML change `HessEstFix = 4` (analytical
  Hessian, which they do not have) to 3 with a warning. LML accepts
  `HessEstFix = 5`. Before, all of them stopped after the estimation and returned
  nothing.
- HMNL, HMXL and MXL change `HessEstFix = 5` to 3 with a warning with `Dist = 2`,
  and take differences of the log-likelihood where else they have no analytical
  gradient (MXL: `Dist = 3, 5-7` and `ExpB`). Before, HMXL and MXL
  with `Dist = 5-7` stopped after the estimation, while HMNL and MXL with
  `Dist = 2` used a wrong gradient, so their standard errors were wrong; only
  these change. HMXL with `Dist` above 1 also works with `HessEstFix = 1` again.
- Use scrambled Sobol defaults with 1024 draws, skip 0 and leap 0. A shared
  Tools generator preserves each respondent's draw prefix across draw counts
  and supports the explicit historical global layout. Keep user-specified
  counts and seeds; use power-of-two demand defaults. Update DCE and Tools
  together. See [draw settings and replication](DRAWS.md).
- Tools/MXL: `Draws = 7` gives modified Latin hypercube draws (MLHS of
  Hess, Train and Polak 2006, as in Biogeme): for each respondent and
  dimension R equally spaced points with one uniform shift, in random order,
  from respondent substreams of a stream seeded by `Seed1`. `DataCleanDCE`
  accepts the new type (before, any type outside 1–6 silently became 6).
  Documented in [DRAWS.md](DRAWS.md); tested in Tools'
  `tests/test_dceQuasiDraws.m`.
- Tools: `EstimOpt.HaltonShift = 1` randomizes Halton draws (`Draws` 3 or 4)
  by one seeded uniform shift per dimension, modulo 1, so fits with different
  `Seed1` use independent randomized Halton nets, as repeated-fit studies of
  simulation error need. The default 0 leaves Halton draws unchanged; Sobol
  ignores the option. Documented in [DRAWS.md](DRAWS.md); tested in Tools'
  `tests/test_dceQuasiDraws.m`.
- Extend the compact normal/lognormal choice kernel to missing alternatives and
  tasks, task/alternative-specific mean and scale covariates, HMXL with latent
  scale and diagonal/full coefficient covariance, and all LCMXL classes.
  Preserve public inputs/options and fallback distributions/Hessian workflows.
  See [the extended report](MXL/EXTENDED_MEMORY_REPORT.md) for current scope and
  validation: all 184 extended comparisons passed; final MXL CH/pooled medians
  are 0.162/4.34 seconds and active-worker fault rates meet the reduction target.
  The initial complete-data measurements remain in the historical
  [memory report](MXL/MEMORY_REPORT.md). That CPU-only change did not add GPU.

#### MNL

- **`Xm` that describe the respondent, in WTP-space or with `NLTVariables` (table A).** The likelihood takes row i of `Xm` for respondent i, but
  from 5 September 2022 (e867667) to 8 July 2026 (7dd3ecd) `Xm` still had one row for every alternative, so that everybody had the covariates
  of one of the first respondents. Since 27 August 2026 (984f68e) `MNL.m` takes one row for each respondent. That version stopped when some
  choice tasks were unanswered; it works since 31 August 2026 (dd6f704).
  - A saved result `R = Results.MNL` of such a model is wrong if `R.EstimOpt.mCT` is 0, `R.INPUT.Xm` has at least one column and
    `size(R.INPUT.Xm,1) > R.EstimOpt.NP`. In a right one `R.INPUT.Xm` has `NP` rows. Look at the `INPUT` inside the result: that of the script always has
    one row for every alternative. The exit flag does not show the defect, and the log-likelihood can be too low or too high.
  - The other models take the covariates of each respondent in their own code and are not affected. One that started from such an MNL (MXL, HMNL)
    can have ended at another local maximum: estimate it again from the right MNL and compare the log-likelihoods. A parameter held by `BActive` at a value
    of such an MNL is wrong.
- Results with `ExpB`: the tables show exp(b) with delta-method standard errors; `bhat`, `std` and `ihess` keep b. The
  starting value of such a parameter is not complex any more when the regression coefficient is negative.
- MNL no longer stops when the optimizer tries a point at which the chosen alternative is far below the best one. This happened
  with `ConstVarActive = 1` on ordinary data and with attributes in hundreds or thousands. Trial points without a finite
  likelihood are rejected as in the other models (`Results.RejectedEvaluations`).
- `ConstVarActive = 1` works (it stopped), and so do `WTP_space = 2` with a single non-monetary attribute, Box-Cox when only
  some of the transformed attributes have zeros, and `WTP_matrix` given as a column or empty.
- The output names the Hessian that was used: 5, not 4, where there is no analytical one, and BHHH for a user-supplied one.

*Entries from October to 24 December 2026:*

- **MNL with covariates of scale (`Xs`): the analytical gradient of their
  parameters, used by default, is corrected in three cases.** (1) The linear scale,
  `SCEXP = 0`: the gradient had an extra factor, the scale of the choice task,
  since March 2017 (f0d7810). (2) `Xs` that vary between the alternatives of a
  task, since the same version. (3) WTP-space with `Xm` that vary between
  alternatives, since 6 July 2026 (937d838; before, MNL used the numerical gradient
  with such `Xm`). The likelihood was right and is identical. The optimizer could
  stop below the maximum, typically with `exitflag = 5`, and the standard errors
  based on this gradient (`HessEstFix = 5`) and on the optimizer's Hessian (`0`)
  were wrong. **Re-estimate such models unless they were obtained with
  `NumGrad = 1`.** In simulated data (200 respondents, 8 tasks, three samples of
  each of seven models) the maximum was missed by up to 1.0 log-likelihood point
  and the scale parameter by up to 1.2 standard errors in case 1, by up to 3.6
  points and 1.7 standard errors in case 2, and by at most 0.03 points and 0.2
  standard errors in case 3; the standard error of the scale parameter was too
  large by 8-46% in case 1, 2.3-4.4 times (or could not be computed) in case 2 and
  by 1-3% in case 3. The default, `SCEXP = 1` with `Xs` that are the same for all
  alternatives of a task, was right and its results are identical, except for
  case 3.
- The gradient no longer depends on `Xs` of the first alternative, which gave NaN
  if that alternative was missing. Results were not affected, because
  `DataCleanDCE` puts missing alternatives last.
- **MNL with `NLTVariables`: the analytical gradient, used by default, is corrected
  in WTP-space and with `Xm`.** The derivative of the transformation parameter
  used the estimate of the attribute's coefficient alone, without the cost
  coefficient (since the first version) and without the effects of `Xm` (since
  April 2016, 69aaa3c). With `Xm` that vary between choice tasks or alternatives
  the errors concern results since 6 July 2026 (937d838), because MNL used the
  numerical gradient with such `Xm` before; in preference space the gradient of the
  effects of `Xm` was wrong as well. The likelihood was right and is identical. The optimizer
  could stop below the maximum, typically with `exitflag = 5`, and the standard
  errors based on this gradient (`HessEstFix = 5`) and on the optimizer's Hessian
  (`0`) were wrong. **Re-estimate earlier models with `NLTVariables` and `Xm`, and
  recompute standard errors in WTP-space without `Xm`, unless they were obtained
  with `NumGrad = 1` or had `Xs`.** In simulated data (200 respondents, 8
  tasks, ten such models) the maximum was missed by 71 and 148 log-likelihood
  points with task-level `Xm` in preference space, by 0.01-0.26 (up to 0.6
  standard errors) in the other models with `Xm`, and it was the same in
  WTP-space without `Xm`; the standard errors of the transformation parameter with
  `HessEstFix = 5` were too large by 9-45% or could not be computed.
- MNL with `NLTVariables` and `Xs` uses the analytical gradient, now correct also
  with `SCEXP = 0` and missing alternatives, instead of switching to the numerical
  one with a warning. The estimates are the same up to the tolerance of the
  optimizer.
- MNL with a Yeo-Johnson parameter exactly equal to 2: the gradient has the right
  sign for negative values of the attribute. The optimizer practically never
  evaluates this point unless the parameter starts from 2 or is fixed there.
- MNL now respects `EstimOpt.NoScalingW = 1`: the weights are kept as given
  and the reported LL is the weighted LL on their scale. Before, MNL always
  rescaled the weights to mean 1 over choice tasks, so with weights whose
  mean is not 1 its LL differed from DataCleanDCE's convention and from
  MXL by the factor of the mean task weight. Estimates were not affected,
  and the default (`NoScalingW = 0`) is unchanged. In Tools,
  `DataCleanDCE2`, `DataCleanDCE_MDCEV` and `DataCleanVCE` ignored
  `NoScalingW` because they tested `isfield('EstimOpt',...)` on a string;
  they now test the structure. Regression test: `tests/test_mnl_weights.m`
  (LL checked against an independent computation with and without
  rescaling; fails on the previous MNL).

#### MXL

- `BActive = 0` holds a parameter also with the analytical Hessian and trust-region, and `ConstVarActive = 1` holds it at its
  starting value (it was forced to zero).
- A parameter above `EstimOpt.MaxAbsB` (1000) in absolute value is rejected during the search and is an error in the starting
  values; a warning names the parameter when the optimizer stops at the limit. Rescale the attribute or raise the limit.
  The warning that the optimizer stopped at rejected points was missing with `HessEstFix = 0`, also in GMXL, HMNL, HMXL,
  LCMXL and MIMIC.
- `ImportanceSampling = 'fixed'` after `Draws = 5` uses scrambled points of its own; an error in the refit keeps the ordinary
  results.
- `EffectiveMoments = 1` with two or more covariates of the means works (`NaN` before); `DistStatsM_*` then have a third
  dimension for the covariates.
- Works now, stopped before: `HessEstFix` 4 or 5 with `NumGrad = 1` and `FullCov = 1` or `NLTVariables`; `Scores = 1` with a
  Box-Cox parameter of 0; no Parallel Computing Toolbox; `Dist` 3, 4 and 9 to 17 with a negative MNL coefficient; Box-Cox with
  zeros in some of the attributes.
- Starting values: with `FullCov = 1` and a `Dist` of 3 or more the standard deviations of `MXL_d` are used as they are,
  not squared (since February 2017), so such a model may stop at another local maximum.
- Starting values of a lognormal coefficient from MNL: the standard deviation of its logarithm starts at 1, whatever the units of the
  attribute, and large effects of `Xm` on it relative to the coefficient (table A). With an MNL coefficient of 1 or less, and with
  other distributions, nothing changes. In WTP-space with `Xm` and a cost coefficient of 10 or more compare several starting points:
  11 of 48 simulated fits still ended more than 5 points too low (30 before).
- `HessEstFix = 3` with `Dist` 16 and 17: only the second parameter, which is not used, has no standard error; before, none had.
- With `RobustStd = 1` the scores are always in `Results.jacobian` (`jacobian2` is gone).

*Entries from October to 24 December 2026:*

- **MXL with `Scores = 1` works with `Xm` that vary between choice tasks or
  alternatives**, also with `Spike`; since such `Xm` were introduced in May 2022
  (4dc6653) it stopped after the estimation. The coefficient of a respondent then
  differs between tasks, and `Results.Scores` is the posterior mean of its average
  over the tasks the respondent completed, each with the same weight (with `Xm`
  that vary between alternatives, averaged first over the alternatives available
  in the task). With `Xm` that are constant for a respondent this is the score as
  before, and those scores are identical.
- **MXL with `Scores = 1`: `Results.Scores` changes for every `Dist` other than
  0 and -1.** The scores are again the posterior means of each respondent's
  coefficient itself, on the scale on which it enters utility (in WTP-space, of
  the WTP). Since 26 June 2026 (e144d3f) they were computed before the
  transformations: the mean of the logarithm of a lognormal coefficient, of the
  normal variable under `Dist = 2`, `6` and `7`, and of the standard normal
  draws for `Dist = 4`, `5` and `9`-`17`. **Recompute scores obtained since then;
  do not apply `exp()` to the scores of a lognormal coefficient.** Its old score
  cannot be converted: `exp()` of a mean logarithm is below the mean. Estimates,
  standard errors and scores of normal coefficients are identical, and the other
  scores are identical to those of the version before June 2026 (not checked
  for `Dist = 3` and `5`, which changed for other reasons). With
  `Spike` a lognormal coefficient is scored in the same way with and without a
  mass. The header of MXL describes `Scores`. `Dist = 3` with `Scores = 1` works;
  since June 2026 (3509c0d) it stopped with an indexing error.
- **MXL with `NLTVariables`, `FullCov = 1` and `Xm`: the reported transformation
  parameters are corrected.** Since the first version the table, `DetailsNLT` and
  the Excel output showed other elements of `bhat` and `std` (mostly effects of `Xm`),
  with one covariate as well as with more. The estimates in `bhat` and the
  log-likelihood were right and are identical: the parameters are the elements of
  `bhat` after those of `Xm` and `Xs`, so no re-estimation is needed.
- MXL with `NLTVariables` and `Xm` that vary between choice tasks or alternatives
  works with the analytical gradient for normal and lognormal coefficients, also
  with `Xs` and missing data; since such `Xm` were introduced in May 2022
  (4dc6653) it stopped with a size mismatch.
- MXL with different distributions out of `Dist = 5`, `6` and `7` in one model
  works; it always stopped.
- MXL with two or more coefficients with `Dist = 6` or `7`, `FullCov = 0` and
  starting values from MNL: `a` starts from 0 and `b` from 1 for each of them, as
  for one coefficient; before, the values were mixed (with two coefficients
  `a = b = 0` for the first and `a = b = 1` for the second). The likelihood is
  identical, but the optimizer takes another path and may stop at another local
  maximum. In ten simulated samples with two such coefficients (150 or 300
  respondents) the maximum was the same (within 0.01) in seven, higher by 0.28 in
  one and lower by 0.16 and 1.43 in two, so compare several starting points with
  these distributions.
- **MXL with `Dist = 5` (sinh-arcsinh): results change.** Location, scale and
  sinh were applied to the coefficient twice, in the estimation since March 2017
  (e3f99c5) and in the individual scores since January 2025 (a438496), so the
  reported parameters did not describe the estimated distribution. The coefficient
  is now `L + S*sinh(a + b^2*asinh(z))`, as the header of MXL says.
  **Re-estimate earlier models with `Dist = 5`.** The starting values of two or
  more such coefficients no longer mix the parameters of different coefficients,
  and with `FullCov = 1` and no `MXL_d` results `b` starts from 1 instead of 0,
  where its derivative is zero. The reported second parameter is `b^2` also with
  `FullCov = 0` (before, `|b|`), and its standard error is positive when `b` is
  negative. The header now has the formulas of `Dist = 5`, `6` and `7`; the
  likelihoods of 6 and 7 were right and are identical.
- MXL with transformed variables (`NLTVariables`, Box-Cox and Yeo-Johnson): the
  analytical gradient of the transformation parameter is corrected. With
  covariates of scale (`Xs`) it lacked the scale of the choice task, since
  February 2016 (9a05f06), so the optimizer could stop below the maximum,
  typically with `exitflag = 5`, and the standard errors based on this gradient
  were wrong. The likelihood was right and is identical. **Re-estimate earlier
  models with both `NLTVariables` and `Xs` unless they were obtained with
  `NumGrad = 1`.** In simulated data (200 respondents, 8 tasks, six samples
  for each of the models) the maximum was missed by up to 1.0 log-likelihood
  point and the parameter by up to 1.4 standard errors; with `FullCov = 1` started
  from MNL instead of `MXL_d`, by 25-60 points in 22 of 24 samples.
- MXL with transformed variables works with missing choice tasks or alternatives
  and the analytical gradient; since April 2020 (e6fc731) it stopped with a size
  mismatch. It also works with a Box-Cox parameter equal to 0, which stopped, and
  the gradient at a Yeo-Johnson parameter equal to 2 has the right sign.
- MXL with `Dist = 4` or `9`-`17` (Weibull, Uni-Log, Pareto, Lomax, Logistic,
  Log-Logistic, Gumbel, Cauchy, Rayleigh, Exponential): the analytical gradient,
  used by default, was wrong and is corrected. The likelihood was right and is
  identical. With `FullCov = 0` the gradient of the second parameter was that
  of a normal coefficient since April 2022 (bc377ee), and before that, since
  September 2021 (ce4d999), it had an extra factor (not in Rayleigh and
  Exponential). With `FullCov = 1` it was wrong for both parameters and the
  covariances. The optimizer could therefore stop early, typically with
  `exitflag = 5`, below the maximum; standard errors based on this gradient
  (`HessEstFix = 1` and `5`) and on the optimizer's Hessian (`0`) were wrong as
  well. **Re-estimate earlier results with these distributions unless they were
  obtained with `NumGrad = 1`.** In simulated data (150
  respondents, 8 tasks, two samples for each distribution) the maximum was
  missed by 5-45 log-likelihood points with Weibull, Uni-Log, Pareto and
  Log-Logistic, by up to 2.2 with Lomax, Rayleigh and Exponential and by at most
  0.13 with Logistic, Gumbel and Cauchy (`FullCov = 0`); with `FullCov = 1` by
  up to 120 with the first seven and at most 0.05 with the last three.
  Rayleigh and Exponential do not use their second parameter; the header says
  how to obtain standard errors.
- MXL with `Dist = 2`, `3` or `5`-`7` next to `4` or `9`-`17` uses the numerical
  gradient, with a warning; before, it kept an analytical gradient that does not
  cover them. With these distributions, two cost coefficients in WTP space and
  choice tasks of different size the gradient no longer stops with a size
  mismatch.
- MXL with `Dist = 3` (triangular) works again; since June 2026 (3509c0d) it
  always stopped. It also works with more than one triangular coefficient, which
  stopped in earlier versions too, and then one value of `Triang` applies to all
  of them. The header describes `Triang` and the parameters as they are estimated.
- MXL: `EstimOpt.Spike` (0/1 for each attribute) estimates the share of
  respondents whose coefficient is exactly zero, or `EstimOpt.SpikeAt`, while
  the others follow the normal or lognormal distribution (zero-inflated
  coefficients). Preference and WTP space, `FullCov` 0 and 1, `Xm`, `Xs`,
  weights and missing data; the likelihood sums over all combinations of masses
  on common draws and has an analytical gradient. The logits of the shares are
  the last elements of `b0`/`bhat`; without them the model is estimated from
  each share in `EstimOpt.SpikeStart` and the best optimum is kept.
  `Results.Spike` and the output have the shares with delta-method SEs, logit
  95% intervals and a likelihood ratio test for zero shares on the boundary.
  `Dist = 2` (`max(b,0)`) is unchanged, and so are all models without the
  option. CPU only; not with other distributions, `NLTVariables`,
  `ImportanceSampling` or the exact Hessian. Regression test:
  `tests/test_mxl_spike.m`.
- MXL estimation no longer aborts with "Supplied function ... returned NaN" when
  the optimizer tries a point at which a lognormal coefficient overflows in some
  draws (0*Inf or Inf-Inf in the utilities). In those draws the panel probability
  is set to its limit, 0 or 1, found from the coefficients in logs, and its score
  to 0; where the limit is not certain the likelihood stays NaN. For a trial point that is still
  not finite the optimizer now rejects the step and shortens it (MXL runs the
  optimizer with `FunValCheck` off), with no substitute value or gradient.
  `Results.RejectedEvaluations` counts such points; MXL prints a warning if there
  were any and a second one if the optimizer stopped at them, and stops with
  `MXL:NonFiniteStart` or `MXL:NonFiniteSolution` if the starting values or the
  solution have no finite likelihood or gradient. Finite likelihoods, gradients
  and the meaning of `EstimOpt.RealMin` are unchanged; the GPU path falls back to
  the CPU for such points. Regression test: `tests/test_mxl_nonfinite_points.m`
  (exact probabilities at overflow; an estimation that aborted before; fails on
  the previous code).
- Added `EstimOpt.ImportanceSampling='fixed'` for a frozen population-proposal
  refit of normal/lognormal MXL in preference and single-cost WTP space, with
  diagonal or full covariance. Numeric 1 retains the adaptive diagonal option.
  The default remains ordinary scrambled Sobol. The public regression test
  `test_mxl_frozen_draws` compares weighted scores and observed-Hessian SEs
  against an independent integration and differentiation implementation.
- Added optional adaptive importance sampling after ordinary diagonal MXL.
  `EstimOpt.ImportanceSampling = 1` adds `Results.IS` with its own coefficients,
  observed-Hessian SEs, respondent ESS, fresh-draw check and workbook. See
  [the option, scope and worked example](DRAWS.md#optional-importance-sampling-after-ordinary-mxl).
  Regression test: `tests/test_mxl_importance_sampling.m`.
- Enable automatic double-precision GPU selection in MXL for supported
  normal/lognormal models, including missing data and varying Xm/Xs.
  Detect MATLAB/device support and memory, compare warmed CPU/GPU calls,
  and retain CPU when GPU is unavailable, slower or fails. Optional
  `EstimOpt.GPU` values are `auto` (default), `cpu` and `gpu`.
  See the [production GPU report](MXL/GPU_AUTO_REPORT.md).
- Add a separate double-precision MXL GPU experiment and correctness/timing
  checks, including missing choices, varying Xm/Xs and a CH optimizer check.
  On D7/R2026b the resident-data GPU medians are 0.058/0.780 seconds for
  CH/pooled, versus 0.321/4.301 seconds with three CPU workers. These initial
  prototype measurements are historical; production integration is described
  above. See the [GPU test report](MXL/GPU_TEST_REPORT.md).

#### GMXL

- **The scale term is log-normal with every type of draws**, as the output says and as it always was with `Draws` 1 and 2. With
  Halton, Sobol and MLHS draws its draws were left uniform on (0,1), so the scale was `exp(tau*u)`, `tau` came out about
  3.5 (the square root of 12) times too large, with a standard error too large by the same factor, and the fit gave no
  warning. On data simulated with `tau = 0.8` the old code reported 2.5 to 2.6, the new one 0.77 to 0.81. On the demo data
  (GMXL_d, 1024 draws) `tau` is 0.83 instead of 2.81, the log-likelihood -6887.1 instead of -6896.9, and WTP at the median
  cost 0.71 instead of 0.56 for the first attribute. Results with `Draws` 1 and 2 are identical.
- **A lognormal coefficient is multiplied by the scale with every `Gamma0`**: `sigma*exp(b+eta)`, as it always was with the default
  `Gamma0 = 0` (type II). With type I and with an estimated gamma it was `exp(sigma*(b+(1-gamma)*eta)+gamma*eta)`: the scale then
  depended on the units of the attribute, lowered a coefficient below 1 instead of raising it, and `gamma = 0` was not type II.
  The scale is the inverse of the standard deviation of the error term and multiplies whole coefficients (Fiebig et al. 2010,
  eq. 6-9; Hess and Rose 2012; Hess and Train 2017, eq. 5-8). Gamma says how much of the residual heterogeneity
  *added* to a coefficient is scaled; in `exp(b)*exp(eta)` it is a factor, scaled or not it gives the same, so that gamma applies
  to the normal and spike coefficients only. An estimated gamma without such a coefficient is an error (`GMXL:Gamma0`). The
  gradient of these models is now analytical. Type II and models without lognormal coefficients give identical results.
- With Halton draws (`Draws` 3 and 4) the scale has its mean of 1 over all respondents and draws together, as in HMNL, HMXL, HLC and MIMIC, and
  not over the respondents for each draw number (table A). The other types of draws give identical results.
- `Draws = 5` uses the Sobol layout `'global'`, because respondents have to differ in their draws.
- Starting values of a lognormal coefficient from MNL as in MXL: the standard deviation of its logarithm starts at 1, large effects of `Xm`
  are divided by the coefficient. With `Xm` and a cost in thousands GMXL stopped at its starting values.
- Works now, stopped before: one choice task per respondent with the analytical gradient; starting values from MNL with `Xm`
  and from GMXL_d for `FullCov = 1`; a log-normal coefficient with a negative MNL estimate; Weibull coefficients with
  `Draws` 1 and 2; `ConstVarActive = 1`.
- The starting values are returned in `Results.b0_old`, as in the other models. They were in `Results.b0`, the field in which the models look for
  starting values of yours: a second run with a free gamma (`Gamma0` between 0 and 1) began at the start of the first run again.
- `BActive` may have one entry for each element of `Results.bhat` when gamma is fixed. `Xm` and `Xt` that differ between
  the choice tasks of a respondent are reported (the model has one value per respondent). The output names the draws of
  `Draws = 7`.

*Entries from October to 24 December 2026:*

- GMXL accepts `HessEstFix = 5` (central differences of the analytical
  gradient, or of the log-likelihood if the gradient is numerical) and changes 4 to
  3 (numerical Hessian) with a warning, as LCMXL does. HLC, which has no analytical
  gradient, takes differences of the log-likelihood with 5 and changes 4 to 3 with
  a warning. Before, both models stopped
  after the estimation with `Unrecognized field name "hess"` and returned
  nothing. Results of settings that worked are identical. Regression test:
  `tests/test_draws_hessian_options.m` (likelihood, gradient and Hessians against
  independent computations; fails on the previous code).

#### LML

- The table has a new layout with `FullCov = 1`, different kinds of `Dist` or `StepFun`: the correlation term of two attributes is
  in the group "Correlation with <attribute>", in the row of the other one, and none is left out. The table of the usual case is identical.
- Default bounds are mean +/- 2 standard deviations of an MXL_d in the same space, without the constraints of LML. The auxiliary
  MXL_d writes no results file.
- The auxiliary MXL_d is estimated without `INPUT.Xm`, `Xs`, `NLTVariables`, `ExpB` and `Spike`, which LML does not use (it says so for `Xm` and `Xs`).
- Works now, stopped before: draws that leave some grid points empty (few draws for the grid, `Draws = 5`), `Draws = 2`,
  `NOrder = 1`, bounds from MXL results with a log-normal coefficient, `BActive` with `FullCov = 1`, a distribution that collapses
  on one grid point, `ConstVarActive = 1`, and systems other than Windows (not run there).
- LML says that `RobustStd = 1` is not available and that a `Dist` code outside 0 to 8 leaves the coefficient uniform.
- `LML_search`: the second and later trials start from random values also for step functions and splines of order 3 and more
  (they repeated the first one). With `FullCov = 1` the first trial starts from the model without correlations; a specification whose
  previous order was left out or failed had no result.

#### GWMNL

- Works now, stopped before: one attribute; WTP-space with one non-monetary attribute; alternatives that are missing in
  some choice tasks, with the analytical gradient. Missing choice tasks are not supported and are an error.
- The output says that `INPUT.W` is not used.
- In WTP-space every local model, also in the bandwidth search and in every bootstrap replication, starts from its own maximum in
  preference space, where the log-likelihood is globally concave, and not from the previous place (table A). Exit flags of 2 and 5 are
  common there, because the model starts at its maximum. Preference space and `StartMatFull = 1` work as before.
- `Clustered = 1`: no standard errors (`NaN` in `Results.std` and `Results.ihess`) for local models with fewer effective respondents than
  parameters + 1, and a warning with their number. Use a larger bandwidth. Estimates and AIC do not change.
- `StartMatFull = 1` starts every local model from its own column of a matrix: `Results.GWMNL.b0`, a matrix that you have put into `B_backup`, or,
  in a second run, the estimates of the first one in `Results`.
- The default `HessEstFix = 5` takes the observed Hessian of every local model from differences of its analytical gradient; with a numerical
  gradient it is changed to 1, the formula of Dekker (2014), and other values mean the Hessian of the optimizer as before.
- Trust-region: `HessEstFix = 0` is changed to 1 when the Hessian is user-supplied; works now with `Clustered = 0` and the built-in
  Hessian, stopped before.

#### LC

- The scale parameters of models with `Xs` and `BActiveClass` are read from their own place in the parameter vector.
- Works now, stopped before: `Xs` with `WTP_space` of 2 or more; `ConstVarActive = 1`; an unavailable alternative in every
  choice task; trust-region with missing data; a trial point without a finite likelihood.
- `BActive = 0` for any class holds a coefficient that `BActiveClass` makes equal in all classes. `EMMaxIter = n` runs n iterations.
- `Results.bhat` with `BActiveClass` has the parameters of all classes in the layout of `Results_old.LC.b0`; `std`, `hess` and `ihess`
  belong to the estimated parameters. `ClassScores = 1` returns `Results.ClassScores`, the posterior class probabilities.
- A warning when the optimizer, after trial points without a finite likelihood, stopped before the maximum. It happens with badly
  scaled attributes: rescale them.
- Starting values from MNL with `Xs` were mixed up between attributes and scale (August 2016), so the maximum may be another one.

#### LCMXL

- The analytical gradient is used also with unavailable alternatives, with `WTP_space` of 2 or more and with distributions that differ
  between classes. Before, LCMXL switched to the numerical one there, was several times slower and gave no standard errors by default.
- `Dist = -1` with `FullCov = 1`: rows and columns of the constant in the Cholesky factor are zero and held. Before, its column
  stayed free without effect: no standard errors with the default options, k too large.
- `Dist = 2` usually has no standard errors with the observed Hessian (`HessEstFix` 0, 3, 5), because the simulated likelihood has a kink
  wherever a draw crosses zero: use `HessEstFix = 1`. The same holds for MXL; HMNL and HMXL usually give none either.
- Works now, stopped before: `Scores = 1` with unavailable alternatives, `ConstVarActive = 1`, `RobustStd = 1` with an ill-conditioned
  Hessian (also LC and HLC), `EstimOpt.Dist` as the matrix that LCMXL returns.
- `EstimOpt.NSdSim` is used. Starting values from MNL with `Xs`, from MNL in WTP-space and from LCMXL_d were corrected, so the maximum may
  be another one; `Results.b0_old` has them.
- LCMXL, HLC, MIMIC and HMNL: the row "Estimation method" of the table says "simulated maximum likelihood", as in the other simulated models.

*Entries from October to 24 December 2026:*

- LCMXL with `Dist = 2` (`max(b,0)`) works with quasi-random draws, the default
  included. Before, it stopped before the estimation with a size mismatch,
  because only `Dist < 2` was transformed to normal draws; it worked only with
  `Draws = 1`. `Draws = 2` (LHS) works in LCMXL for any `Dist`; before, the draws
  were reshaped to the wrong number of columns and it always stopped.

#### HLC

- The class probabilities are averaged over respondents and draws, with delta-method standard errors. Before, they were computed at
  the latent variable `Xstr*b`, without its error term and its standardisation. The estimates are right.
- The constants-only model of the indicators (`Results.MIMIC0`) is weighted, starts from sensible values and does not censor counts.
- Works now, stopped before: missing values of ordered and MNL indicators; `MeaSpecMatrix = 6` (zero-inflated negative
  binomial); `NamesC` as a column; `StrNorm` and `MeaExpNorm` with zeros and ones; covariates that are the same for all respondents;
  trust-region; `ConstVarActive = 1`; an earlier MNL with `NLTVariables` or `ExpB` in `Results`.
- Started from MIMIC results, HLC no longer prints the tables of its two auxiliary models or replaces your MNL and LC workbooks.
- The output says for how many respondents each indicator is missing.

#### MIMIC, HMNL, HMXL

- `LVMatrix` and `StrMatrix` leave a parameter out at zero, whatever was estimated before. Starting values that you give are held as
  they are, with a message when they are not zero there; a zero in `BActive` holds an interaction also with `LVMatrix`. Both
  matrices work with covariates of scale, and `StrMatrix` may be one column (one value per latent variable) in all three models.
- HMXL: a coefficient with `Dist = -1` is constant whatever the starting values.
- MIMIC rejects trial points without a finite likelihood; with the default starting values it stopped in 7 of 40 simulated data sets.
- An error in the first evaluation of the likelihood, such as an invalid option, is an error. HMNL and HMXL returned the starting
  values with `exitf = -999`, or with `RealMin` 2 or 3 as a converged solution with `LL = -1e50`.
- Starting values: a lognormal coefficient starts at the logarithm of the coefficient it comes from, taken once, and the effects of
  `Xm` and of the latent variables on it relative to that coefficient. Before, the start depended on the units of the attribute,
  and HMNL and HMXL stopped or ended far below the maximum when the coefficient was large. HMNL starts from MIMIC results also
  without structural covariates, with `BActive` and with `ConstVarActive = 1`, and no longer replaces your MNL workbook.
- Works now, stopped before: `StrNorm` and `MeaExpNorm` with zeros and ones in HMXL; a covariate that is the same for all
  respondents; an indicator that no latent variable enters, with one latent variable; HMXL with `Scores = 1` and different
  numbers of alternatives.
- The output says for how many respondents each indicator is missing and which covariates have `NaN`, and uses `NamesLV` in every table.
  With 21 or more indicators the count part of zero-inflated indicator 1 is `Results.Xmea2_1` (also in HLC).
- The rows `Sigma` and `Theta` of the tables hold logarithms, as before; `Hybrid/README.md` says how to read the tables. The unused
  files `MIMICx.m` are removed.
- `Draws = 5` in MIMIC and HMNL uses the Sobol layout `'global'`, with a message, when the starting values have no latent variable (table A).
- `MeaExpMatrix` that is not a vector with one element for each indicator is an error, also in HLC.

*Entries from October to 24 December 2026:*

- HMXL with `FullCov=2` (tastes and latent variables correlated) no longer
  stops after estimation when it builds `DetailsCOV`, `DetailsCORR` and, with
  fixed (`Dist=-1`) tastes, `DetailsV`: these tables have one row per element
  of the covariance of the random tastes and the latent variables, not one per
  attribute. With `FullCov=2`, `Results.chol` now lists the whole Cholesky
  block of tastes and latent variables, and `DetailsVcov`/`DetailsVcor` are
  the taste covariance and correlation it implies; before, both used the
  `FullCov=1` index range and mixed taste and latent-variable elements.
  Estimates and the observed-Hessian covariance were not affected.
  Regression test: `tests/test_hmxl_fullcov2_report.m` (two latent variables,
  ordered indicators, with and without a fixed taste; values and delta-method
  SEs checked against an independent computation).
- Add opt-in active-coordinate optimization, reuse of positive definite starting
  curvature and fit-only screening for HMXL, HMNL and MIMIC. Preserve nonzero
  fixed anchors in equality-constrained hybrid estimation. Correct the HMXL/HMNL
  latent-interaction mask with mean covariates/full covariance, ordered-cutoff
  delta standard errors and HLC structural-block indexing in native output,
  and modern fmincon Hessian
  logging. Add a start-rebasing helper for changed draws and OLS/ordered items.
  Defaults and likelihood kernels are unchanged. See the
  [estimation guide](Hybrid/ESTIMATION.md) and
  [validation report](Hybrid/OPTIMIZATION_VALIDATION.md).

#### MDCEV, MMDCEV

- `MMDCEV_demand` draws the utility errors independently of the tastes. They were two scramblings of the same Sobol points. `MDCEV_demand` and all
  estimates are right. The saved results of an estimation can be used for new predictions.
- A second run with the results of the first one in `Results` continues from its estimates. Since 27 August 2026 it began at the starting values of
  the first run again, which are in `b0_old`, and these also came before values that you had put into `B_backup`.
- `ConstVarActive = 1` ends with the error that it is not supported, also with `Display = 1`; use `BActive`. An empty `BActive` means no
  constraint.
- Starting values: the coefficients of MDCEV start at 0 (before, from a regression of the quantities, which depends on their units: table A), every
  profile parameter at 0.5 and its covariates (`Xu`) at 0. This also corrects the constants-only model of the DataClean functions. MMDCEV_d starts a
  lognormal coefficient at the logarithm of the MDCEV estimate.
- Trial points without a finite likelihood are rejected and counted in `Results.RejectedEvaluations`, as in the other models; before, the models
  stopped with "returned NaN". A warning says when the optimizer stopped before the maximum, as in MNL: it happens with attributes in the ten
  thousands, which have to be rescaled.
- `ClusterSE = 1` is an error: the clustered standard errors were wrong (table B).
- The table of MMDCEV says "simulated maximum likelihood" and has the row "Simulation with"; the rows below it move down by one.
- A held parameter works with trust-region and `GradObj = 'off'`: the gradient is switched on.
- Works now, stopped before: `OptimOpt.HessianFcn = 'objective'`, `SpecProfile` of zeros, an expenditure equal to the budget.
- Warnings when `SpecProfile` is not 2 x NAlt, for `RobustStd = 1` (not available) and for `Xu` or `Xm` that vary where the models take one
  value. A profile with alphas and gammas is headed so. `Demo_mdcev.m` prints 100 lines instead of 8000 and writes into `output`.

*Entries from October to 24 December 2026:*

- MDCEV with the default options (`Display = 1`, `NumGrad = 0`) returns
  estimates again. Since October 2026 (8c49be4), when it received an analytical
  gradient, it printed that the gradient is not supported and returned nothing.

### D. New errors, warnings and messages

Programs can test the identifiers. What stops now used to give a wrong or meaningless result, or stopped with an unrelated message.

| Identifier | Raised when |
|---|---|
| `DCE:Data:...` (errors and warnings of the DataClean functions, [Tools](https://github.com/czaj/Tools#format-of-the-data)) | the data cannot have the expected format: number of rows, coding of `INPUT.Y`, more than one chosen alternative in a task, tables instead of numbers, weights; or the order of the rows contradicts the optional `INPUT.ID`, `CT`, `ALT` |
| `DCE:UnknownOption` (warning) | a field of `EstimOpt` or `INPUT` that nothing reads resembles a known name; the warning suggests it |
| `DCE:InvalidOptionValue` (warning) | a value that is not allowed was replaced by the default |
| `<MODEL>:NonFiniteStart` | the likelihood or its gradient is not finite at the starting values, or they contain `NaN` or `Inf` |
| `<MODEL>:NonFiniteSolution` | the optimizer returned such a point |
| `MNL:NotAtMaximum`, `MDCEV:NotAtMaximum`, `MMDCEV:NotAtMaximum` (warnings) | the optimizer stopped although a Newton step would still change an estimate by more than 0.1 standard errors |
| `GMXL:StartingValues`, `LC:StartingValues`, `LCMXL:StartingValues`, `HLC:StartingValues` | starting values from earlier results of a different specification |
| `<MODEL>:BActive` (MDCEV, MMDCEV) | wrong length of `EstimOpt.BActive` |
| `MXL:Dist`, `LCMXL:Dist`, `HMNL:UnsupportedDist`, `HMXL:UnsupportedDist` | `Dist` codes that the model does not have; before, they were estimated as normal or as another distribution |
| `GMXL:Dist`; `MMDCEV:Dist` | `Dist = 5` (Weibull) together with 1 or 2; wrong length of `Dist` |
| `MNL:HessEstFix` and the same in MXL, LC, LCMXL, HLC; `MNL:ConstVarActive`, `MXL:ConstVarActive`; `MXL:Triang`; `GMXL:Gamma0`; `<MODEL>:NClass`; `HLC:MeaSpecMatrix` | a value that is not allowed (`GMXL:Gamma0` also: gamma estimated although all random coefficients are lognormal) |
| `HMXL:ScoresXm` | `Scores = 1` with `Xm` that vary between choice tasks |
| `GWMNL:MissingData`, `GWMNL:BandType` | unanswered choice tasks; `BandType` 2 or 3 with `INPUT.Crds2` |
| `GWMNL:Crds`, `GWMNL:Crds2` | `INPUT.Crds` is not NP x 2, `INPUT.Crds2` has not one row for each respondent |
| `MDCEV:ConstraintsUnsupported`, `MDCEV:Income`, `MDCEV:Arguments` and the same in MMDCEV; `MDCEV:ClusterSE`; `MMDCEV:StartingValues`, `MMDCEV:NSim` | see section C |
| `MNL:Xm` (warning) | `INPUT.Xm` with a wrong number of rows is left out |

Printed without `WARNING`: where the starting values come from, or that values in `B_backup` were left aside; the results file that was kept or
replaced. Printed as `WARNING:` lines: the change of `HessEstFix`; `tau` of GMXL that is not identified (all coefficients lognormal and `FullCov = 1`, or a single lognormal coefficient); `Xm`, `Xs` or `BActiveClass` in latent class models that do not use them; indicators
with missing values. Spelling was corrected in printed text ("Optimization algorithm", "Measurement equation for:"): scripts that search the
output for the old words need a change.

### E. Documentation and tests

- The headers of all models were checked against the code. They describe `BActive` correctly in MNL and MXL (1 for every parameter by default, **0 holds a
  parameter**; the old text said the opposite), list the `Dist` codes each model has, say when `HessEstFix` is changed, and
  name options that were missing. `help MXL` shows the whole text; it ended after 20 lines.
- `README.md`: the rules common to all models, the data format, where starting values come from, checks before a model is reported,
  several models in one project. `AGENTS.md` and `DRAWS.md` were brought in line with the code.
- `DCE_demo/example_output` has the workbooks that the present code writes for the models of `DCE_DEMO.m`; they replace the
  `.xls` files of an old version, of which those of GMXL and HLC held wrong numbers (tables A and B). The demo starts GMXL from its
  corrected solution.
- New tests, which fail on the previous code (lists in `tests/run_DCE_tests.m`): `test_mnl_options`, `test_mxl_options`,
  `test_gmxl_options`, `test_lml_options`, `test_gwmnl`, `test_constraints`, `test_random_stream`, `test_lc_likelihood`,
  `test_lc_options`, `test_lc_reporting`, `test_lc_bhhh_scores`, `test_lcmxl_options`, `test_hlc_options`, `test_hlc_reporting`,
  `test_hybrid_constraints`, `test_hybrid_data_handling`, `test_hybrid_options_checked`, `test_hybrid_optimizer_hessian`,
  `test_hybrid_random_stream`, `test_hybrid_starting_values`, `test_hmnl_auxiliary_mnl`, `test_hmxl_scores`,
  `test_mimic_nonfinite_points`, `test_mdcev_options`, `test_mdcev_reference`, `test_mdcev_random_stream`, `test_identification`,
  `test_all_models_common` (the rules common to all models, checked in each of the 13, among them the default Hessian, the weights and
  the use of `B_backup`). `test_standard_errors` compares the default and
  the robust standard errors of LC, LCMXL, GMXL, LML and HLC with independent ones.

*Entries from October to 24 December 2026:*

- Documentation and tests; no estimate changes. `README.md` is now a guide:
  requirements, installation, a minimal example on the demo data, the main
  options, what an estimation returns and writes (results file, log), batch
  runs. `AGENTS.md` (and `CLAUDE.md`) has the rules for AI coding agents.
  `tests/run_DCE_tests.m` runs the self-contained tests in one session, prints
  PASS or FAIL for each and ends with an error when one fails (`run_DCE_tests`,
  `run_DCE_tests('all')`, `run_DCE_tests('list')`). It keeps MATLAB from
  starting a parallel pool during the run: in one session `test_sobol_draws`,
  `test_hybrid_estimators`, `test_vce_estimators` and `test_hybrid_memory`
  failed after any test whose `parfor` had started one.
- Headers corrected where they contradicted the code: `BActive` in GMXL, LC and
  LCMXL (1 for every parameter by default, 0 holds a parameter at its starting
  value); `BActiveClass` in LC (one entry per attribute, 0 makes its parameter
  equal in all classes) and in LCMXL (not used there); `StepTolerance` instead
  of `TolX`, which nothing reads; `WTP_space` in GMXL (not available);
  `NamesM` and `NamesS` in HLC (it has no covariates of means or scale); the
  example `Estimopt.DataFile` (wrong capital letter, and not an option) and
  `DataFile`. The characters lost in the headers of MDCEV and MMDCEV are back.
- Demo scripts: the commented templates `NamesMea_exp` and `Estimopt.RealMin`
  were misspelt, so uncommenting them had no effect (`NamesMeaExp`,
  `EstimOpt.RealMin`); `BActive = ones(30)`, a 30 by 30 matrix, is
  `ones(30,1)`; the comment on `HessEstFix` lists 4 and 5; `OutputDir` is shown.
- Headers of these models list the `HessEstFix` values they accept. HMNL and HMXL
  no longer list `Dist = 3-7`, which they treat as normal; `BActive`, `PlotIndx`
  and `NoOutput` in LML are described as they work; options that MIMIC does not
  use are removed.
- Regression tests: parts `'scale'` and `'estimate'` of
  `tests/test_mnl_transformations.m`, which fail on the previous code.
- Regression tests: `tests/test_mnl_transformations.m` and the parts `'scores'` of
  `tests/test_mxl_distributions.m` and `tests/test_mxl_spike.m`, which fail on the
  previous code.
- Regression tests: parts `'scores'`, `'nlt'` and `'johnson'` of
  `tests/test_mxl_distributions.m`, `tests/test_mxl_spike.m` and
  `tests/test_mnl_transformations.m`, which fail on the previous code.
- Regression tests: parts `'nlt'` and `'johnson'` of
  `tests/test_mxl_distributions.m`, which fail on the previous code. Other
  results are identical.
- Regression tests: `tests/test_mxl_distributions.m` (likelihoods against the
  quantile functions of the Statistics Toolbox, gradients against finite
  differences, estimation) and the part `'mdcev'` of
  `tests/test_draws_hessian_options.m`. Both fail on the previous code. Results
  of normal, lognormal and constant coefficients are identical.
- Tests: `test_mxl_memory` and `test_vce_demand` check the default draws
  (Tools since 27.10.2026: a separate Sobol scramble for each respondent, skip
  0) against new baselines computed with independent code. The historical checks
  stay, with the old draws set explicitly: the published CH log-likelihood
  -4793.8164 (case `CH_published`, also used by the `'estimate'` mode) and
  the demand functions from before the block version. Tolerances and model code
  are unchanged.

## 6bf56b8 (2026-10-02)

- Reduce MXL likelihood/gradient allocations for complete-data normal and
  lognormal models in preference and WTP space, with diagonal/full covariance
  and respondent-specific mean covariates. Matrix contractions replace expanded
  gradient arrays; immutable inputs are cached once per existing parallel worker.
  Serial execution and all existing function/option interfaces are retained.
- Add reproducible HEAD comparisons and per-process allocation benchmarks.
  See [the historical memory report](MXL/MEMORY_REPORT.md) for measured results,
  initial scope and its then-existing CT-specific mean/scale limitation, and
  [the GPU assessment](MXL/GPU_ASSESSMENT.md)
  for hardware feasibility. No GPU backend is introduced.

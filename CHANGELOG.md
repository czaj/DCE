# Changelog

## Unreleased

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
- Regression tests: parts `'scale'` and `'estimate'` of
  `tests/test_mnl_transformations.m`, which fail on the previous code.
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
- **MXL with `Scores = 1` works with `Xm` that vary between choice tasks or
  alternatives**, also with `Spike`; since such `Xm` were introduced in May 2022
  (4dc6653) it stopped after the estimation. The coefficient of a respondent then
  differs between tasks, and `Results.Scores` is the posterior mean of its average
  over the tasks the respondent completed, each with the same weight (with `Xm`
  that vary between alternatives, averaged first over the alternatives available
  in the task). With `Xm` that are constant for a respondent this is the score as
  before, and those scores are identical.
- Regression tests: `tests/test_mnl_transformations.m` and the parts `'scores'` of
  `tests/test_mxl_distributions.m` and `tests/test_mxl_spike.m`, which fail on the
  previous code.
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
- MNL with a Yeo-Johnson parameter exactly equal to 2: the gradient has the right
  sign for negative values of the attribute. The optimizer practically never
  evaluates this point unless the parameter starts from 2 or is fixed there.
- Regression tests: parts `'scores'`, `'nlt'` and `'johnson'` of
  `tests/test_mxl_distributions.m`, `tests/test_mxl_spike.m` and
  `tests/test_mnl_transformations.m`, which fail on the previous code.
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
- Regression tests: parts `'nlt'` and `'johnson'` of
  `tests/test_mxl_distributions.m`, which fail on the previous code. Other
  results are identical.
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
- MDCEV with the default options (`Display = 1`, `NumGrad = 0`) returns
  estimates again. Since October 2026 (8c49be4), when it received an analytical
  gradient, it printed that the gradient is not supported and returned nothing.
- Regression tests: `tests/test_mxl_distributions.m` (likelihoods against the
  quantile functions of the Statistics Toolbox, gradients against finite
  differences, estimation) and the part `'mdcev'` of
  `tests/test_draws_hessian_options.m`. Both fail on the previous code. Results
  of normal, lognormal and constant coefficients are identical.
- LCMXL with `Dist = 2` (`max(b,0)`) works with quasi-random draws, the default
  included. Before, it stopped before the estimation with a size mismatch,
  because only `Dist < 2` was transformed to normal draws; it worked only with
  `Draws = 1`. `Draws = 2` (LHS) works in LCMXL for any `Dist`; before, the draws
  were reshaped to the wrong number of columns and it always stopped.
- GMXL accepts `HessEstFix = 5` (central differences of the analytical
  gradient) and changes 4 to 3 (numerical Hessian) with a warning, as LCMXL does;
  5 also becomes 3 if the gradient is numerical. HLC, which has no analytical
  gradient, changes 4 and 5 to 3 with a warning. Before, both models stopped
  after the estimation with `Unrecognized field name "hess"` and returned
  nothing. Results of settings that worked are identical. Regression test:
  `tests/test_draws_hessian_options.m` (likelihood, gradient and Hessians against
  independent computations; fails on the previous code).
- HMNL, HMXL, MIMIC, MDCEV, MMDCEV and LML change `HessEstFix = 4` (analytical
  Hessian, which they do not have) to 3 with a warning. LML accepts
  `HessEstFix = 5` (3 with a warning if the gradient is numerical). Before, all
  of them stopped after the estimation and returned nothing.
- HMNL, HMXL and MXL change `HessEstFix = 5` to 3 with a warning where they have
  no analytical gradient (HMNL: `Dist = 2`; HMXL: `Dist` above 1 and some legacy
  `FullCov = 2` cases; MXL: `Dist = 2, 3, 5-7` and `ExpB`). Before, HMXL and MXL
  with `Dist = 5-7` stopped after the estimation, while HMNL and MXL with
  `Dist = 2` used a wrong gradient, so their standard errors were wrong; only
  these change. HMXL with `Dist` above 1 also works with `HessEstFix = 1` again.
- Headers of these models list the `HessEstFix` values they accept. HMNL and HMXL
  no longer list `Dist = 3-7`, which they treat as normal; `BActive`, `PlotIndx`
  and `NoOutput` in LML are described as they work; options that MIMIC does not
  use are removed.
- Tools/MXL: `Draws = 7` gives modified Latin hypercube draws (MLHS of
  Hess, Train and Polak 2006, as in Biogeme): for each respondent and
  dimension R equally spaced points with one uniform shift, in random order,
  from respondent substreams of a stream seeded by `Seed1`. `DataCleanDCE`
  accepts the new type (before, any type outside 1–6 silently became 6).
  Documented in [DRAWS.md](DRAWS.md); tested in Tools'
  `tests/test_dceQuasiDraws.m`.
- Tests: `test_mxl_memory` and `test_vce_demand` check the default draws
  (Tools since 27.10.2026: a separate Sobol scramble for each respondent, skip
  0) against new baselines computed with independent code. The historical checks
  stay, with the old draws set explicitly: the published CH log-likelihood
  -4793.8164 (case `CH_published`, also used by the `'estimate'` mode) and
  the demand functions from before the block version. Tolerances and model code
  are unchanged.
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
- Tools: `EstimOpt.HaltonShift = 1` randomizes Halton draws (`Draws` 3 or 4)
  by one seeded uniform shift per dimension, modulo 1, so fits with different
  `Seed1` use independent randomized Halton nets, as repeated-fit studies of
  simulation error need. The default 0 leaves Halton draws unchanged; Sobol
  ignores the option. Documented in [DRAWS.md](DRAWS.md); tested in Tools'
  `tests/test_dceQuasiDraws.m`.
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
- Added `EstimOpt.ImportanceSampling='fixed'` for a frozen population-proposal
  refit of normal/lognormal MXL in preference and single-cost WTP space, with
  diagonal or full covariance. Numeric 1 retains the adaptive diagonal option.
  The default remains ordinary scrambled Sobol. The public regression test
  `test_mxl_frozen_draws` compares weighted scores and observed-Hessian SEs
  against an independent integration and differentiation implementation.
- DCE and Tools now withhold inference for indefinite or singular free
  curvature. A free parameter with an all-zero Hessian column is still
  skipped: it is reported without an SE and the remaining block is inverted.
  Marginal SDs from a Cholesky factor use its fitted row norms and
  delta-method SEs; they and the SDs of diagonal models keep their Wald
  p-values and significance stars. ESS reports the missing count;
  only a paired score change can trigger the rotation warning.

- Added optional adaptive importance sampling after ordinary diagonal MXL.
  `EstimOpt.ImportanceSampling = 1` adds `Results.IS` with its own coefficients,
  observed-Hessian SEs, respondent ESS, fresh-draw check and workbook. See
  [the option, scope and worked example](DRAWS.md#optional-importance-sampling-after-ordinary-mxl).
  Regression test: `tests/test_mxl_importance_sampling.m`.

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
  analytical gradient and 0 without one. Standard errors requested with
  `EstimOpt.ApproxHess = 0` and `HessEstFix` 3 or 5 in those specifications
  therefore change: they now come from the requested estimator instead of
  silently from the optimization Hessian. `HessEstFix = 5` works in LC and
  LCMXL, where it used to fail, and `HessEstFix = 4` falls back there to 3 with
  an explicit warning. In HLC the numerical Hessian of `HessEstFix = 3` was
  assigned to `Results.jacobian`, which left `Results.hess` unset and failed
  after the whole estimation; it goes into `Results.hess` now.

- Use scrambled Sobol defaults with 1024 draws, skip 0 and leap 0. A shared
  Tools generator preserves each respondent's draw prefix across draw counts
  and supports the explicit historical global layout. Keep user-specified
  counts and seeds; use power-of-two demand defaults. Update DCE and Tools
  together. See [draw settings and replication](DRAWS.md).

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

- Extend the compact normal/lognormal choice kernel to missing alternatives and
  tasks, task/alternative-specific mean and scale covariates, HMXL with latent
  scale and diagonal/full coefficient covariance, and all LCMXL classes.
  Preserve public inputs/options and fallback distributions/Hessian workflows.
  See [the extended report](MXL/EXTENDED_MEMORY_REPORT.md) for current scope and
  validation: all 184 extended comparisons passed; final MXL CH/pooled medians
  are 0.162/4.34 seconds and active-worker fault rates meet the reduction target.
  The initial complete-data measurements remain in the historical
  [memory report](MXL/MEMORY_REPORT.md). That CPU-only change did not add GPU.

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

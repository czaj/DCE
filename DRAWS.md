# Simulation draws

Update **DCE and Tools together**. Sobol estimation defaults to `Draws=6`
(scrambled Sobol), `NRep=1024`, `HaltonSkip=0`, `HaltonLeap=0` and
`SobolLayout='respondent'`. Explicit counts such as 1000 or 5000 are honored
without rounding. Halton retains skip 1; non-Sobol rules default to 1000 draws.
`DataCleanDCE` fills in these defaults, so set `Draws` before it: `Draws=3` or `4`
set afterwards keeps the skip of Sobol draws, 0, and with it the point 0 (below).

Powers of two preserve Sobol net balance when points are not skipped or thinned.
They are unrelated to respondent count. Balance does not establish adequate
integration accuracy: check parameters, gradients, uncertainty and scrambles.

## Choosing a draw budget

**MXL and HMXL with normal, lognormal and constant coefficients: use [importance sampling](#importance-sampling-after-mxl) for every model that you report** (`EstimOpt.ImportanceSampling = 1`). The number of draws then matters much less. Start with the default, 1024 draws per respondent in one set (`ISNRep`). Respondents with noisy scores get more of them (`ISNRepMax` limits the mean of a set), and where one set is not enough, many are used one after another; the row `Importance sampling` of the output has the total. The row `Simulation error` says how much error is left, and a warning asks for more draws when that is too much. Before you publish, estimate the model once more with another seed (`ISSeed`) and twice as many draws, and compare what you report, standard errors included.

Ordinary draws are enough while you look for a specification, and they are faster. In the simulations below importance sampling took 2 to 4 times as long as the ordinary estimation before it, with correlated coefficients 8 to 9 times (MXL with 1024 draws on a processor; HMXL 2 and 4 to 5 times).

**Ordinary draws** are left for other distributions and other models. The default of 1024 is then a start, and not enough for many models. In the simulations of [Czajkowski and Budziński (2019)](https://doi.org/10.1016/j.jocm.2019.04.003) the precision that they ask for in the estimates and in likelihood ratio tests needed more than 2,000 scrambled Sobol draws in some settings with 5 attributes and more than 20,000 in some with 10. Correlated coefficients can need more: in the [example below](#checks) with six of them the standard errors with 8192 draws are about half of those with importance sampling. Choose the number by comparing the quantities that you report, standard errors included, across estimations with other seeds (`Seed1`) and with more draws. Record the type and number of draws, the seed, the starting values and the time.

## Before correlated coefficients

With `FullCov = 1` the covariance matrix of K random coefficients has K(K+1)/2 elements: 21 for 6 coefficients, 55 for 10, 153 for 17. In theory the choices identify all of them. In practice a respondent with eight choice tasks says something about a few directions only, and a sample of usual size can say next to nothing about many of the elements. The estimated matrix is then nearly singular, and the standard errors that depend on the undetermined directions, often also those of the means, are missing. With ordinary draws they can be there and be wrong, because few draws hide the problem ([Chiou and Walker 2007](https://doi.org/10.1016/j.jeconom.2006.10.012)).

MXL and HMXL therefore check this before every estimation with `FullCov = 1` (`EstimOpt.CorrelationCheck = 1`, the default). The check makes a rough estimate of the covariance matrix from the choices (`MXL/mxl_fast_estimate.m`) and calculates how much they can say about every direction in it. A direction counts as undetermined when the expected standard error of a change is larger than the matrix itself. With more than 4 such directions in WTP space or 15 in preference space (with few coefficients: more than 60% of all) a warning comes before the estimation begins. The check takes 1 to 20 seconds with 4 to 10 coefficients and 150 to 600 respondents, and up to a minute with 17 coefficients and 644 respondents.

```
Warning: MXL: correlations of the coefficients: the data are probably not enough for those of 8 coefficients: they would leave about 10 of 36 directions
in the covariance matrix undetermined. They are probably enough for those of 6 coefficients: quality, ... Standard errors that depend on undetermined
directions are missing or wrong. To estimate that model: EstimOpt.Correlated = [1 2 5 6 7 8]. The estimation goes on with all of them.
```

The model is estimated as you specified it. What you can do:

- `EstimOpt.Correlated = [1 2 5 6 7 8];` correlates these coefficients with each other; the others stay random and independent. The warning has the line ready. It names the coefficients with which the fewest directions are left undetermined, and does not know which correlations you need: look whether the choice makes sense for your question.
- `EstimOpt.CorrelationCheck = 2;` takes this smaller model without asking, for runs over many models. The results file says which coefficients are correlated.
- `EstimOpt.CorrelationCheck = 0;` turns the check off.

The standard deviations of the model without correlations are no guide here. Strong correlations can hide the variation of a coefficient there: in the simulated data below it gave 9% of the coefficients less than a quarter of the standard deviation that they have in the model with correlations.

The limits come from simulated data: 72 data sets with 4 to 10 coefficients, 150 to 600 respondents and 6 to 12 choice tasks, with means, standard deviations and correlations drawn at random. In each the model with all correlations was estimated with importance sampling as well. The table has the numbers of data sets in which all means and standard deviations of the coefficients had a standard error then, or some did not:

| | WTP space: all | some missing | Preference space: all | some missing |
|---|---|---|---|---|
| no warning | 6 | 2 | 25 | 3 |
| warning | 3 | 22 | 1 | 10 |

The limits were set on 39 of these data sets. In the other 33 the check was right in 28: it warned in 15 of the 18 models with missing standard errors, and in 2 of the 15 others. In WTP space the means depend more on the covariance matrix, so fewer undetermined directions are enough to lose their standard errors.

The smaller models that the check proposes were estimated too, 35 of them. All means have a standard error in 25 (with all correlations in 13), all means and standard deviations in 19 (with all correlations in 4). So the smaller model helps, but it is no guarantee: where standard errors are still missing, correlate fewer coefficients. It also fits worse, in these data by 0.4 to 36 points of the log-likelihood (median 8). That is why the check leaves the decision to you.

The check also helps to plan a survey, before there are choices: `check = mxl_correlation_check(INPUT,EstimOpt,b)` takes the attributes `INPUT.Xa`, the options `NAlt`, `NCT`, `NP`, `Dist` and `WTP_space`, and assumed means and standard deviations `b`. The choices are then simulated five times, with random correlations, and `check.Range` has the lowest and the highest number of undetermined directions. `check.SE` has the expected standard error of every correlation when it is the only one in the model.

What the check leaves out: latent variables in HMXL, other distributions than normal and lognormal, transformed variables and probability masses. It looks at correlations only. A standard deviation that the data cannot tell from zero shows in the results.

## Aligned draws in MXL

Sobol points fill their first dimensions, and the planes of two of them, more evenly than the later ones. The choices of one respondent depend much on a few directions in the space of the random coefficients and little on the others. With `EstimOpt.AlignDraws = 1` MXL multiplies the draws of every respondent by an orthogonal matrix that puts the first dimensions into these directions (`MXL/mxl_align_draws.m`): the gradient of the log-likelihood of the respondent and the principal axes of the information in his or her choices, both from a multinomial logit of the same data. Independent standard normal draws stay independent and standard normal, whatever the matrix is: the model and its likelihood do not change, only the simulation error gets smaller. It takes about a second for 2000 respondents and 20 coefficients.

This is the default with scrambled Sobol draws of every respondent (`Draws = 6`, `SobolLayout = 'respondent'`) and seven or more random coefficients. The table has the error of the estimates with aligned draws relative to that with the same draws left as they are, in simulated data (200 respondents, 1024 draws, standard deviations multiplied by 0.5, 1 or 2, two data sets of each kind). The error is that of one Newton step from the true parameters, over 24 seeds, and not of complete estimations; the standard error of a ratio is 0.01 to 0.03. In 17 of the 90 data sets with seven or more coefficients the aligned draws are worse. The error of Sobol draws falls here with their number to the power 0.61; the fourth column says how many times more draws left as they are would have the error of the aligned ones.

| Random coefficients | Data sets | Error (geometric mean) | Times more draws | Error with 4 choice tasks | 8 | 12 |
|---|---|---|---|---|---|---|
| 5 | 36 | 0.97 | 1.0 | 0.99 | 0.97 | 0.96 |
| 7 | 18 | 0.93 | 1.1 | 0.92 | 0.93 | 0.93 |
| 8 | 18 | 0.89 | 1.2 | 0.87 | 0.89 | 0.91 |
| 10 | 36 | 0.93 | 1.1 | 0.90 | 0.95 | 0.94 |
| 20 | 18 | 0.83 | 1.4 | 0.73 | 0.85 | 0.91 |

The matrices depend on the data, on which coefficients are random and on `WTP_space` and `WTP_matrix`. They do not depend on the starting values, on `Dist` otherwise, `FullCov` or covariates, so that such models still have the same draws. A model with another set of random coefficients, other respondents or another space has others: compare log-likelihoods of such models with many draws. `AlignDraws = 0` gives the draws of the versions up to 1.2.0. It is also the default with other types of draws and with `SobolLayout = 'global'`, so that estimations with the settings of earlier versions are repeated as they were. [Importance sampling](#importance-sampling-after-mxl) places the draws of every respondent anew; the alignment matters there only for the ordinary estimation that it starts from.

## Reading the diagnostics

1. Check the original score, the Newton step in units of SE and the free-parameter Hessian of the negative LL. A positive-definite observed Hessian and a small step support local convergence on the current objective. Try multiple starts on the same draws and compare their LLs to find better local solutions.
2. Kish ESS, `1/sum(w.^2)` for normalized respondent weights, measures concentration. The default warning flags more than 5% of all respondents with ESS below 10. The output separately counts respondents without a finite ESS. The legacy field `ISCeiling = NRep/MedianESS` bounds the possible increase in this particular weight statistic. Integration error, gradients, SEs and runtime depend on the integrand and the algorithm. [Elvira, Martino and Robert](https://arxiv.org/abs/1809.04129)
3. Rotating respondent draw blocks changes which draws integrate each panel. `RotatedStepSE` uses the rotated score and original curvature. `PairedStepSE` uses the difference between rotated and original scores when both are available. The flag requires a paired score change. Without the original score only the unpaired step is reported. Both are local approximations. An unchanged block assignment supplies no comparison. A large change calls for independent refits. A small change in one rotation can coexist with severely understated SEs. `DrawsSuggested` remains present as NaN for compatibility. The convergence rate, the draw budget and any claim of model misspecification require separate evidence.
4. In DCE estimators using the shared Hessian diagnostics, indefinite or numerically singular free curvature leaves the point estimates and Hessian available and suppresses model-based inference. A free coefficient without effect on the likelihood (its own second derivative is exactly zero) carries no information at the estimate. It keeps its value, is reported without an SE and still counts among the estimated parameters; the SEs of the other coefficients come from the remaining block, whatever `HessEstFix`. Coefficients fixed by the user (`BActive = 0`) stay outside the free block. The median SE(BHHH)/SE(H) compares the outer product of scores with curvature. The interval [0.8, 1.25] is descriptive. Disagreement can reflect sampling variation, misspecification, lack of convergence or integration error. Agreement in one fit can coexist with unstable parameters across seeds. For reporting model-based SEs in ordinary MXL, request `RobustStd=0` and `HessEstFix=5` (fresh central differences of the analytical gradient). The default 0 gives the same with `fminunc` and is changed to 5 or 3, with a message, where the optimizer keeps no usable Hessian.
5. Compare full fits on independent draw sequences, including coefficients, economically relevant contrasts and SEs. For different simulators, score candidate solutions on a common, sufficiently accurate integration rule before comparing LL. Independent seeds complement multiple starts on the same objective.

6. `SE / smallest possible` compares the standard error of the mean of every normal coefficient (or of the mean of the logarithm of a lognormal one) with SD/√N, where N is the number of respondents. The mean cannot be known better from the choices of N respondents than from their N coefficients themselves, so a standard error below this bound is an error of the simulation, whatever the other diagnostics say: the draws are too few, and the standard errors and significance stars are not valid (warning `dceSEBound:TooSmall`). A ratio above 1 does not prove that a standard error is right. The coefficients of the structural equations of the hybrid models have a similar bound. The check is in MXL, GMXL, LCMXL, HMXL, HMNL and MIMIC, except with BHHH standard errors (`HessEstFix` 1 and 2); `Results.diagnostics.SEBound` has the ratio of every parameter. The remedy is more draws, or importance sampling in MXL and HMXL.

## Importance sampling after MXL

```matlab
E.ImportanceSampling = 1;   % after the ordinary estimation the model is estimated once more
% E.ISNRep = 1024;          % draws per respondent, a multiple of 4 (default: NRep)
% E.ISNRepMax = 8192;       % largest mean number of draws per respondent (default: 8*ISNRep)
% E.ISSeed = 1234;          % seed of these draws
R.MXL_d = MXL(INPUT,R,E,OptimOpt);
disp([R.MXL_d.bhat, R.MXL_d.std, R.MXL_d.IS.bhat, R.MXL_d.IS.std])
```

After the ordinary estimation every respondent gets draws of his or her own, around the posterior distribution of his or her coefficients, reweighted to the model, and the estimation goes on from the first estimates. The method and its code are those of HMXL, for a model without latent variables: [the next section](#importance-sampling-after-hmxl) says how it works and what the output means. `Results.IS` has the fields of `Results` (except `INPUT`), a table and a results file of its own (`MXL_d_IS_results_...`, `MXL_IS_results_...`; `OutputFilePrefix` gets the prefix `IS_`). The ordinary estimates stay in the usual fields. The warnings are `MXL:ISDrawSensitivity` (more draws are needed), `MXL:ISNotSettled` (the estimates are not final) and `MXL:ISNoStandardErrors` (with many correlated coefficients: the data do not determine their covariance matrix well enough for any standard error).

It works with constant, normal and lognormal coefficients (`Dist` -1, 0, 1), independent or correlated, with covariates of the means and of the scale, weights, missing answers and parameters held by `BActive`, in preference and in WTP space. `NLTVariables`, `ExpB`, `Spike` and other distributions stop with `MXL:ISSpecification` before the estimation.

Use it for every model that you report. `Results.IS.success` says whether the second estimation has returned a result; then look at `Settled`, at the warnings and at the last rows of the table. It matters most with correlated coefficients (`FullCov = 1`), in WTP space with a dispersed scale, when the output says that standard errors are smaller than possible or that few draws count for some respondents, and when the estimates change with `Seed1` by more than you can accept. The gain grows with the number of choices per respondent and with the standard deviations of the coefficients: the more the choices of a respondent say about his or her coefficients, the fewer of the ordinary draws count. With four choices per respondent and small standard deviations there is next to none.

### Checks

The ordinary draws in these checks are not aligned (`AlignDraws = 0`). The estimations with simulated data started from the true parameters.

The part of the error that comes from the draws, with 1024 draws per respondent. Distance: root mean square over the parameters, in standard errors. Standard errors: lowest and highest ratio. Both are relative to the mean of six estimations with many adapted draws, over four to six seeds (three in the last column of the first row).

| | Ordinary draws | `'fixed'` | `'diagonal'` | `ImportanceSampling = 1` |
|---|---|---|---|---|
| Demo data (789 respondents, 12 choice tasks), 6 independent coefficients | 0.30; 66–225% | 0.36; 14–111% | 0.26; 1–106% | 0.04; 99–104% |
| Simulated data (400 respondents, 8 choice tasks), 10 independent coefficients | 0.14; 83–120% | 0.57; 4–118% | 0.41; 1–110% | 0.05; 95–103% |

**Correlated coefficients** make the largest difference, because every element of the covariance matrix can fit the draws. Simulated data in WTP space: 200 respondents, 8 choice tasks, five normal WTP and a lognormal scale, all correlated (27 parameters). The third column has the log-likelihood at the same estimates, calculated with many adapted draws. There is no result without simulation for this model.

| | Log-likelihood in the output | The same with many adapted draws | Estimate of the last WTP | Standard errors of the five mean WTP |
|---|---|---|---|---|
| Ordinary, 1024 draws, three seeds | -1293.2 / -1293.7 / -1295.6 | -1306.9 / -1307.0 / -1306.4 | -1.09 / -1.11 / -0.74 | 0.05 to 0.15 |
| Ordinary, 8192 draws, two seeds | -1300.1 / -1300.3 | -1302.7 / -1302.4 | -1.10 / -1.12 | 0.11 to 0.18 |
| Importance sampling, 1024 draws, three seeds | -1301.4 / -1301.5 / -1301.5 | -1301.5 / -1301.4 / -1301.4 | -1.00 / -1.00 / -1.02 | 0.29 to 0.34 |

With 1024 ordinary draws the log-likelihood in the output is 11 to 14 points too high for these estimates, and their standard errors are half to a sixth of those with importance sampling. Importance sampling took two and a half to five minutes (four threads), the ordinary estimation half a minute with 1024 draws and two and a half with 8192.

**With many correlated coefficients** the ordinary draws end far from the best solution. In an applied model in WTP space with 17 correlated coefficients (170 parameters, 644 respondents with 12 choice tasks) three estimations with 65,536 ordinary draws, started from the best solutions with fewer draws, took 2.5 to 4.4 hours and reached -4921.1, -4922.2 and -4942.4 (all log-likelihoods here are calculated with the same 4 × 65,536 other ordinary draws per respondent). Importance sampling with 1024 draws took 21 minutes on a graphics card (RTX 3090). It reached -4869.6 from zero means and uncorrelated coefficients and -4869.8 from an earlier solution far from there. From another one it ended at -4880.3, in a local maximum: start such models from several points. (They need the graphics card: on twelve threads of a processor the first 20 of about 500 steps were not finished after ten minutes.)

The data do not determine all of these correlations. In 56 to 66 of the 153 directions in the covariance matrix of the coefficients the curvature of the likelihood is not told from zero, and more than a tenth of the variance of every parameter comes from them: nothing has a standard error (warning `MXL:ISNoStandardErrors`). Estimations of this model with 1024 to 16,384 ordinary draws do give standard errors. Those of the 17 means are typically three quarters of what is left even when these directions are held fixed. Such a model needs fewer correlated coefficients, not more draws. The [check before the estimation](#before-correlated-coefficients) says so within a minute: it finds 64 of these directions undetermined.

**Coverage.** Simulated data, 300 respondents, a lognormal coefficient of the cost, 1024 draws. The numbers are the share of the 95% confidence intervals that contain the true value: for the means / for the standard deviations.

| Simulated model (data sets) | Ordinary draws | `'diagonal'` | `ImportanceSampling = 1` |
|---|---|---|---|
| 6 independent coefficients, standard deviations 0.6 to 1.4, 8 choice tasks (40) | 95% / 95% | 94% / 92% | 95% / 95% |
| the same in WTP space, standard deviations twice as large, 12 choice tasks (40) | 78% / 82% | 95% / 95% | 95% / 96% |
| 10 independent coefficients, 8 choice tasks (40) | 94% / 94% | 84% / 79% | 94% / 96% |
| the first model with two of the standard deviations equal to zero (40) | 97% / 96% | 70% / 86% | 97% / 96% |
| 5 correlated coefficients, 8 choice tasks (50) | 96% / 94% | | 96% / 96% |
| the same in WTP space, standard deviations 1.5 times as large, 12 choice tasks (50) | 84% / 92% | | 94% / 97% |

In the second and the last model ordinary standard errors are typically 0.7 of the spread of the estimates over the data sets, and in 32 of 40 and 17 of 50 data sets one of them is smaller than possible (`SE / smallest possible`); with importance sampling none is. With two standard deviations equal to zero `'diagonal'` gives no estimates in 7 of 40 data sets. In the other 33 the intervals of the means of these two coefficients contain the true value in 14 of 66 cases, with `ImportanceSampling = 1` in 77 of 80, and their standard errors are typically 19 and 305 times smaller than with `ImportanceSampling = 1`. Intervals of standard deviations that are zero, and of those without a standard error because the data do not tell them from zero, are not counted: with `ImportanceSampling = 1` these are 4 of 240 in the first model, 19 of 400 in the third and 2 of 160 in the fourth.

`tests/bench_mxl_importance_sampling.m` repeats this calculation.

### Two other methods: 'diagonal' and 'fixed'

These refits keep the drawn values of the coefficients and move their distribution. `'diagonal'` is what `ImportanceSampling = 1` was in the versions up to 1.2.0. In the examples below, where every random coefficient varies much, both agree with the reference. **They can fail when a standard deviation is close to zero:** within a round the values of the coefficients are fixed and cannot come closer together, so that few of them count under a narrow distribution. The likelihood can then gain from the noise, the standard deviation shrinks further, and the standard errors of this standard deviation and of the mean of the same coefficient come out too small, sometimes by a factor of a hundred or more. The coverage above shows it for `'diagonal'` (two standard deviations equal to zero); for `'fixed'` the first table does, with standard errors down to 4% and 14% of the reference in the two data sets. Use these methods to repeat earlier results, with `AlignDraws = 0`.

```matlab
E.FullCov = 1;                 % correlated normal/lognormal coefficients
E.ImportanceSampling = 'fixed'; % one refit; reuse the pilot points by default
% E.ISNRep = 4096;             % optional separate refit budget
% E.ISSeed = 71629;            % optional independent refit scramble
E.RobustStd = 0;
E.HessEstFix = 5;
E.EffectiveMoments = 0;        % compare both fits on the underlying normal scale
R = MXL(INPUT,Results_old,E,OptimOpt);
if R.IS.success
    disp([R.DetailsA(:,3), R.IS.DetailsA(:,3)])       % SEs of means
    disp([R.DetailsV(:,3), R.IS.DetailsV(:,3)])       % SEs of marginal SDs
    disp([R.LatentCorrelations(:,3:4), R.IS.LatentCorrelations(:,3:4)]) % rho and SE
end
```

By default MXL fits ordinary SML only. Enabling this option retains the ordinary fit in the usual fields and adds a separate fit in `R.IS`. With display/export enabled it writes a second native workbook. An explicit `OutputFilePrefix` gets an `IS_` prefix for this file. `Drawskeep=1` is unnecessary. The IS table gives underlying normal means and positive SDs, including the log-scale parameters of lognormal tastes. Any pilot effective moments or robust SE settings apply to the pilot. The IS SEs use the inverse of its own final observed Hessian. The refit checks its final score against finite differences of the frozen criterion and records the discrepancy as `diagnostics.ScoreCheckStepSE`.

In `'fixed'` mode the proposal is the fitted latent population normal. At the pilot's draw count and seed the refit reuses its actual points, including signs of Cholesky columns. With a different count or IS seed it constructs a scrambled Sobol net using the pilot layout, skip and leap. The refit keeps coefficient values and conditional panel log probabilities fixed while estimating the population mean and covariance using density ratios. The refit caches latent points and panel log probabilities, with memory proportional to respondents × draws × random coefficients. It fits positive diagonal scales in log coordinates and returns the observed Hessian in the DCE parameter coordinates. Full covariance uses column-wise lower-triangular order. `DetailsVcov` and `DetailsVcor` are latent covariance and correlation. For full MXL, `LatentCorrelations` has columns [row, column, latent correlation, delta SE, two-sided p for zero correlation]. The results table and workbook include those pairs with their SEs, p-values and significance stars when inference is available. `DetailsV` reports marginal latent SDs with delta-method SEs, including the covariance among factor entries, and their Wald p-values and significance stars. Compare full runs with independent `Seed1` values and check the SE of the intended contrast.

Both methods support normal/lognormal random coefficients, respondent weights, whole omitted tasks, and preference or single-cost WTP space. Every respondent must have an observed task. Fixed coefficients, constraints, covariates of means or scale, partial choice sets and extra utility transformations raise `MXL:ISSpecification`. A numerical failure of the refit retains the pilot and records `R.IS.success=false` with a message.

`ImportanceSampling='diagonal'` follows Wiktor Budziński's five-round adaptive proposal. Within each round it fixes coefficient draws and conditional panel log probabilities and differentiates the population density in the importance weights. Each respondent's proposal mixes a population normal component (about 20%) and a Student t component with five degrees of freedom centered on the weighted draws. The actual mixture proportions account for rounding. The four adaptations after the first optimization update the proposals using the previous round's weights. `R.IS.Rounds` records each LL, optimizer exit flag, iterations and median ESS. Round LLs use different integration points. `R.IS.ESS` gives final respondent ESS. `RefreshStepSE` gives the SE-scaled change in score on new draws from the last proposal, using the final curvature. Repeat the full run with a different `ISSeed` to check both adaptation and fit stability. Changing `Seed1` additionally varies the SML pilot. Its default IS seed is 1234.

#### Correlated WTP example with a fixed population proposal

The example has 180 respondents, 12 binary choices per respondent, a normal WTP coefficient and a lognormal cost scale. The true correlation between WTP and **log** scale is 0.65, and the log-scale SD is 2.4. Each method uses the same simulated choices (data seed 918367) and starting coefficients. Each table cell containing two SEs gives results for independent respondent-specific Sobol scrambles, seeds 17431 and 71629, in that order.

| Estimation strategy | SE of mean WTP | SE of WTP SD | SE of latent correlation | Total seconds |
|---|---:|---:|---:|---:|
| Ordinary MXL, 512 draws | 0.0653 / 0.0722 | 0.0469 / 0.0408 | 0.1093 / 0.1124 | 1.81 |
| Pilot 512 + fixed IS 512 | 0.1581 / 0.1514 | 0.1518 / 0.1309 | 0.1454 / 0.1406 | 2.10 |
| Ordinary MXL, 4096 draws | 0.1828 / 0.1737 | 0.1289 / 0.1489 | 0.1723 / 0.1459 | 5.84 |
| Pilot 512 + fixed IS 4096 | 0.1690 / 0.1721 | 0.1414 / 0.1388 | 0.1507 / 0.1575 | 3.08 |
| Independent quadrature refit | 0.1727 | 0.1405 | 0.1575 | — |

All SEs use the inverse of the final observed Hessian. The marginal SD and correlation use the delta method with the full covariance of their Cholesky entries. The refit uses positive Cholesky diagonals. A pilot can have negative diagonals and represent the same covariance, so compare marginal SDs and correlations directly. The reference maximizes the panel likelihood by tensor Gauss–Hermite quadrature. Raising its order from 160 to 224 per axis and rotating the axes changed each of the three reference SEs by less than 0.12%.

Times are medians of six complete, warmed public `MXL` calls per strategy (three runs per seed), measured on one Intel i9-7900X with a two-worker thread pool, MATLAB R2026b, CPU, workbook export off. Both IS times include their 512-draw pilot, final Hessian and fresh-draw check. The IS stage alone took 0.32 s at 512 draws and 1.28 s at 4096. On this sample the 4096-draw fixed refit gave all three SEs within 5% of the reference on both seeds, at 53% of the total time of ordinary MXL 4096. Repeating the benchmark on a second computer reproduced the SEs and gave 3.11 s versus 6.19 s for these two strategies. Two scrambles on one dataset measure numerical sensitivity. Coverage requires repeated datasets.

With DCE, its tests and Tools on the path, run `comparison = test_mxl_frozen_draws(tempname)` to reproduce the timing and the SEs of all five distribution summaries. Calling the test without requesting an output runs only the regression checks.

#### Wide-scale WTP example with 'diagonal'

The example has 300 respondents, 12 tasks, four independent normal WTP parameters and a lognormal scale with log-SD 2.5. The historical global Sobol pilot uses 1000 draws. The following same-machine timings include the common pilot, its verification and export. Both second stages start at the same pilot solution.

| Fit | SE of mean opt-out constant | Range of WTP SEs relative to reference | Elapsed |
|---|---:|---:|---:|
| Ordinary SML, 1000 | 0.0404 | 20–38% | 20.1 s |
| Ordinary SML, 32768 | 0.1020 | 25–57% | 219.5 s |
| Adaptive IS, 5 × 1000 | 0.2016 | 98–105% | 29.3 s |

The independent reference uses 32768 fixed coefficient draws from one population proposal and gives 0.2064. Freezing just the original 1000 coefficient draws and reweighting their density already gives 0.2018. Current respondent-specific Sobol draws give ordinary-SML SEs of 0.0454 at 1024 and 0.0689 at 32768 for this constant. The small rotated step (0.23 SE) in the historical 32768-draw fit missed the curvature error.

Across 50 independent datasets from this wide-scale design, nominal 95% model-based intervals covered the eight WTP parameters in 146/400 cases with ordinary SML 1000 and 376/400 with adaptive IS. Intervals within each dataset share data. At log-SD 0.5, changing to IS in the control dataset changed the ten SEs by −7% to +3%. In a 13-dimensional empirical DEFRA fit, two 4000-draw adaptive runs gave median BHHH/H ratios of 0.90 and 1.01, yet coefficients differed by a median 2.52 and a maximum 37.38 times the larger SE. Check independent refits before reporting inference. Run `tests/test_mxl_importance_sampling` to reproduce the wide-scale example. `tests/test_mxl_frozen_draws` checks the public refit in both spaces with diagonal and full covariance against independently computed panel likelihoods, scores and finite-difference Hessians.

## Importance sampling after HMXL

```matlab
E.ImportanceSampling = 1;   % after the ordinary estimation the model is estimated once more
% E.ISNRep = 1024;          % draws per respondent, a multiple of 4 (default: NRep)
% E.ISNRepMax = 8192;       % largest mean number of draws per respondent (default: 8*ISNRep)
% E.ISSeed = 1234;          % seed of these draws
R.HMXL_d = HMXL(INPUT,R,E,OptimOpt);
disp([R.HMXL_d.bhat, R.HMXL_d.std, R.HMXL_d.IS.bhat, R.HMXL_d.IS.std])
```

The ordinary draws come from the distribution of the coefficients and latent variables in the population and are used in the same way for everybody. A respondent who chooses almost without error, for example one with a large scale in WTP space, has a likelihood that differs from zero for a few of them only. The simulated likelihood is then rough: different starting points end in different local maxima, and the Hessian measures the roughness, so the standard errors are too small. More draws help slowly.

With `ImportanceSampling = 1` HMXL first estimates the model as usual. Then every respondent gets draws of his or her own, around the posterior distribution of his or her coefficients and latent variables, reweighted to the model, and the estimation goes on from the first estimates. The likelihood is that of the same model; only its simulation is different.

- One eighth of the draws come from the model distribution, the others from two t distributions with five degrees of freedom that share the posterior between them, each with 1.25 times the covariance matrix of its part as the scale matrix. Two, because the posterior of a respondent is often skewed or has two peaks: the same choices fit a small scale, or a large one with coefficients within narrow limits. Every respondent has at least four independently randomized scrambled Sobol nets.
- Where fewer than a tenth of the draws count for a respondent, the weights of the draws say too little about his or her posterior, and the t distributions would stay where they are. They are then placed with Markov chains (64 chains of elliptical slice sampling, 240 steps at first and 90 more whenever the draws are adapted), which do not depend on where the t distributions were. This happens with many random coefficients and respondents who choose almost without error. The chains only place the draws: the likelihood comes from the reweighted draws, as for all others.
- When the parameters change, the drawn values of a coefficient follow its level (mean, covariates, latent variables) as far as makes the scores of this respondent least noisy: fully, as in the ordinary simulation, where the choices say little about the coefficient, and hardly at all where they say much (the "non-centred" and the "centred" form, and what is between them). The values of the other coefficients and of the latent variables follow as well, as far as this takes noise away. It matters most for constant coefficients and for those that hardly vary: their own values cannot stay behind when their level changes, and a respondent who chooses almost without error has sharp limits, which draws would cross. With correlated coefficients the others follow only the constant ones.
- A standard deviation close to zero (its variance is less than one standard error from zero, independent coefficients) gets draws in pairs of opposite values, with everything else the same. The likelihood does not depend on the sign of the standard deviation, and with such pairs the simulated one does not either (with several such coefficients: on a change of all their signs together; the pairs are complete when `ISNRep` is a multiple of 8, as 1024 is). Without them chance moves the estimate to another place between zero and this limit with every new set of draws, and with several such coefficients the estimation does not settle.
- With correlated coefficients (`FullCov = 1`) the estimation begins with steps of the EM algorithm, with new draws in every step: the means and the covariance matrix of the coefficients take the values that they have in the posterior distributions of the respondents. A maximization over the elements of the covariance factor with one set of draws fits the draws when there are many of these elements, and it ends easily at a matrix that is nearly singular. The EM steps lead to higher likelihoods from any start (they are made 1.8 times as long, which is faster, but single ones can lower the likelihood), and they get short where the choices of one respondent say little about a coefficient. When they do not gain much any more, steps of Newton's method take over, each a fifth of its full length, with the information that the respondents would give if their posterior distributions were normal. When the model has no other parameters (constant coefficients, covariates of the scale, latent variables), the estimates are the mean of the last 40 to 140 steps, over which the simulation errors average out, and the next two points do not apply. The Hessian then tells whether a step of Newton's method would still add one or more to the log-likelihood or move an estimate by 0.3 standard errors or more. If the likelihood is really higher there, with the same draws, the estimates move there, up to three times.
- Adapting the draws and maximizing the likelihood with new draws are repeated until the estimates move no more than new draws alone make them move, and the likelihood gains no more than that explains. Then the respondents who add most to the simulation error of the estimates get up to 256 times as many draws (`ISNRepMax` limits the mean; the aim is an error of about a fifth of a standard error in the noisiest parameters), all get twice as many as long as the estimates do not settle, and the two steps are repeated.
- Where the estimates need many more draws than that, the maximum is that of the likelihood with many sets of draws (up to 128), which are made and used one after another, in the memory of one. Newton steps find it: with the Hessian at hand a few evaluations are enough. They are repeated with other draws, and both times have to lead to the same estimates.
- The observed Hessian comes from central differences of the scores at the last solution, over half a standard error (given the other parameters) to both sides. It is the mean over at least two independent sets of draws, the later ones with more draws for the respondents who make it noisy, and over up to eight while it is not positive definite or other draws would change a standard error by more than 10 percent. When other draws would move the estimates by more than 0.3 standard errors, there are more draws, as far as `ISNRepMax` allows, and the last steps are repeated.
- For correlated coefficients without other parameters the Hessian needs no differences. The means and the covariance matrix are only in the normal density of the coefficients, so that it follows from the posterior distribution of every respondent and the first two derivatives of the probability of his or her choices ([Louis 1982](https://doi.org/10.1111/j.2517-6161.1982.tb01203.x)). The drawn values move with the parameters as the posterior distribution would if it were normal; then every draw says the same, up to what is not normal in the posterior, and little simulation noise is left. This matters with many coefficients: the choices of one respondent say something about a few directions only, and in the others the noise of a Hessian from differences is larger than the curvature.

`Results.IS` has the fields of `Results` (except `INPUT`), a table and a results file of its own (`HMXL_d_IS_results_...`, `HMXL_IS_results_...`; `OutputFilePrefix` gets the prefix `IS_`). The ordinary estimates stay in the usual fields. The end of the table reports

- `Importance sampling`: the draws per respondent, all sets together, and the sets for the Hessian; `Effective draws` (with many sets: those of one of them, times their number);
- `Simulation error`: how much the estimates would differ with other draws of the same number (their standard deviation over sets of draws, from the differences between the nets of each respondent, in standard errors), and how much the standard errors would (from the two halves of the draws). `Results.IS.SimulationSE`, `SimulationBias` and `SimulationErrorSE` have them for every parameter; the table counts the elements of the covariance matrix of the coefficients instead of those of its factor (the variances instead of the standard deviations). Above 0.3 standard errors or 30 percent the warning `HMXL:ISDrawSensitivity` asks for more draws;
- `LL with other draws` (`Results.IS.LLnew`): the log-likelihood at the estimates with draws made anew. It is a little lower than the maximum; much lower means that the estimates fit the draws and not the data;
- `Random part at zero`: coefficients whose random part the data do not tell from zero. For independent coefficients this means a variance less than one standard error from zero, for correlated ones a diagonal element of the covariance factor that has vanished (not when the model has no other parameters, see the next point). Zero is the edge of its range, so it stays at its estimate without a standard error; the other standard errors are calculated given it. (The curvature of the likelihood in such a variance is often lost in the simulation noise. In four simulated data sets in which it was not, a free variance changed the standard error of the mean of the same coefficient by 0 to 2 percent and those of other parameters by at most 8 percent.) The model with these coefficients constant (`Dist = -1`) gives next to the same results for the other parameters;
- `Weakly determined` (correlated coefficients): the number of directions in the covariance matrix of the coefficients in which the curvature of the likelihood is not told from its simulation error (`Results.IS.Weak`), in HMXL also turns of the covariance factor that leave the matrix next to the same. With many correlated coefficients there are often some: the estimated matrix is nearly singular, because a coefficient has next to no random part besides what the others explain, and the data do not tell how much this rest is, nor how it is correlated with that of another coefficient. The curvature of the likelihood is close to zero there, sometimes below zero, so that the Hessian would not be positive definite and nothing would have a standard error. Only when this is so, or when other draws would change a standard error by more than 30 percent, the curvature in these directions is raised to twice its simulation error, at most to the value of a standard error as large as the matrix itself. **A parameter of whose variance more than a tenth comes from these directions has no standard error**, be it a mean, a standard deviation, a correlation or a moment of a lognormal coefficient (`EffectiveMoments = 1`); those of the others would be at most 5 percent smaller without them. When the curvature is further below zero than the simulation error explains, and a change as large as the matrix itself would add more than 0.05 to the log-likelihood, the solution is not a maximum. MXL then calculates the likelihood along this direction. If it rises by 0.5 or more, the estimation goes on from the higher point; if not, the data do not determine the direction, and it counts as weakly determined too. In HMXL nothing has a standard error then. `Results.IS.ObservedHessian` is the Hessian before the change.

The warning `HMXL:ISNotSettled` says that the estimates are not final: they were still moving in the last round, or the log-likelihood with other draws is much lower, or after the last of these steps for correlated coefficients another one would still raise the log-likelihood (`Results.IS.Gain`, `Results.IS.LastStep`). Use more draws; with many correlated coefficients the data may not support all the correlations.

The option works with constant, normal and lognormal coefficients (`Dist` -1, 0, 1), independent or correlated with each other (`FullCov` 0, 1; not 2, correlated with the latent variables), with covariates of the means and of the scale, weights, missing answers and WTP space. Other settings stop with `HMXL:ISSpecification` before the estimation. It uses the CPU, an open parallel pool or the graphics card, as `EstimOpt.GPU` says. The starting point matters as in every hybrid model: importance sampling removes the false maxima that come from the draws, not those of the likelihood itself.

### Checks

Three simulated data sets of 120 respondents with 8 choice tasks: a status quo coefficient (WTP) with a standard deviation of 3, a lognormal scale with a standard deviation of the logarithm of 1.5, a constant attribute coefficient, and one latent variable with three indicators. In the reference the likelihood is calculated without simulation, on a grid of 101 × 51 values of the two random coefficients and 13 of the disturbance of the latent variable. The numbers for the three data sets are separated by slashes.

| | SE of the mean of the status quo coefficient | SE of its interaction with the latent variable | Range of 15 SE relative to the grid | Largest distance of an estimate from the maximum of the grid | Time, s |
|---|---|---|---|---|---|
| Ordinary, 1024 draws | 0.118 / 0.163 / 0.078 | 0.099 / 0.151 / 0.110 | 33–105% / 32–104% / 23–103% | 1.52 / 0.88 / 1.14 SE | 14 / 11 / 12 |
| Ordinary, 8192 draws | 0.103 / 0.179 / 0.082 | 0.084 / 0.169 / 0.074 | 28–103% / 35–102% / 18–102% | 0.25 / 0.39 / 0.21 SE | 103 / 82 / 92 |
| Importance sampling, 1024 draws | 0.257 / 0.399 / 0.346 | 0.299 / 0.474 / 0.429 | 98–101% / 96–102% / 99–103% | 0.05 / 0.05 / 0.15 SE | 22 / 22 / 21 |
| Grid | 0.258 / 0.402 / 0.343 | 0.298 / 0.477 / 0.418 | | | |

The range and the distance are those of 15 of the 16 parameters. The grid is still coarse for the constant attribute coefficient, because the limits between the choices of a respondent with a large scale fall between its points: its standard error is 0.087, 0.093 and 0.103 here, 0.085, 0.082 and 0.052 with 51 × 26 values, and 0.072, 0.092 and 0.068 with importance sampling (0.075 in the first data set with eight times as many draws). Neither the estimates nor the log-likelihood tell that the ordinary standard errors are wrong: the log-likelihoods of the four calculations differ by less than 1. The check against the smallest possible standard error does (SD/√N is 0.21, 0.32 and 0.28 here). The time of importance sampling does not include the ordinary estimation that it starts from (four threads of an Intel i9-13900KS).

With six different seeds the estimates of another data set (200 respondents, 8 tasks, 1024 draws per respondent) differ by 0.04 standard errors (median over the parameters of the standard deviation over seeds; the largest is 0.08), as the reported simulation error says (0.03 and 0.08), and the standard errors by 0.4% (at most 2.4%).

The coverage of the 95% confidence intervals was calculated with 200 simulated data sets, 40 for each of five models in WTP space with a lognormal scale (200 respondents, 8 choice tasks, four or five random coefficients, one or two latent variables). Each was estimated with 1024 ordinary draws and then with importance sampling, which started with 1024 draws per respondent and used more where the estimates or the Hessian needed them (on average 1024 to 1078 in the median data set of a model, at most 8192). The table has the share of the intervals that contain the true value, with ordinary draws / with importance sampling; a standard deviation that has no standard error in most of the data sets, because they do not tell it from zero, is left out. The row with correlated coefficients was calculated with version 1.3.0, the others with version 1.2.0, whose method for independent coefficients is the same. The share of one parameter in 40 data sets has a standard deviation of 3.4 percentage points.

| Standard deviations of the status quo coefficient and of the log scale | Mean of the status quo coefficient | Means and standard deviations of all coefficients | All parameters |
|---|---|---|---|
| 2 and 1.2 | 68% / 98% | 80% / 97% | 85% / 96% |
| 4 and 2 | 33% / 98% | 61% / 96% | 77% / 95% |
| 2 and 1.2, correlated coefficients | 65% / 98% | 77% / 96% | 83% / 95% |
| 3 and 1.5, two latent variables | 40% / 100% | 63% / 95% | 81% / 95% |
| 3 and 1.5, two other standard deviations are zero | 58% / 93% | 71% / 94% | 78% / 94% |

All 200 estimations with importance sampling settled. Standard deviations that the data do not tell from zero have no standard error, and with correlated coefficients the mean of the third coefficient has none in 3 of the 40 data sets and its standard deviation in 2, because they depend on correlations that the data do not determine; such intervals are not counted. The check against the smallest possible standard error finds the ordinary ones too small in 198 data sets, those of importance sampling in none. The ordinary draws also make the scale too large and too dispersed: with two latent variables the mean and the standard deviation of its logarithm are both 1.81 on average, where the true values are 1.5, and importance sampling gives 1.59 and 1.54. The second stage took about twice as long as the ordinary estimation, with correlated coefficients four to five times as long. `tests/bench_hmxl_importance_sampling.m` repeats the calculation.

An applied model in WTP space (1106 respondents, nine random coefficients and two latent variables with nine indicators, 87 parameters with standard errors; five of the nine standard deviations are not told from zero) takes 9 minutes after the ordinary estimation, on a graphics card (RTX 3090) and with 1900 draws per respondent on average. The estimates are within 0.21 standard errors of those of a separate program written for this model, which used 33,000 draws per respondent and the mean over three sets of draws. The standard errors are 86–122% of those of that program (median 100%). With 40,000 ordinary draws per respondent the standard error of the mean of the status quo coefficient was 0.38 of the smallest possible one.

## Earlier simulator comparisons

The tables below report separate empirical checks. Their comparison metrics differ from coverage of model-based SEs.

Respondent weight concentration in DEFRA (263 respondents, 13 attributes, 1000 scrambled Sobol draws):

| model | median | 5th pct. | min | below 10 draws | median SE(BHHH)/SE(H) |
|---|---|---|---|---|---|
| preference space, normal cost | 130 | 39 | 3.4 | 1.1% | 1.03 |
| preference space, lognormal cost | 152 | 48 | 9.6 | 0.4% | 1.09 |
| WTP space, normal cost | 129 | 12 | 1.6 | 3.8% | 1.23 |
| WTP space, lognormal cost | 182 | 5.0 | 1.3 | 10.3% | 4.22 |

Local rotated-block steps and actual differences between full fits on different sequences, expressed in SEs:

| model | draws | predicted shift | largest actual | median actual |
|---|---|---|---|---|
| demo MXL_d, preference space | 500 | 0.8 - 1.8 SE | 3.0 SE | 0.26 SE |
| demo MXL_d, preference space | 2000 | 0.2 - 0.6 SE | 0.5 SE | 0.15 SE |
| DEFRA, WTP space, lognormal cost | 1000 | 1.3 - 7.9 SE | 24.0 SE | 1.8 SE |
| DEFRA, WTP space, lognormal cost | 5000 | 0.8 - 1.6 SE | 14.7 SE | 1.1 SE |

Hybrid-model checks on the toolbox demo data (500 draws):

| model | draw dimensions | effective draws | below 10 | shift, worst | shift, median | SE(BHHH)/SE(H) |
|---|---|---|---|---|---|---|
| MXL_d, no indicators | 6 | 43 of 500 | 3.9% | 1.80 SE | 0.41 SE | 0.94 |
| HMNL, one indicator | 1 | 125 of 500 | 0% | 0.03 SE | 0.006 SE | 0.93 |
| HMNL, five indicators | 1 | 125 of 500 | 0% | 0.03 SE | 0.001 SE | 1.12 |
| HMNL, five indicators, WTP space | 1 | 75 of 500 | 0.4% | 0.12 SE | 0.04 SE | 1.07 |
| HMXL, five indicators | 7 | 23 of 500 | 16.7% | 1.29 SE | 0.20 SE | 0.99 |
| HMXL, five indicators, WTP space | 7 | 23 of 500 | 18.5% | 3.02 SE | 0.38 SE | 0.98 |
| HMXL, WTP space, lognormal cost | 7 | 23 of 500 | 19.1% | 3.87 SE | 0.33 SE | 0.96 |

## Layout and reproducibility

Tools' `dceQuasiDraws` supplies QMC estimators and blocked demand simulations.
For scrambled Sobol, respondent position i uses substream i of a seeded
`mrg32k3a` stream to construct its own MATLAB `MatousekAffineOwen` scrambling.
Its first R points stay unchanged when R increases, NP increases at the end,
or evaluation is split into blocks. The caller's random stream is restored.
Keep seed, dimensions, skip/leap and respondent ordering fixed for paired
comparisons. These are positional indices, not respondent identifiers;
reordering/subsetting data can change assignments. Explicitly unscrambled
Sobol (`Draws=5`) uses a common deterministic net across respondents, whose first
point is 0 in every dimension, about 8 standard deviations below the mean. With few
draws it matters: in a hybrid model with 256 draws the log-likelihood was 3 to 4
points off, against less than 0.1 with `Draws=6`. Prefer `Draws=6`. GMXL, whose scale
is normalised over respondents, needs draws that differ between them and uses
`SobolLayout='global'` with `Draws=5`. So do MIMIC and HMNL when their starting values
have no latent variable (the default ones of MIMIC, and those of HMNL from MNL): with
the same draws for all respondents the optimizer could not leave them.

Halton draws (`Draws=3`, or `Draws=4` with RR2 scrambling) are deterministic:
the seed does not change them. `EstimOpt.HaltonShift = 1` randomizes them by a
Cranley-Patterson rotation: one uniform shift per dimension, drawn from a
`mrg32k3a` stream seeded by `Seed1`, added modulo 1 to every point. Fits with
different seeds then use independent randomized nets of the same sequence,
which repeated-fit comparisons of simulation error need, as in Czajkowski and
Budziński (2019). The default `HaltonShift = 0` keeps the plain sequence, so
earlier Halton fits are unchanged; Sobol draws ignore the option.

Modified Latin hypercube sampling (`Draws=7`, MLHS of Hess, Train and Polak
2006, as in Biogeme) gives each respondent and dimension the R points
(r-1+ξ)/R, r = 1..R, with one uniform shift ξ, in random order. Respondent
position i uses substream i of a `mrg32k3a` stream seeded by `Seed1`, so the
draws do not depend on NP or on block evaluation, and different seeds give
independent draw sets. Skip, leap and `HaltonShift` do not apply. `Draws=2`
(Latin hypercube through `lhsnorm`) differs: each point has its own position
within its stratum. `Draws=1` and `2` are taken from a stream seeded by `Seed1`.
Whatever the type of draws, the models put back the random stream of the caller.

Output retains R consecutive rows per respondent and the existing dimension
order. Exact uniform endpoints become `eps/2` and `1-eps/2` before inverse-CDF
transforms; interior points are unchanged. This keeps the first Sobol point
instead of dropping it to avoid infinity. The finite endpoint convention
particularly matters for unscrambled Sobol; scrambling is the default.

The new grid changes the simulated objective even at the same seed and R.
To reproduce an old estimation grid, supply its settings explicitly:

```matlab
E.Draws = 6;
E.NRep = 1000;             % actual old count
E.HaltonSkip = 1;          % actual old skip
E.HaltonLeap = 0;
E.SobolLayout = 'global';  % one scramble, consecutive respondent blocks
E.Seed1 = 179424673;       % actual old seed
```

Global blocks are not nested per respondent as R changes. Saved MMDCEV fits
without a layout field retain this historical taste-draw layout if their draws
must be reconstructed for demand. Keep original draws and package versions
for full historical replication.

MDCEV demand defaults to 512 simulations. MMDCEV defaults to the largest power
of two not exceeding `min(512,NRep)`; explicit NSim is unchanged. Demand errors
use observation/task positions and an independent seed: `Seed2` modulo 2^32,
or `Seed1+104729` modulo 2^32 when Seed2 is absent. This avoids reusing taste
scrambles. After Sobol or Halton taste draws the errors of MMDCEV take the
dimensions of the Sobol sequence that follow the NVarA ones of the tastes: two
scrambles of the same dimension are functions of each other, so errors in the
dimensions of the tastes are not independent of them. Simulations remain blocked
in memory; the new demand randomization changes predictions relative to the
earlier global-RNG implementation.

Hybrid latent normalization still depends on sample/draw moments despite
nested draws. Use `hybrid_rebase_start` where applicable when moving a fitted
point to a new grid. Nesting removes neither this mapping nor sensitivity checks.

Tests: `Tools/tests/test_dceQuasiDraws` checks defaults, balance, prefix/block
invariance, seeds, legacy equality and endpoints. `tests/test_sobol_draws`
checks likelihood gradients, public hybrid defaults and demand budgets/blocks.

Validated on MATLAB R2026b (2026-10-27): the generator and new draw tests above,
plus `test_hybrid_estimators`, `test_hybrid_public_options`,
`test_hlc_cutoff_output` and `test_vce_estimators` passed. These small synthetic
fixtures check numerical paths and option handling, not statistical identification
or sufficient simulation accuracy for an empirical application.

References: [MathWorks sobolset](https://www.mathworks.com/help/stats/sobolset.html),
[Owen, On dropping the first Sobol' point](https://arxiv.org/abs/2008.08051).

# Blocked hybrid likelihoods

Update **both DCE and Tools**. Add both repositories (including subfolders) to
the MATLAB path. Tools supplies `hybridLatentMoments`.

HMXL, HMNL, MIMIC and HLC now evaluate respondent blocks. The default path
keeps the existing likelihood arguments and respondent-level output order.
It supports normal, lognormal and fixed choice coefficients, preference/WTP
space, varying mean/scale covariates, latent scale effects, missing choice
tasks/alternatives and missing measurement items. HMXL supports FullCov 0/1/2,
including analytical derivatives with multiple correlated latent errors.
HLC continues to expose a value-only likelihood.

The shared measurement kernel handles OLS, multinomial logit, ordered probit,
Poisson, negative binomial, ZIP and ZINB. Each estimator's existing input
validation still applies. Other choice distributions retain the legacy path.

See the [estimation guide](ESTIMATION.md) for informed starts, draw counts,
active-coordinate optimization, curvature reuse and cheap screening.
The [optimizer validation report](OPTIMIZATION_VALIDATION.md) separates
measured performance from recommended practice.

## Options

- `EstimOpt.GPU = 'auto'` (default): compare warmed CPU and GPU evaluations,
  require numerical agreement, and use GPU only if at least 10% faster.
  Value-only and gradient decisions are separate.
- `EstimOpt.GPU = 'cpu'` or `0`: CPU only, using an existing process pool if
  present. No pool is created by the likelihood.
- `EstimOpt.GPU = 'gpu'` or `1`: request GPU after the same numerical check.
  An unavailable/unsupported device or insufficient GPU memory falls back to
  CPU. Calculations remain double precision.
- `EstimOpt.HybridBlockSize`: optional positive integer overriding automatic
  block sizing. `0` selects the old implementation for diagnostic comparisons,
  including its known numerical defects; it is not the recommended default.
- `EstimOpt.HessEstFix = 5`, the default: HMXL, HMNL and MIMIC use central differences
  of their analytical gradients through Tools' `hessianFromGradient`, with
  observation weights and inactive-parameter handling. In HLC, which has no
  analytical gradient, these are differences of the log-likelihood
  (`hessianFromValues`); `HessEstFix = 3` is slower and more exact there. The usual robust
  covariance option remains applicable. `HessEstFix = 0`, the default until December
  2026, is changed to 5 or 3, with a message, where the matrix
  the optimizer returns gives no valid standard errors: with `ConstVarActive = 1`,
  `NumGrad = 1` and L-BFGS, with weights and a user-supplied Hessian, and when an
  `OutputFcn` stops the optimization. It is not
  changed with a trust-region algorithm and `OptimOpt.Hessian = 'user-supplied'` without
  weights: the models supply BHHH, so the standard errors are BHHH, too, as the output
  says. With `Dist = 2` the simulated
  likelihood has a kink wherever a draw crosses zero: `HessEstFix` 3 and 5 can give no
  standard errors then (NaN), only BHHH (`HessEstFix = 1`) does not depend on second
  differences.

- `EstimOpt.ImportanceSampling = 1` (HMXL): estimate the model once more, from the
  ordinary estimates, with draws made for each respondent; `ISNRep`, `ISNRepMax` and
  `ISSeed` are its options and `Results.IS` its results. See
  [DRAWS.md](../DRAWS.md#importance-sampling-after-hmxl). The code is
  `hybrid_importance.m`, `hybrid_is_block.m`, `hybrid_is_chains.m`, `hybrid_flat_directions.m`,
  `hybrid_weak_directions.m` and `hybrid_relative_factor.m`; `importance_draws.m`, `importance_results.m` and
  `importance_weak.m` check the options and prepare the output. MXL uses the same code, as a model without latent
  variables (`MXL/mxl_importance.m`); `MXL/mxl_choice_curvature.m` has the second derivatives of the choice
  probabilities for the Hessian with correlated coefficients. Tests: `tests/test_hmxl_importance_sampling.m` and
  `tests/test_mxl_is_respondent.m`.

`clear hybrid_likelihood` releases the current cache and resets GPU selection.
Changed data, options, model or process pool replace the cache; changed
parameters reuse it. A GPU device change resets its resident copy and decisions.

## Data, options, parameters and tables

### Data

`INPUT.Xstr` (structural equations), `INPUT.Xmea` (indicators) and
`INPUT.Xmea_exp` (covariates of the measurement equations) describe the
respondent and are repeated in all rows of the respondent. MIMIC, HMNL and HMXL
read them from the first row that is used (`INPUT.MissingInd = 0`); what the rows
of a choice task without an answer hold does not matter. An indicator that is
NaN is missing: it adds nothing to the likelihood. That is possible for OLS and
ordered probit; with the other types it is an error.

### Options

Fields of `EstimOpt`, all optional. MIMIC ignores those that concern choices.

| Field | Default | Meaning |
|---|---|---|
| `NLatent` | 1 | number of latent variables |
| `MeaSpecMatrix` | 0 | type of each indicator (or one number for all): 0 OLS, 1 MNL, 2 ordered probit, 3 Poisson, 4 negative binomial, 5 ZIP, 6 ZINB |
| `MeaMatrix` | ones | `NLatent` x indicators, 1 where the latent variable enters the equation of the indicator |
| `MeaExpMatrix` | ones | one element per indicator, 1 where `INPUT.Xmea_exp` enters its equation |
| `StrNorm`, `MeaExpNorm` | 1 | one element per column of `Xstr` / `Xmea_exp` (or one for all): 1 standardises the column (mean 0, standard deviation 1), so that its coefficient is the effect of one standard deviation; 0 leaves it as it is |
| `StrMatrix` | - | `NLatent` x columns of `Xstr`, or one column for all covariates: 0 leaves the covariate out of the structural equation |
| `LVMatrix` | - | `NVarA` x `NLatent`: 0 leaves out the interaction of the attribute with the latent variable |
| `IndicatorReliability` | [] | for latent variables with one indicator: the share of the variance of the answer that is the latent variable and not error. It sets the loading. []: 0.5, a loading of 1 for an ordered indicator, where the data cannot tell the loading; a number above 0 (or one for each latent variable) holds the loadings of all latent variables with one indicator; 0 holds none ([How many indicators](#how-many-indicators)) |
| `ScaleLV` | 0 | 1: the latent variables enter the scale of utility as well, as `exp(b*LV)` |
| `Dist` | 0; HMXL in WTP-space: 1 for the monetary attributes | HMXL: -1 constant, 0 normal, 1 lognormal, 2 normal censored at zero; HMNL transforms the coefficient, which varies with the latent variables only: 0 and -1 as it is, 1 its exponent, 2 `max(b,0)`. Other values are an error |
| `CountCut` | 80 | larger counts are set to it (types 3-6) |
| `MissingIndMea` | - | 1 marks an indicator as missing in addition to NaN and Inf; the size of `INPUT.Xmea`, or one row per respondent |
| `NamesLV`; `NamesStr`, `NamesMea`, `NamesMeaExp` | `LV 1`, ...; numbers | names in the tables |
| `MaxAbsB` | 1000 | HMNL and HMXL reject a point with a larger parameter (in absolute value), also when the maximum lies there: rescale the variable or raise the limit. Starting values beyond it are an error |
| `RealMin` | 0 | 1: floor of `realmin` for the simulated probability; 2 and 3: penalties and floors (`ProbMin`, 1e-300) instead of rejected points, 3 also limits the gradient (`MaxAbsGrad`) |
| `MaxExp`, `SigmaMin` | 50, 1e-8 | limits of the exponents of thresholds and `sigma` |

What `StrMatrix` and `LVMatrix` leave out is held at zero. If you give starting
values (`Results.<model>.b0`), it is held at the value you give there, as is every
parameter with 0 in `BActive`.

### Order of the parameters

`Results.bhat`, `b0` and `BActive` hold, matrices by columns:

1. the means of the `NVarA` coefficients;
2. HMXL only: `FullCov = 0` the `NVarA` standard deviations; `FullCov = 1` the lower
   triangle of the Cholesky factor of the coefficients; `FullCov = 2` the lower
   triangle of the factor of the coefficients followed by the errors of the latent
   variables, without the diagonal elements of the latter (fixed at 1);
3. the effects of `INPUT.Xm` on the means (`NVarA` x columns of `Xm`);
4. the interactions with the latent variables (`NVarA` x `NLatent`);
5. the covariates of scale `INPUT.Xs`, then with `ScaleLV = 1` the latent variables
   in scale;
6. the structural coefficients (columns of `Xstr` x `NLatent`);
7. one block for each indicator. OLS: constant, loadings, covariates, log of sigma.
   MNL: constant, loadings, covariates for the second, third, ... category. Ordered
   probit: loadings, covariates, first threshold, logs of the increments of the
   next ones. Poisson: constant, loadings, covariates; negative binomial: the same
   and the log of theta. ZIP and ZINB: constant, loadings, covariates of the logit of
   an excess zero, then the block of the Poisson or the negative binomial model.

MIMIC has parts 6 and 7 only.

### Reading the tables

- Every latent variable has mean 0 and standard deviation 1 over respondents and
  draws. Loadings and interactions are effects of one standard deviation.
- The rows `Sigma` (OLS) and `Theta` (negative binomial, ZINB) hold the natural
  **logarithm** of the parameter. Report its exponent. Their stars test whether
  sigma or theta equals 1, which is rarely of interest.
- `Cutoff 1`, `Cutoff 2`, ... are the thresholds themselves, with standard errors by the
  delta method, not the increments of `bhat`.

### How many indicators

Three indicators or more for each latent variable are safe, two are usually enough. With one, the size of its effects on preferences
cannot be estimated. Behind an ordered answer there is `y = l*LV + e`, where `LV` and `e` have the variance 1, and a random coefficient is
`b = m + g*LV + u`. All that data can tell about the two together is how strongly `b` goes with the answer:

    g * l/sqrt(1+l^2),     the effect on b that goes with one standard deviation of the answer.

A small loading `l` with a large `g` gives the same likelihood as a large one with a small `g`, because nobody can see in a single answer how much of it
is the attitude and how much is measurement error. This is well known in factor analysis and structural equation modelling
([Bollen 1989](https://doi.org/10.1002/9781118619179), [Vij and Walker 2014](https://doi.org/10.4337/9781781003152.00031) for hybrid choice models).

**The output of a simulated model does not show it.** The curvature that the noise of the draws has looks like information. 400 simulated respondents with one ordered
indicator, 1024 draws, right values: loading 1, interaction -1, and -0.71 for one standard deviation of the answer:

| Starting value of the loading | Log-likelihood | Loading (SE) | Interaction (SE) | Interaction x l/sqrt(1+l^2) |
|---|---|---|---|---|
| 0.5 | -2625.9 | 0.71 (0.16) | -1.12 (0.10) | -0.65 |
| 1 | -2626.1 | 1.12 (0.47) | -0.89 (0.12) | -0.66 |
| 3 | -2626.3 | 6.71 (5.77) | -0.68 (0.09) | -0.67 |

Importance sampling does not show it either. In the demo (HMXL with correlated coefficients) it gives a loading of 0.38 with a standard error of 0.06, although the log-likelihood is the same with other loadings: -7933.4, and -7933.1 and -7932.9 with
the loading held at 0.71 and 0.89. DCE therefore counts before the estimation of MIMIC, HMNL, HMXL and HLC what data can determine
in the model (`hybrid_identification.m`: the rank of the matrix of derivatives of the means, variances and covariances of coefficients and answers).

- **A loading that no data can tell is held**, with the warning `<MODEL>:OneIndicator` and the row `One indicator` in the results file. The value follows from
  `EstimOpt.IndicatorReliability`, the share of the variance of the answer that is the latent variable: 0.5 unless you set it, which is a loading of 1 for an ordered
  indicator. The log-likelihood, the signs and the z statistics of the interactions do not depend on this value, apart from the noise of the draws. Their sizes do: they are proportional to `1/sqrt(r)`.
  HLC is an exception: the class probabilities are not linear in the latent variable, and their shape says a little about the loading. In the demo the log-likelihood is -8635.7 when the loading is estimated (0.30 with a
  standard error of 0.32), -8638.0 with a reliability of 0.5 and -8644.9 with 0.8.
- **What to report.** The table `Effects of one SD of the answer` in the output of HMNL and HMXL (`Results.AnswerEffects`): by how much a coefficient is higher among respondents whose answer is one
  standard deviation higher, with standard errors. It does not depend on the reliability that is assumed. The effects are the interactions multiplied by the factor in the row `One indicator`,
  `l/sqrt(l^2+v)` with the estimated loading `l` and variance of the error `v` (1 in an ordered probit, `pi^2/3` in a logit, sigma squared in an OLS equation). For an ordered indicator
  the factor is `sqrt(r)`, 0.71 by default, and the standard deviation is that of the normal variable behind the categories. With covariates in `Xstr` or `Xmea_exp` the table compares respondents with the same covariates.
  For a lognormal coefficient the effect is on its logarithm, as in the table of interactions; with `ScaleLV = 1` the last row is the effect on scale. HLC has the factor only, for the effects on the classes.
- **If you report the interactions, state the reliability that you assume.** The usual way in structural equation modelling is to fix it at a value from elsewhere, for example how well answers to the same question agree when it is asked again
  ([Hayduk and Littvay 2012](https://doi.org/10.1186/1471-2288-12-159); in a choice model [Temme, Paulssen and Dannewald 2008](https://doi.org/10.1007/BF03343535), who assume 0.8). `EstimOpt.IndicatorReliability = 0.7` holds the loadings of all latent variables with one indicator at such a value.
  The standard deviations of the coefficients are what the latent variables leave, so they depend on `r`, too; `g^2 + sd^2` does not.
- **Some models determine the loading of a single indicator by assumption**: covariates in `Xstr` that do not change the coefficients directly (`Xm`); coefficients that vary with the latent
  variable only (constant ones, all in HMNL); two or more coefficients that have no other correlation (`FullCov = 0`). The output says so. If the coefficients are correlated for other reasons as well, the model takes
  this for the effect of the latent variable, and the loading and the interactions come out wrong, with small standard errors. In 40 simulated data sets with a correlation of -0.6 between two coefficients the median loading was
  0.43 instead of 1 and the mean interactions were -0.91 and 0.92 instead of -0.5 and 0.5; their 95% intervals held the right values in 5% and 8% of the sets. Allow these correlations (`FullCov = 1`, or `Correlated` for some of
  them); the loading is then held. The effects of one standard deviation of the answer were right also without them (-0.36 and 0.37 instead of -0.35 and 0.35).
- **HMNL gives all the differences between respondents to the latent variables**, also those that have nothing to do with the answers. A latent variable then stands for the largest difference in
  preferences, and its loading, its interactions and the table of effects can all be wrong, with small standard errors. Means of 20 simulated data sets with 500 respondents, 8 choices and one ordered indicator:

  | Other variation of the two coefficients (SD) | Effects of one SD of the answer, right | HMNL | HMXL with `FullCov = 1` | Log-likelihood, HMXL - HMNL |
  |---|---|---|---|---|
  | 1 and 1 | -0.35 and 0.35 | -0.39 and 0.32 | -0.36 and 0.35 | 78 |
  | 1.5 and 0.6 | 0 and 0.35 | -0.18 and 0.03 | 0.02 and 0.35 | 74 |

  The loading in HMNL was 0.44 and 0.13 instead of 1. Three indicators did not help: the mean loadings were 0.53 and 0.16, and the interactions in the second case -1.41 and 0.26 instead of 0 and 0.5.
  Use HMXL when preferences may also differ for other reasons, and HMNL for its starting values.
- Other parameters that no data can tell, for example those of a latent variable with two indicators in MIMIC without `Xstr`, get the warning `<MODEL>:NotIdentified`; nothing is held.

A large share of error cannot go with a strong relation: when the coefficient goes with the answer more closely than `sqrt(r)`, its own standard deviation is estimated at zero and the
fit gets worse. Use a larger `r` then. `Results.Identification` has the details, `hybrid_answer_effects.m` the formulas of the table.

## Memory and normalization

Latent variables retain the **global** mean and sample standard deviation over
all respondents and draws, with denominator `NP*NRep-1`. They are never
normalized independently within blocks. Tools computes the centered moments
of structural covariates and draws without expanding the covariates. Those
small moments give the normalization derivatives for each current parameter
vector. Structural and latent covariance scores are contracted after weighting
by the joint choice/measurement posterior, avoiding global derivative tensors.

Measurement categories also come from the whole sample. A block containing
only one category, a singleton respondent or missing measurements cannot
change the parameter layout. Draw-level likelihoods and measurement scores
exist only for the current block. The page-based choice kernel is shared with
the existing GPU MXL implementation.

The original draws remain resident, with one copy per process worker; this is
not shared physical memory. The change concerns likelihood and score
evaluation, not posterior-score/R-squared reporting or all legacy distribution
paths. GPU results are gathered before returning to the optimizer.

## Correctness fixes

Missing measurement items contribute a neutral probability and zero score
for every measurement type. Ordered-probit upper tails avoid subtraction of
two CDFs close to one. Derivatives respect clipped thresholds/scales and the
`RealMin >= 2` probability floor: a locally constant floored objective has
zero derivative. A mining check found two floored respondents for whom the
old code returned nonzero scores, while all other scores agreed.

MIMIC's null-model initialization now calls the existing `LL_hmnl0` function;
the previous name did not exist. Its numerical Hessian is stored in
`Results.hess` rather than `Results.jacobian`. Pseudo-random and Latin
hypercube draws now retain exactly the latent dimensions, as its existing
quasi-random path already did.

See [measured results and reproduction](VALIDATION.md).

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

# MDCEV and mixed MDCEV: blocked likelihoods

Update **both DCE and Tools**, including their subfolders on the MATLAB path.
These are the volume-choice estimators currently provided by DCE. They share
one double-precision likelihood/score implementation; their public arguments
and output ordering are unchanged. MDCEV returns one negative log likelihood
per task, and MMDCEV returns one per respondent after joint panel integration.

## The model, the data and the options

`MDCEV` and `MMDCEV` estimate the multiple discrete-continuous extreme value
model of Bhat (2008, Transportation Research Part B 42, 274-303) without an
outside good. In a choice task a person divides a budget between K goods with
prices p_k and chooses the quantities x_k that maximise

    U(x) = sum_k gamma_k/alpha_k * psi_k * ((x_k/gamma_k + 1)^alpha_k - 1),
    psi_k = exp(b'z_k + sigma*e_k),

with alpha_k < 1, gamma_k > 0 (for alpha_k = 0 the term is
gamma_k*psi_k*log(x_k/gamma_k + 1)) and independent standard extreme value
errors e_k. A task contributes the probability of its expenditure pattern,
eq. (19) in the author's final version of the paper, with
V_k = b'z_k + (alpha_k - 1)*log(x_k/gamma_k + 1) - log(p_k) (eq. 10) and
c_k = (1 - alpha_k)/(p_k*(x_k + gamma_k)) (eq. 18); a good counts as consumed
when its quantity is above zero. MMDCEV gives the coefficients b a normal or
lognormal distribution over respondents and integrates the product of the
probabilities of a respondent's tasks over `NRep` draws.
`tests/test_mdcev_reference.m` compares both likelihoods with a loop written
from these equations, the demand solver with the enumeration algorithm of
Pinjari and Bhat (2011), and estimates with the values used to simulate data.

What follows from this:

- The likelihood is a density of expenditures. When all prices are multiplied
  by c, LL changes by -(M-1)*log(c) for a task with M consumed goods, and AIC
  and BIC with it; the estimates and their standard errors do not change.
  Compare LL only between models for the same data in the same units. The row
  "Ben-Akiva-Lerman's pseudo-R2" is the mean of that density, not a mean
  probability.
- The budget of a task in the estimation is its expenditure, sum_k p_k*x_k.
  `INPUT.I` is not used in the estimation; `MDCEV_demand` and `MMDCEV_demand`
  allocate `INPUT.I`, so the two should be equal.
- Every positive quantity counts as consumed: set numerical dust to exactly
  zero before the estimation (`MDCEV/Demo_mdcev.m` does).
- Every good has a translation gamma_k (1 in the alpha profile). The forms of
  the paper for an outside good (its section 5) are not available; a numeraire
  that is always bought is entered as one more alternative.
- Tasks with missing or all-zero quantities are not supported
  (`DataCleanDCE_MDCEV` stops at them with an error about `INPUT.MissingInd`).
  In MMDCEV leave out the respondents who have such tasks. In MDCEV, where
  every task is an observation of its own, leave out the tasks and enter each
  remaining one as a respondent with one task (`NCT = 1`, `NP` = number of
  tasks): the estimates and standard errors are those of the panel layout.
- Without price variation between the goods the scale sigma is not identified
  when every good has an alpha (the alpha profile): hold it at one with
  `EstimOpt.BActive` (below).

### Data

`INPUT` has one row per alternative, alternatives within tasks within
respondents (`NAlt*NCT*NP` rows): `Y` quantities, `Xa` attributes z_k,
`priceMat` prices, `I` the budget of the task (repeated on its rows), and
optionally `Xu` covariates of the profile (one value per task), `Xm`
covariates of the coefficients (per task in MDCEV, per respondent in MMDCEV)
and `W` weights (per respondent). `DataCleanDCE_MDCEV(INPUT,EstimOpt)` from
Tools checks the data, sets the defaults and returns `OptimOpt`.

### Options

- `Profile`: 1 alpha profile (default; alpha_k estimated, gamma_k = 1), 2
  gamma profile (alpha_k = 0, gamma_k estimated).
- `SpecProfile`: a 2 x NAlt matrix that takes precedence over `Profile`. Row 1
  numbers the alpha parameters, row 2 the gamma parameters; 0 means not
  estimated (alpha_k = 0, gamma_k = 1), equal numbers mean one common
  parameter, and the numbers of a row run from 1 without gaps.
  `[1 1 0 0; 0 0 1 2]`: one alpha for goods 1 and 2, gammas for goods 3 and 4.
- `Dist` (MMDCEV), one entry per attribute: -1 fixed, 0 normal, 1 lognormal.
  `FullCov = 0` estimates standard deviations (keep the result as
  `Results.MMDCEV_d`; its starting values come from `Results.MDCEV`),
  `FullCov = 1` a full covariance matrix (starting values from
  `Results.MMDCEV_d`). `NRep`, `Draws` and `Seed1`: see [DRAWS.md](../DRAWS.md).
- `BActive`: one entry per parameter, 0 = held at its starting value. The
  default starting values of MDCEV are 0 for the coefficients of the
  attributes and covariates and for log(sigma), and 0.5 for the profile
  parameters (alpha = 0.39, gamma = 1.65), whatever the units of the
  quantities; an attribute held there has no effect. Give `Results.MDCEV.b0`
  (`Results.MMDCEV_d.b0`, `Results.MMDCEV.b0`) to start or to hold a parameter
  elsewhere. Results of an earlier run in these fields start the model where
  that run started (`b0_old`); remove the field for the default start.
  `ConstVarActive = 1` is not supported.
- Trial points of the optimizer without a finite likelihood are rejected and
  counted in `Results.RejectedEvaluations`, with a warning. Starting values
  without one stop with the error `MDCEV:NonFiniteStart` or
  `MMDCEV:NonFiniteStart`.
- `NamesA`, `NamesAlt` (names of the profile parameters), `NamesU`, `NamesM`,
  `HessEstFix`, `NumGrad`, `Display`: see the headers of the two functions.
  The default `HessEstFix` is 5, central differences of the analytical
  gradient at the solution. `HessEstFix = 0`, the Hessian of the
  optimizer, is changed to 3 with `NumGrad = 1`, and to 5 with L-BFGS
  (`OptimOpt.HessianApproximation = 'lbfgs'`) and with weights and a
  user-supplied Hessian, with a message: the optimizer then keeps no Hessian
  that standard errors could be taken from.

### Parameters and results

`Results.bhat` holds, in this order: the coefficients of the attributes; in
MMDCEV their standard deviations, or with `FullCov = 1` the lower triangle of
the Cholesky factor by columns; the coefficients of `Xm` (one block of NVarA
per covariate); the profile parameters, alphas first and then gammas, each
followed by its coefficients of `Xu`; log(sigma). A profile parameter a (plus
`Xu` times its coefficients) gives alpha = 1 - exp(-a) or gamma = exp(a).
`Results.R` has these parameters with standard errors and p-values;
`Results.DetailsProfile`, `Results.DetailsScale` and the printed table give
alpha, gamma and sigma with delta-method standard errors (the coefficients
themselves when `Xu` is used). `Results.LLdetailed` is the negative
log-likelihood by task (MDCEV) or by respondent (MMDCEV), times the weight.

    EstimOpt.NP = 500; EstimOpt.NCT = 6; EstimOpt.NAlt = 4;
    EstimOpt.Profile = 2;                                  % gamma profile
    [INPUT,Results,EstimOpt,OptimOpt] = DataCleanDCE_MDCEV(INPUT,EstimOpt);
    Results.MDCEV = MDCEV(INPUT,Results,EstimOpt,OptimOpt);
    EstimOpt.Dist = [0 1 0]; EstimOpt.NRep = 1024;         % three attributes
    EstimOpt.FullCov = 0; Results.MMDCEV_d = MMDCEV(INPUT,Results,EstimOpt,OptimOpt);
    EstimOpt.FullCov = 1; Results.MMDCEV = MMDCEV(INPUT,Results,EstimOpt,OptimOpt);
    D = MMDCEV_demand(Results.MMDCEV,[]);                  % expected quantities, NAlt x NCT*NP

Starting values are, in this order: `Results.MDCEV.b0` (`MMDCEV_d`, `MMDCEV`);
values that you have put into the global `B_backup`; when the same model is
estimated again with the same data and specification and its results are
passed on, the estimates of the first run; the starting values of that run
(`b0_old`). What an earlier estimation has left in `B_backup` is otherwise used
only with `EstimOpt.UseBackup = 1`, as in all models (README of DCE,
"Interrupted estimations and second runs").

## What changed

- Likelihoods run in bounded blocks. Random coefficients and mean shifters
  are no longer expanded over all respondents and draws together. Attribute
  gradients use matrix products instead of an alternatives-by-tasks-by-draws-
  by-parameters tensor. Profile scores are integrated before expansion over
  profile covariates.
- MDCEV now supplies analytical gradients. Both estimators default to
  `NumGrad=0`; explicitly requested numerical gradients remain available.
- Both estimators support `HessEstFix=5`, central differences of weighted
  analytical gradients using Tools' `hessianFromGradient`. Ordinary BHHH
  (`HessEstFix=1`) also uses analytical scores when `NumGrad=0`.
- The sign of MMDCEV's objective-based numerical Hessian (`HessEstFix=3`)
  is corrected. Observation weights are no longer silently replaced with
  ones when `ApproxHess=0`. Panel weights must be constant within a respondent.
- The Jacobian sum is stabilized in log space. Alpha-profile arithmetic
  preserves `1-alpha=exp(-fit)` instead of subtracting a rounded alpha from
  one, including when the profile index is large.

Normal, lognormal and fixed mixed coefficients, diagonal/full covariance,
alpha/gamma/mixed profiles, grouped profile parameters and covariates are
covered. Logical indicator covariates are converted to doubles once in the
input cache. Existing restrictions on missing tasks/alternatives remain:
quantities must be finite and nonnegative, prices positive, and each task
must contain at least one consumed good.

## Options and execution

```matlab
EstimOpt.NumGrad = 0;
EstimOpt.GPU = 'auto'; % default: measure and compare CPU/GPU
EstimOpt.HessEstFix = 5; % the default: Hessian after optimization
```

`GPU='auto'` uses a GPU only after warmed measurements show at least a 10%
speed improvement and matching values/gradients. `GPU='cpu'` (or `0`)
disables GPU evaluation; `GPU='gpu'` (or `1`) requests it after the same
correctness check. Unsupported/unavailable devices and insufficient memory
fall back to CPU. Value-only and gradient decisions are calibrated separately.

`VCEBlockSize` optionally sets a positive integer number of respondents
(MMDCEV) or tasks (MDCEV) per block. Automatic sizing targets approximately
64 MiB of CPU temporaries and available GPU memory. An existing process pool
is used; the likelihood never starts a pool. Each worker keeps its own cached
input copy. Changed inputs/options/pool replace the cache, while changed
parameters reuse it. `clear vce_likelihood` releases the cache.

Raw draws and returned respondent scores still occupy memory proportional
to sample size. This is not shared physical memory between workers. Input
draw-generation methods and their random sequences have not been changed.
First-call setup/calibration costs are separate from warmed evaluation times.

## Demand prediction

`D = MDCEV_demand(Results.MDCEV,[])` and `D = MMDCEV_demand(Results.MMDCEV,[])`
return the expected quantities (NAlt x tasks) at the estimates, for the
attributes, prices and budgets `INPUT.I` of the estimation data; a second
output is the observed minus the predicted quantities. `EstimOpt.NSim` sets
the number of simulated error draws (default 512; in MMDCEV at most `NRep`).
The second argument names a good that must be consumed: the functions stop
when it is not consumed in some draw, and otherwise it changes nothing.

`MDCEV_demand` and `MMDCEV_demand` now generate utility errors and solve budget
equations in bounded blocks, using Tools' shared `mdcevDemand`. Bisection
works on all task/draw pairs in a block together. MMDCEV selects `NSim` draws
before constructing random coefficients, instead of constructing all `NRep`
coefficient draws and then discarding most of them. Sobol scrambling and draw
ordering are preserved for the same random state, except that after Sobol or
Halton taste draws the utility errors take the dimensions of the sequence that
follow those of the tastes: in the same dimensions the two depend on each other
([DRAWS.md](../DRAWS.md)).

These prediction functions currently run on CPU; `GPU` controls likelihood
evaluation. `VCEBlockSize` also bounds prediction blocks. The original random
draw matrix may still be regenerated in full when it is absent from saved
MMDCEV results. Invalid profile parameters and infeasible numeraire requests
raise an error rather than silently returning invalid demand.

See [validation and measured performance](VALIDATION.md). Existing inference
options retain their meanings: `HessEstFix=5` does not itself request clustered
or sandwich covariance, and no new analytical Hessian (`HessEstFix=4`) is added.

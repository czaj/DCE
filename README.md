# DCE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25133496.svg)](https://doi.org/10.5281/zenodo.25133496)

Models for Discrete Choice Experiments

Scrambled Sobol defaults use skip 0, 1024 draws and respondent-specific nested
randomizations. Explicit draw counts remain unchanged. Update DCE and Tools
together; see [draw settings and historical replication](DRAWS.md).
MXL supports an [optional frozen-draw refit with diagonal or full covariance and an adaptive diagonal refit](DRAWS.md#optional-importance-sampling-after-ordinary-mxl) with its own observed-Hessian standard errors.
`EstimOpt.Spike` adds a separately estimated probability mass at zero, or at another given point, to chosen normal and lognormal coefficients of MXL; see the options in `MXL/MXL.m`.

This is a package of Matlab scripts and functions that allow for the estimation of models for Discrete Choice Experiments (i.e., conditional multinomial logit models). 
This package includes the following models:
- Multinomial (conditional) Logit (MNL)
- Mixed (random parameters) Logit (MXL)
- Generalized Multinomial Logit Model (GMXL)
- Latent Class (LC)
- Latent Class Mixed Logit (LCMXL)
- Multiple Indicators Multiple Causes (MIMIC)
- Hybrid Multinomial Logit (HMNL)
- Hybrid Mixed Logit (HMXL)
- Hybrid Latent Class (HLC)
- Multiple Discrete-Continuous Extreme Value (MDCEV)
- Mixed Multiple Discrete-Continuous Extreme Value (MMDCEV)

The models are estimated using the maximum likelihood method and work with the following specifications:
- preference or WTP space
- multiple distribution types (for random parameters)
- non-linear transformations of explanatory variables
- covariates of means, scale, and scale variance (where applicable)
- impose equality restrictions or constraints
- flexible data types (panel structure, non-constant number of choice tasks or alternatives per respondent, and missing data)
- various estimation and numerical optimization algorithms and options
- parallel computing
and more.

Hybrid likelihoods (HMXL, HMNL, MIMIC and HLC) now use bounded respondent
blocks with global latent normalization and automatic double-precision GPU
selection. Update **both DCE and Tools**; see the [options](Hybrid/README.md)
and [validation/benchmarks](Hybrid/VALIDATION.md). For starts, staged draws,
optimizers and inference, see the [hybrid estimation guide](Hybrid/ESTIMATION.md).

MDCEV and MMDCEV also use blocked CPU/GPU likelihoods, analytical gradients
and gradient-based Hessians. Demand prediction uses bounded CPU blocks.
Update both toolboxes; see the [VCE options and validation](VCE/README.md).

The codes are published under a Creative Commons Attribution 4.0 License. This means that you are free to use, share, or modify these codes for any purpose, even commercially. See the citation guidance in this README for the software and the methods you used.

We provide these codes for two reasons:
- Evolution - feel free to study, apply, extend, and build upon what we have accomplished.
- Efficiency - we have put considerable effort into making the codes fast and efficient. We hope to receive feedback; if you have any suggestions for improving these codes or simply making them more elegant – please let us know

The codes come with no warranty – we try to make them error free and as researcher friendly as possible; however, certain errors may remain. The demos and documentation are rather scant; if you want to use these codes, be prepared to spend a significant amount of time understanding them.

You may want to begin by adding the DCE and Tools folders to your Matlab pats and checking out the DCE_demo folder or refer to http://czaj.org/research/supplementary-materials for software codes that accompany our papers. 

We gratefully acknowledge the help of (in alphabetical order and in addition to registered GitHub contributors): Danny Campbell, Richard Carson, Marek Giergiczny, William Greene, Arnie Hole, Klaus Moeltner, Nada Wasi, Maciej Wilamowski, and Kenneth Train, whose examples, comments or suggestions we followed when working on these codes.

## How to cite

Mikołaj Czajkowski, Wiktor Budziński, Mateusz Buczyński, DCE contributors. *DCE: models for discrete choice experiments in MATLAB*. Zenodo, [doi:10.5281/zenodo.25133496](https://doi.org/10.5281/zenodo.25133496). Source code: [czaj/DCE](https://github.com/czaj/DCE). This DOI covers all versions and resolves to the latest one; the DOI of each release is listed on its Zenodo page. Cite the release you used, or give the commit permalink if you used code between releases.

- **Simulated maximum likelihood: assessing draw sequences and simulation error.** Czajkowski & Budziński (2019). [Simulation error in maximum likelihood estimation of discrete choice models](https://doi.org/10.1016/j.jocm.2019.04.003).

- **Hybrid choice models: measurement bias and endogenous indicators.** Budziński & Czajkowski (2022). [Endogeneity and Measurement Bias of the Indicator Variables in Hybrid Choice Models: A Monte Carlo Investigation](https://doi.org/10.1007/s10640-022-00702-0).

- **Geographically weighted choice models.** Budziński et al. (2018). [Using Geographically Weighted Choice Models to Account for the Spatial Heterogeneity of Preferences](https://doi.org/10.1111/1477-9552.12260).

- **Multiple discrete–continuous extreme value models (MDCEV).** Bhat (2008). [The multiple discrete-continuous extreme value (MDCEV) model: Role of utility function parameters, identification considerations, and model extensions](https://doi.org/10.1016/j.trb.2007.06.002).

- **Public forest management data used in the DCE demonstration.** Czajkowski et al. (2016). [Preference and WTP stability for public forest management](https://doi.org/10.1016/j.forpol.2016.06.027).

# Results files of DCE_DEMO.m

The workbooks were written by [`DCE_DEMO.m`](../DCE_DEMO.m) with its default settings: 1024 scrambled Sobol draws (`Draws = 6`, `Seed1 = 179424673`), standard errors from the observed Hessian (`HessEstFix = 5`, the default). Code of DCE and Tools of 25 December 2026, for the hybrid models (MIMIC, HMNL, HLC, HMXL_d, HMXL) of 2 January 2027, MATLAB R2026b; each model was estimated in a run of its own, without the log, so the sheet `Log` is missing. LCMXL with correlated coefficients is not here, because it takes more than a quarter of an hour.

They replace the `.xls` files of a version of 2022, in which GMXL (`tau` 2.78 instead of 0.83, 2.57 instead of 0.85), the class probabilities of HLC (67.9 instead of 60.5 per cent) and McFadden's pseudo-R2 of HLC, HMNL and HMXL (0.159 instead of 0.241 for HLC) were wrong; see [CHANGELOG.md](../../CHANGELOG.md). `DCE DEMO Walkthrough - old.pdf` shows results of MNL only and is not affected.

The demo has one indicator for the latent variable, the time that a respondent took. That is too few: no data can tell its loading in MIMIC, HLC and HMXL. DCE holds it, and the row `One indicator` says how to read the effects of the latent variable ([How many indicators](../../Hybrid/README.md#how-many-indicators)). In HMNL and HMXL_d the loading is estimated only because the coefficients are assumed to have no other correlation.

The package itself warns about some of these models: with other draws an estimate of GMXL would move by up to 2.8 standard errors, of MXL with correlations by up to 1.5. Read the diagnostics at the end of each table before taking numbers from them, and use more draws for results that matter ([DRAWS.md](../../DRAWS.md)).

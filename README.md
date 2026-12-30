# S_arcticfox_IPM: an reproducible workflow for modelling population dynamics of arctic foxes in Svalbard
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![GitHub release](https://img.shields.io/github/v/release/COATnor/S_arcticfox_IPM)](https://github.com/COATnor/S_arcticfox_IPM/releases/latest)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25789077.svg)](https://doi.org/10.5281/zenodo.25789077)

## What is in this repository?

This repository contains code for a reproducible workflow for Bayesian 
integrated population analysis of arctic foxes (*Vulpes lagopus*) in the 
Advent-/Sassendalen study area on Svalbard, Norway. 

The integrated population model (IPM) jointly analyses multiple sources of data
and information on arctic foxes: 

- Age-at-harvest data derived from hunted foxes (1996-2024, collection ongoing)
- Reproduction data (presence/absence and number of placental scars) from hunted foxes (1996-2024, collection ongoing)
- Capture–mark–recovery data from multiple short projects (1997-2003)
- Den survey data (1996-2024, collection ongoing)
- Expert assessment of number of breeding dens in the focal area 

In addition, the model uses environmental covariates derived from auxiliary data
on the number of reindeer carcasses, sea ice extent, and reproductive success of
geese. 

The IPM jointly estimate vital rates, population size and age structure, and the 
effects of terrestrial and marine resources on arctic fox demography. 
The workflow also involves a range of visualizations and further analyses, 
including transient Life Table Response Experiments (tLTREs).

The IPM is based on the model presented in [Nater et al. (2021)](https://doi.org/10.1002/ecs2.3546), 
which covered the period 1997–2019. 
The current workflow (v2.0) extends the study period to 1997–2024 and builds 
extensively on the function-based architecture of the [Varanger red fox IPM workflow](https://github.com/ChloeRN/VredfoxIPM) ([Nater et al. 2026](https://doi.org/10.1002/eap.70153)). 


## Workflow setup

The workflow is available as a manual implementation ([ArcticFox_IPM_Analysis.R](ArcticFox_IPM_Analysis.R)) 
and as a semi-automated [targets](https://books.ropensci.org/targets/) pipeline ([_targets.R](_targets.R)). 
The main steps are:

- Download, formatting, and preparation of demographic and environmental data
- Definition of the IPM, simulation of initial values, and model fitting using MCMC
- Processing and visualization of population- and vital-rate-level estimates, including environmental covariate and age effects
- Calculation of transient sensitivities and elasticities
- Random- and fixed-design transient life table response experiments (tLTREs)
- Decomposition of temporal variation in vital rates into environmental covariates, time trends, and annual random effects
- Correlation analyses to check for potential evidence for density dependence and compensatory mechanisms

The workflow is entirely function-based, and the functions used throughout are 
collected in individual scripts that share the function's name in the [R](R/) 
folder. Refer to the roxygen documentation in each script for information on its 
arguments, calculations, and output.

For both the manual and targets implementations of the workflow, a range of 
settings and toggles for data, model fitting, and follow-up analyses are 
specified at the beginning of the script. This includes a setting for running
a test run of the model instead of a full MCMC run.

The targets pipeline is set up for fitting the full IPM.  
Once dependencies and data are available, run from the repository root:

```r
library(targets)
tar_make()
```

Use `tar_visnetwork()` to visualize dependencies. 

For testing model setup and compilation and for further development work, it is 
recommended to work with the manual pipeline first and to use `testRun <- TRUE`
initially. 
The targets pipeline supports `testRun <- TRUE` only up to model fitting
(e.g. `tar_make(names = IPM.out.saveRDS)`). 


## Data and dependencies

Most of the data used in the analysis are retrieved from the 
[COAT data portal](https://data.coat.no/) (Climate-ecological Observatory for Arctic Tundra). 
The datasets and their versions are specified explicitly in the workflow scripts. 
The download function requires access to the relevant datasets and a COAT API 
token that is stored as the environment variable `COAT_API` (e.g. in your local `.Renviron`, **not** in the repository). 
Downloaded data are cached locally in `Data/COATdb_local/` and are exempted from git.

The only data that are not hosted on the COAT dataportal are the updated sea-ice 
coverage time series. The workflow assumes that these are present as a local CSV 
file (see `seaIce.data.path` in both workflow scripts). 
These data can be requested from the Norwegian Polar Institute (contact: Eva Fuglei, [eva.fuglei@npolar.no](mailto:eva.fuglei@npolar.no)). 

In addition to R, the workflow uses NIMBLE for Bayesian model fitting using MCMC
(see [installation instructions](https://r-nimble.org/download)), targets, 
and a number of R packages for data preparation, posterior processing, and plotting. 
Note that the COAT data download function requires [ckanr](https://github.com/ropensci/ckanr)
version >= 1.0.0, alternatively the development version, which can be installed 
using:

```r
remotes::install_github("ropensci/ckanr")
```

## Documentation and version history

The v1.0 scripts and other scripts from the original analysis are archived in 
[Scripts_original/](Scripts_original/), alongside separately labelled corrected 
copies of the original LTRE scripts.

The [LTRE revision vignette](vignettes/LTRE_revision/Revision_transient_LTRE_arcticfox.qmd) 
documents and evaluates the corrections and methodological changes made to the 
original tLTRE analyses as part of the v2.0 update. 
The rendered HTML, R script for regenerating the diagnostic data, and 
accompanying data are in [vignettes/LTRE_revision/](vignettes/LTRE_revision/).

A walkthrough vignette for the complete revised IPM workflow will be added at a 
later stage.

We use [GitHub issues](https://github.com/COATnor/S_arcticfox_IPM/issues?q=is%3Aissue) 
to document model development, checks, and comparisons. 
See in particular the [development roadmap (#8)](https://github.com/COATnor/S_arcticfox_IPM/issues/8) 
and the [ongoing evaluation of the immigration submodel (#15)](https://github.com/COATnor/S_arcticfox_IPM/issues/15).


## Citation

The original analysis and model are described in:

Nater, C. R., Eide, N. E., Pedersen, Å. Ø., Yoccoz, N. G., & Fuglei, E. (2021). 
Contributions from terrestrial and marine resources stabilize predator populations in a rapidly changing climate. 
*Ecosphere*, 12, e03546. https://doi.org/10.1002/ecs2.3546

The associated v1.0 code and posterior samples were published as supplementary Data S1. 


When using the updated workflow, please also refer to the corresponding 
[code release](https://github.com/COATnor/S_arcticfox_IPM/releases).

The code in this repository is distributed under the [GPL-3.0 license](LICENSE).


## Contact

For questions about the IPM, workflow, or associated scripts, please contact 
Chloé R. Nater: [chloe.nater@nina.no](mailto:chloe.nater@nina.no).

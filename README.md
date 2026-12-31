# Making sense of the negative binomial renewal equation

**Theo Schäfer, Sebastian Funk and Johannes Bracher**

This repository contains the R code, data, Stan model and all 15 figure PDFs accompanying the paper and its supplement. The case study uses weekly Ebola incidence in Freetown, Sierra Leone, to examine how different transmission and reporting mechanisms can explain the same estimated overdispersion. The simulation studies evaluate the accuracy of negative binomial approximations under these mechanisms.

## Figures and scripts

[Browse all figures](figures/) or select a figure number below to open its PDF. You can view the results without installing R or running the simulations.

| Figure PDF | Script | Analysis |
|---|---|---|
| [1](figures/Figure1.pdf), [2](figures/Figure2.pdf) | [Figure_1_2.R](scripts/Figure_1_2.R) | Freetown estimates for individual mechanisms (1) and pairs of mechanisms (2) |
| [S1](figures/FigureS1.pdf), [S2](figures/FigureS2.pdf), [S3](figures/FigureS3.pdf) | [Figure_S1_S2_S3.R](scripts/Figure_S1_S2_S3.R) | Underreporting of Poisson incidence, with detailed distribution comparisons in S2 and S3 |
| [S4](figures/FigureS4.pdf) | [Figure_S4.R](scripts/Figure_S4.R) | Apparent overdispersion from misspecifying the generation time distribution |
| [S5](figures/FigureS5.pdf), [S6](figures/FigureS6.pdf), [S7](figures/FigureS7.pdf) | [Figure_S5_S6_S7.R](scripts/Figure_S5_S6_S7.R) | Underreporting of NegBin-L incidence with underlying dispersion 0.5, 2 and 5, respectively |
| [S8](figures/FigureS8.pdf) | [Figure_S8.R](scripts/Figure_S8.R) | Individual variation in transmissibility and clustering, evaluated by Panjer recursion |
| [S9](figures/FigureS9.pdf) | [Figure_S9.R](scripts/Figure_S9.R) | Short generation times and clustering |
| [S10](figures/FigureS10.pdf) | [Figure_S10.R](scripts/Figure_S10.R) | Short generation times and individual variation in transmissibility |
| [S11](figures/FigureS11.pdf) | [Figure_S11.R](scripts/Figure_S11.R) | Sensitivity to the estimation window length (4, 7 and 14 weeks) |
| [S12](figures/FigureS12.pdf) | [Figure_S12.R](scripts/Figure_S12.R) | Bayesian and maximum likelihood estimates |
| [S13](figures/FigureS13.pdf) | [Figure_S13.R](scripts/Figure_S13.R) | Freetown estimates under the quadratic mean–variance relationship (NegBin-Q) |

## Data and methods

[ebola_FT.csv](data/ebola_FT.csv) contains 34 weekly counts of probable and confirmed Ebola cases in Freetown from 4 August 2014 to 29 March 2015. The column `weekNumber` runs from 32 to 65, continuing across the calendar year boundary. The column `IncData` gives the weekly case count. The case study follows [Zhang, Britton and Zhou (2022)](https://doi.org/10.1371/journal.pcbi.1010078).

Figures S1–S3 and S5–S7 use the serial interval distribution from the `Flu1918` dataset in the R package `EpiEstim`. The supplement cites EpiEstim version 2.2-5.

The Bayesian analysis in Figure S12 follows Ho et al. (2023), *Accounting for the potential of overdispersion in estimation of the time-varying reproduction number*, Epidemiology 34(2), 201–205.

### Shared R functions

| File | Purpose |
|---|---|
| [estimation_bayes.R](functions/estimation_bayes.R) | Fit the Bayesian model and summarize posterior draws for S12 |
| [estimation_max_likelihood.R](functions/estimation_max_likelihood.R) | Estimate reproduction numbers, overdispersion and confidence intervals for the Freetown analyses |
| [generation_time.R](functions/generation_time.R) | Calculate weekly generation time weights for the Freetown data |
| [panjer_recursion.R](functions/panjer_recursion.R) | Calculate the compound incidence distribution for S8 |
| [short_generation_times.R](functions/short_generation_times.R) | Run simulations, compute binned total variation distances and draw the panels for S9 and S10 |
| [underreporting_simulation.R](functions/underreporting_simulation.R) | Calculate infectiousness and compare mixture distributions for S1–S3 and S5–S7 |

## License

The original R code in this repository is licensed under the
[MIT License](LICENSE).

The license does not extend to third-party data or software.

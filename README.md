# Replication package

**Mandating Competition for Workers: The Missing Link Between Minimum Wage and Labor Supply Elasticity**
Master's Work Project in Economics, Nova School of Business and Economics, January 2027.

This package contains the Stata code that produces every figure and table of the thesis. It does not contain data.

## Data

The analysis uses Quadros de Pessoal (QP), the Portuguese matched employer–employee data set, for 2002–2024 (the descriptive figure of the minimum wage starts in 2002; the analysis uses 2010–2024). QP is confidential and cannot be shared. Researchers can request access for scientific purposes through the accreditation process for the use of confidential statistical microdata run by Statistics Portugal (INE), the Directorate-General for Education and Science Statistics (DGEEC) and the Foundation for Science and Technology (FCT), under their cooperation protocol of 18 May 2022.

The code expects one Stata file with one row per worker and year, holding the variables:

| Variable | Content |
|---|---|
| `year`, `w_id`, `f_id` | year, worker and firm identifiers |
| `rbase`, `rextra`, `prest_reg`, `prest_irreg`, `rganho` | base pay, overtime pay, regular and irregular payments, earnings (monthly) |
| `hnormais`, `hextra` | normal and overtime hours (monthly) |
| `reg_dur` | full-time or part-time |
| `min_wage`, `inflation` | monthly minimum wage, price index (2015 = 1) |
| `sect_comp4`, `nut2_est` | industry, NUTS II region of the establishment |
| `female`, `age`, `hab_comp3`, `nqual1` | gender, age, education, qualification level |

## Requirements

- Stata 17 or later.
- `reghdfe` and `ftools`: `ssc install ftools` and `ssc install reghdfe`.
- The PNG copies of the figures are made with macOS `sips`; elsewhere Stata exports them itself. The PDFs are the figures used in the thesis.

## How to run

1. Put the data file in `datasets/QP.dta` inside this folder (or point `global data` to it).
2. In the SETTINGS block of `00_Master.do`, set `global dofiles` to the path of this folder.
3. Run `00_Master.do`. It creates `logs/`, `tables/`, `graphs/` and `auxiliary datasets/` and runs the chain in order.

| Do-file | Stage | What it produces |
|---|---|---|
| `F0_data.do` | Data | The worker-years used, and the descriptive figure of the minimum wage |
| `F1_sample.do` | Data | The sample, the worker flows behind kappa, the labor markets |
| `F2_bm_objects.do` | Data | The wage densities and the labor supply elasticity along the wage distribution |
| `F3_design.do` | Methodology and results | The effective-minimum regressions, the counterfactual and the decomposition |
| `F4_robustness.do` | Robustness | The alternative specifications, reference percentiles and market definitions |
| `F5_employment.do` | Employment | The employment effects and their variation with the elasticity |
| `F_programs.do` | — | Routines shared by the do-files (run by each of them) |

Every setting of the analysis (years, sample rules, the pay measure, the markets, the reference percentile, the bootstrap) is a global in the SETTINGS block of `00_Master.do`. The `.scheme` and `.style` files set the look of the figures.

The bootstrap of `F3_design.do` (`global boot`, 1,000 draws) takes about half a second a draw. Each do-file can also be run on its own after the SETTINGS block, once the do-files before it have run.

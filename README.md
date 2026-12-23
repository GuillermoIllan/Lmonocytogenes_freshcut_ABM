# Agent-based model of *Listeria monocytogenes* in a fresh-cut fruit facility

Model, data and code for:

> Illán, G., Tudela, J. A., Gil, M. I., Truchado, P., & Allende, A. Agent-based modelling to improve environmental sampling for *Listeria monocytogenes*: A case study in a
> European fresh-cut fruit processing facility. *Food Control* (submitted).

The model is a NetLogo agent-based model of *L. monocytogenes* in the built environment of a commercial
fresh-cut fruit processing facility, adapted from the EnABLe models of Zoellner et al. (2019) and
Sullivan et al. (2021). The facility is represented by 104 agents (equipment surfaces and six employees),
a floor grid and a ceiling compartment. The repository contains everything needed to repeat the three
analyses of the paper:

1. **Validation** against 254 environmental samples collected before and after cleaning
   (Sections 2.6 and 3.1–3.2; Table 3, Tables S6–S7, Fig. 3).
2. **Sensitivity and cluster analyses** of the same 1000 iterations (Sections 2.7 and 3.3–3.4;
   Figs. 4–5, Table S8).
3. **Scenario analysis** that derives the environmental sampling plan (Sections 2.8 and 3.5–3.7; Table 4,
   Tables S5 and S9, Figs. 6–7).

To protect the participating company, the fruit commodities and the location of the facility are not
disclosed: descriptions of sampling points that named a commodity were replaced by generic names
(for example "Floor near wash station"). No other value was changed.

## Contents

```
model/                      validated model and its inputs
  Listeria_FreshCut_ABM.nlogo
  inputs/                   agents, contact networks, schedule, water and traffic maps,
                            transfer matrices, in silico validation sampling plans
validation/                 validation, sensitivity and cluster analyses
  final_validation.xml      BehaviorSpace experiment (104 weeks per iteration)
  run_validation.sh         runs the 1000 iterations and the R analyses
  data_real/                observed samples (254) and sampling-point categories
  scripts_R/                R analyses
  results_raw/              NetLogo output of the published run (final_validation.csv.gz)
  results_analysis/results/ tables produced by the R analyses (published values)
scenarios/                  sampling-plan (scenario) analysis
  models/                   model with export switches (v5_2_export.nlogo) and its inputs;
                            v5_2_export.diff lists the changes from model/
  scenarios/                BehaviorSpace experiments (training, evaluation, robustness, tests)
  scripts/                  NetLogo run scripts (pilot, production, tests)
  R/                        pipeline: rankings, plans, metrics, evaluation, robustness, figures
  docs/universe_U.csv       sampleable universe (points, zones, areas)
  results/tables/           tables produced by the pipeline (published values)
  renv.lock                 R package versions of the pipeline
figures/                    scripts for Figs. 2, 4 and 5 (Figs. 3, 6 and 7 are produced by
                            validation/scripts_R and scenarios/R; Fig. 1 is a drawing)
LICENSE                     GNU GPL v3 (code)
LICENSE-DATA                CC BY 4.0 (data, results and figures)
MANIFEST_md5.txt            md5 of every file
```

Code comments are in Spanish; the README, the figure labels and the output tables are in English.

## Requirements

- NetLogo 7.0.0 (headless), Java 17.
- R ≥ 4.5 (developed with R 4.6.1). Validation and figures: dplyr, tidyr, tibble, stringr, readxl,
  ggplot2, patchwork, ggrepel, ggforce, ggtext, scales, FactoMineR, factoextra, epiR, MASS, ggtree,
  tidytree, ape. Scenario pipeline: the versions in `scenarios/renv.lock` (data.table, arrow, ggplot2,
  patchwork, ggrepel, testthat, …); restore them with `renv::restore()` from `scenarios/`.
- Python 3 with pandas (merging NetLogo tables) and matplotlib and Pillow (Fig. 2).

Set `NETLOGO_HEADLESS` to the path of `netlogo-headless.sh` if it is not on the `PATH`.

## Reproducing the results

### From the published model outputs (minutes)

The NetLogo output of the validation run is included, so the validation, sensitivity and cluster
analyses can be repeated without running the model:

```bash
cd validation
./run_validation.sh --analysis-only
```

This writes `results_analysis/results/` and `results_analysis/figures/`; the tables are identical to
the published ones, and Fig. 3 is `results_analysis/figures/fig_violin_validation_by_zone.png`. The
scripts of Figs. 4 and 5 read these outputs (run from the root of the repository):

```bash
(cd figures/fig2 && python3 make_fig2.py)
(cd figures/fig4 && Rscript make_fig4_prcc.R)
(cd figures/fig5 && Rscript make_fig5_clusters.R)
```

The scenario figures and tables are rebuilt from the tables in `scenarios/results/tables/`:

```bash
cd scenarios
Rscript R/make_fig6_fig7.R         # Figs. 6 and 7 (results/figures/manuscript/)
Rscript R/make_fig7A_scorecard.R   # Fig. 7A on its own
```

Run `Rscript -e 'renv::restore()'` in `scenarios/` first to install the package versions of
`renv.lock`.

### Running the model again (hours to days)

**Validation.** 1000 iterations of 104 weeks (about 14 h with 24 threads):

```bash
cd validation
NETLOGO_HEADLESS=/path/to/netlogo-headless.sh THREADS=24 ./run_validation.sh
```

Each iteration uses `local-seed` = iteration number (1–1000), so the run reproduces the published
output exactly with the same NetLogo version.

**Scenario analysis.** 3700 iterations with exports of the sampleable universe (about 4.5 GB of
compressed exports and 45 h with 24 threads), then the R pipeline:

```bash
cd scenarios
scripts/run_pilot.sh                 # Stage 2: first 50 seeds of each set
scripts/run_stage3.sh 4 6 12g        # remaining runs, 4 JVMs x 6 threads, 12 GB heap each
Rscript R/run_stage3.R 20            # rankings, clusters, screening of the plan grid
Rscript R/run_stage4.R 12            # evaluation, robustness, selected plans, rules
Rscript R/episode_durations.R 16     # durations of zone 1 episodes (Fig. 6A)
Rscript R/make_fig6_fig7.R
```

Seed sets: training 200001–200300, evaluation 100001–101000, robustness 8 one-factor scenarios ×
100001–100300 (paired with the evaluation seeds). `scripts/run_scenario.sh` writes a manifest with the
NetLogo version and the md5 of the model and the experiment for every run. The raw exports of the
published run (`data/raw/`, 4.7 GB) are too large for this repository and are archived separately
([Zenodo DOI to be added]); place that dataset's `data/` folder inside `scenarios/` to rerun the R
pipeline without running NetLogo.

`scenarios/scripts/run_tests.sh` and `R/tests/test_stage2.R` are the regression tests used to check
that the export model with its switches off reproduces the validated model.



## Data

`validation/data_real/data_real_sampling_cut-fruits.xlsx` holds the 254 environmental samples of the
facility (pre-cleaning: three campaigns in 2021; post-cleaning: 2022): date, campaign, room, hygienic zone, cleaning state (0, during
production; 1, after cleaning and disinfection), sampling point, category and *L. monocytogenes*
detection. `sampling_point_categories.csv` links each sampling point to the agent that represents it. The data
are published with the consent of the company.

## Citation and licence

Please cite the paper above (see also `CITATION.cff`).

- Code (NetLogo models, R, Python and shell scripts, BehaviorSpace experiments): GNU General Public
  License v3.0 or later (`LICENSE`).
- Data, model inputs, results tables and figures (`model/inputs/`, `validation/data_real/`,
  `validation/results_raw/`, `validation/results_analysis/`, `scenarios/docs/`, `scenarios/results/`,
  `figures/fig2/panels/`): Creative Commons Attribution 4.0 International
  (`LICENSE-DATA`).

Contact: Ana Allende (aallende@cebas.csic.es), CEBAS–CSIC, Murcia.

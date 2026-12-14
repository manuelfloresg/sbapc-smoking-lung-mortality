# Sequential Bayesian APC cancer projections

Replication files for *A sequential Bayesian age-period-cohort framework for cancer projections under smoking scenarios*, by Manuel Flores.

## Contents

- `scripts/`: supported workflow entry points.
- `configs/`: effective analysis and postprocessing settings.
- `code/`: shared statistical engine, input adapters and product builders.
- `data/`: aggregate analysis inputs, source totals, temporal-split inputs and fixed simulation results.
- `output/`: lightweight manuscript figures, tables and numerical data.
- `tests/`: deterministic engine checks without model fitting.
- `preprocessing/`: reconstruction and source-total checks.

`output/manuscript_assets.csv` maps every figure/table dependency to its file and generator. The architecture schematic is author-supplied; its unlabelled background is the manuscript dependency. A complete labelled vector copy and the LaTeX overlay source are supplied alongside it in `output/figures/static/`. Numerical products have generators. Large model caches, individual records, institutional source workbooks and exploratory development files are excluded.

## Requirements

Use R 4.x with the packages listed in `requirements.R`, including R-INLA, already installed. Entry points do not install packages or download inputs. `requirements.R` installs missing packages only when explicitly run. `data/metadata/software_versions.csv` records the fitting and product-check environments without machine paths. `BAPC_R_LIB` optionally selects a library. On Windows, set `BAPC_TASK_TMP` to a short writable directory if the default temporary path exceeds the supported length. All data and output paths are relative to this package. On Windows, extract the package into a short directory near the drive root: both native INLA operations and Cairo PDF output can fail with deeply nested paths.

## Reproduce the paper products

From this directory:

```text
Rscript --vanilla scripts/reproduce_all.R
```

The workflow prepares inputs; fits the Uruguay application, retrospective assessment, autonomous mortality-window comparisons and six external-input sensitivities; computes joint conditional mortality intervals from the saved application fits; regenerates simulation products from supplied seed-level results; and publishes canonical outputs. Empirical fitting is required on a new machine. Conditional interval postprocessing uses the saved mortality posterior configurations. A new simulation experiment and posterior propagation between layers remain separate from this workflow.

Runs write caches and metadata under `run_outputs/<run_id>`. Effective configurations, session information and dependency hashes are recorded. Completed runs are reused only when their dependencies match; use a new run ID after changing dependencies. To verify completed local reruns without fitting or postprocessing:

```text
Rscript --vanilla scripts/reproduce_all.R --verify-only
```

This checks completed local run metadata and dependency fingerprints, including the model caches created by those reruns. The large caches are excluded from the distributed archive, so this command requires those local runs to have been completed first.

To verify the distributed archive and its supplied numerical products without model caches, fitting, posterior sampling or new simulations:

```text
Rscript --vanilla scripts/verify_artifacts.R
```

This checks the package SHA-256 manifest, canonical artifact hashes and generators, manuscript-asset hashes and the recorded publication-horizon precision checks.

To regenerate only simulation figures and tables:

```text
Rscript --vanilla scripts/reproduce_simulation_products.R configs/simulation_products.json
Rscript --vanilla scripts/publish_outputs.R configs/simulation_products.json
```

This reads fixed numerical results for 200 seeds per design and expressly blocks fitting, new replicates and generation of new simulated truth. The supplied fields suffice to recreate the reported summaries; this is not a claim of full simulation reestimation under the current software environment. The chain-recovery table uses a supplied summary CSV. Seed9 is supplied as an illustrative replicate, not as a median-selected case of the 200-seed experiment. Ribbons in simulation figures are cross-seed dispersion of point results, not posterior intervals or an interval-coverage assessment.

## Optional simulation estimation

`configs/simulation_experiment.json` and `scripts/fit_simulation_experiment.R` expose the three-design, 200-seed estimation experiment separately from paper-product regeneration. They are not invoked by the default workflow. To validate the configuration without generating data or fitting models:

```text
Rscript --vanilla scripts/fit_simulation_experiment.R configs/simulation_experiment.json --check-only
```

Running the same command without `--check-only` deliberately starts the configured simulation experiment. The full experiment has not been reestimated to certify exact numerical agreement in the current environment; fixed supplied summaries remain the source of the reported simulation tables. Numerical differences across software environments should be examined rather than assumed absent.

## Interpretation of empirical bands

P point summaries construct the incidence offset; I point summaries construct the mortality offset. Downstream models condition on these plug-in inputs. The conditional-band step draws the mortality latent components and hyperparameters jointly from the fitted INLA approximation, reconstructs the future count-scale surface using the declared frozen residual and trend rules, and sums the count samples before taking the 2.5th and 97.5th percentiles. Dependence across ages and years represented by the mortality model is retained within each sample. Aggregate samples across sites and sexes use the independent conditional fits specified by the model; the upstream inputs remain fixed.

The empirical ribbons are approximate 95% posterior intervals for expected annual mortality, conditional on the estimated prevalence and incidence surfaces, external epidemiological inputs, population, APC specification and extrapolation rules. They exclude upstream estimation uncertainty, uncertainty in fixed external inputs and population, future latent random-walk innovations and additional Poisson count variation. They therefore describe a conditional expected burden. The reported lines retain the original plug-in estimates, which need not equal the means or medians of the sampled totals.

Level ribbons are pointwise by year. They do not establish simultaneous coverage of a trajectory, frequentist coverage under repeated datasets, or uncertainty in the choice of reference. Scenario differences in the paper remain point contrasts; their uncertainty cannot be inferred by comparing the overlap of level ribbons. The multisite stacked-area figure reports point composition, while joint multisite intervals are supplied in the numerical postprocessing outputs. The retrospective assessment and original simulation experiment assess point performance; interval coverage has not been validated by a new simulation study. See `configs/analysis_scope.json` and Supplement A.5.

The separate postprocessing configuration uses run ID `conditional_bands`, source application run ID `application`, 64,000 draws per cause-sex fit, batches of 2,000 and up to eight workers. `configs/conditional_bands.json` records the requested settings; completed run metadata records the settings and number of draws actually used. `scripts/render_conditional_bands.R` renders the revised lung figure from the completed joint annual summary and the preserved plotting data. This rendering helper performs no fitting or posterior sampling.

## Empirical design

The application covers nine cancer sites and 17 cause-sex pairs. Most cancer outcomes use ages 35-89; cervical-cancer outcomes use ages 25-89. Population denominators vary annually by age and sex through 2070, are common across smoking scenarios and do not freeze after 2045. Incidence source counts cover four five-year blocks in 2002-2021; the 1998-2001 and 2022 endpoint years are completed values. The open 85+ count is allocated over available population ages 85-100 before retaining modeled ages 85-89, conserving the source total before likelihood rounding. No observed single-age gradient is claimed for that allocation.

Frozen holds the completed 2022 age-specific prevalence profile. Up/down scenarios apply relative changes of 1% annually at every age and sex from 2023. Quit imposes zero current-smoking prevalence in 2023 while former-smoker risk memory persists. Histories are reconstructed along cohorts rather than estimated from individual initiation/cessation transitions. A separate cohort-continuation reference retains a constant new-cohort tail; damped tails, cohort curvature and full APC continuation are reported as sensitivities. These depend on APC constraints, priors and trend allocation. They do not replace the frozen policy benchmark.

The empirical prevalence residual period and cohort effects freeze. Boundary completion clamps random components while evaluating the explicit calendar trend; internal survey-period residuals are interpolated. The fitted period RW1 is indexed by survey wave. Informed mortality freezes its residual trend; autonomous BAPC continues its trend. Both trend conventions are shown in the temporal assessment rather than selected separately by sex.

The full-chain temporal split ends response inputs in 2016 before incidence reconstruction and assesses 2017-2021 at closed ages 35-84. Incidence uses observed five-year totals per source age group; mortality uses five annual totals per sex. Autonomous mortality compares training windows beginning in 1952 and 1998. Current population and external inputs are used. One origin does not establish general forecasting superiority, long-horizon tail validity, intervention validity or interval coverage.

## Checks and data access

```text
Rscript --vanilla scripts/prepare_data.R
Rscript --vanilla tests/run_core_tests.R .
```

These checks use aggregate data and run no INLA estimation. Read `DATA_AVAILABILITY.md` for source access, fixed input assumptions and exclusions; see `data/metadata/data_provenance.json` for reconstruction details. `PACKAGE_MANIFEST_SHA256.csv` verifies the delivered files. Cite the accompanying article and the software version identified in `CITATION.cff`.
